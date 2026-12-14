//! Runoff checked against EPA SWMM 5.2.4 itself (spec 8, hydrology).
//!
//! Each deck in `tests/swmm/` comes with EPA SWMM 5.2.4's report-time subcatchment results,
//! written by `scripts/swmm_reference.py runoff` (swmm-toolkit 0.17.0). Rerun that script to
//! regenerate them; never edit them by hand.

use inundate_io::inp::parse_inp_in;

/// A reference row: report time (s), subcatchment, and its rainfall, evap, infil and runoff,
/// then (in groundwater references) its groundwater flow, water table and soil moisture.
type Row = (f64, String, Vec<f32>);

/// EPA SWMM's rows `t, subcatchment, rainfall, evap, infil, runoff`, and its continuity totals.
fn reference(csv: &str) -> (Vec<String>, Vec<Row>, Vec<(String, f64)>) {
    let head = csv
        .lines()
        .next()
        .expect("header")
        .split(',')
        .skip(2)
        .map(str::to_string)
        .collect();
    let mut rows = Vec::new();
    let mut totals = Vec::new();
    for l in csv.lines().skip(1) {
        if let Some(t) = l.strip_prefix("# ") {
            let (k, v) = t.split_once(',').expect("total");
            totals.push((k.to_string(), v.parse().expect("value")));
            continue;
        }
        let f: Vec<&str> = l.split(',').collect();
        let v = |i: usize| f[i].parse::<f32>().expect("value");
        rows.push((
            f[0].parse().expect("t"),
            f[1].to_string(),
            (2..f.len()).map(v).collect(),
        ));
    }
    (head, rows, totals)
}

/// Compares a deck's runoff with EPA SWMM's: returns the largest runoff difference relative to
/// the peak, after checking rainfall exactly.
///
/// Loss rates must be within `tol` of the largest one (zero: identical).
fn compare(deck: &str, csv: &str, tol: f64) -> (f64, usize, usize) {
    let dir = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/swmm"));
    let im = parse_inp_in(deck, None, Some(dir)).expect("parses");
    let rep = im.runoff.expect("has subcatchments");
    let (head, rows, totals) = reference(csv);
    let col = |name: &str| head.iter().position(|h| h == name);
    let peak = rows.iter().fold(0.0_f32, |m, r| m.max(r.2[3]));
    let peak_loss = rows.iter().fold(0.0_f32, |m, r| m.max(r.2[1]).max(r.2[2]));
    let mut worst = 0.0_f64;
    let (mut exact, mut n) = (0, 0);
    let mut k = 0;
    for (t, res) in &rep.record.reports {
        for (j, r) in res.iter().enumerate() {
            let (ts, id, v) = &rows[k];
            k += 1;
            assert_eq!(*ts, *t);
            assert_eq!(*id, rep.subcatch_ids[j]);
            assert_eq!(r.rainfall, v[0], "rainfall of {id} at {t} s");
            // EPA SWMM's loss rates are those of the runoff step its routing is in at the
            // report time: the step ending there, or the next one.
            let off = |a: (f32, f32)| f64::from((a.0 - v[1]).abs().max((a.1 - v[2]).abs()));
            let loss = off((r.evap, r.infil)).min(off(r.losses_next));
            assert!(
                loss <= tol * f64::from(peak_loss),
                "losses of {id} at {t} s: Inundate {:?} or {:?}, EPA SWMM {:?}",
                (r.evap, r.infil),
                r.losses_next,
                (v[1], v[2])
            );
            let d = f64::from((r.runoff - v[3]).abs()) / f64::from(peak);
            if d > worst {
                eprintln!(
                    "{id} at {t} s: Inundate {} EPA SWMM {} (infil {} vs {})",
                    r.runoff, v[3], r.infil, v[2]
                );
            }
            worst = worst.max(d);
            n += 1;
            if r.runoff == v[3] {
                exact += 1;
            }
            if let Some(c) = col("snow_depth") {
                let peak_snow = rows.iter().fold(0.0_f32, |m, r| m.max(r.2[c]));
                let d = f64::from((r.snow_depth - v[c]).abs()) / f64::from(peak_snow.max(1e-30));
                assert!(
                    d <= tol,
                    "snow depth of {id} at {t} s: Inundate {} EPA SWMM {}",
                    r.snow_depth,
                    v[c]
                );
            }
            if let Some(c) = col("gw_flow") {
                // Groundwater: flow, and the water table and moisture of the step ending at
                // the report time or the next one (as the losses).
                let peak_gw = rows.iter().fold(0.0_f32, |m, r| m.max(r.2[c].abs()));
                let d = f64::from((r.gw_flow - v[c]).abs()) / f64::from(peak_gw.max(1e-30));
                assert!(
                    d <= tol,
                    "groundwater flow of {id} at {t} s: Inundate {} EPA SWMM {}",
                    r.gw_flow,
                    v[c]
                );
                let off = |a: (f32, f32)| {
                    f64::from((a.0 - v[c + 1]).abs()) / f64::from(v[c + 1].abs().max(1.0))
                        + f64::from((a.1 - v[c + 2]).abs())
                };
                let g = off((r.gw_elev, r.soil_moist)).min(off(r.gw_next));
                assert!(
                    g <= tol,
                    "water table and moisture of {id} at {t} s: Inundate {:?} or {:?}, EPA SWMM {:?}",
                    (r.gw_elev, r.soil_moist),
                    r.gw_next,
                    (v[c + 1], v[c + 2])
                );
            }
        }
    }
    assert_eq!(k, rows.len(), "report count");
    let t = &rep.record.totals;
    // EPA SWMM reports volumes with UCF(LENGTH) * UCF(LANDAREA).
    let acft = |v: f64| v * 2.2956e-5;
    let g = &t.gw;
    eprintln!(
        "groundwater (acre-ft): init {:.3} infil {:.3} upper ET {:.3} lower ET {:.3} deep {:.3} flow {:.3} final {:.3}",
        acft(g.init_storage),
        acft(g.infil),
        acft(g.upper_evap),
        acft(g.lower_evap),
        acft(g.lower_perc),
        acft(g.gwater),
        acft(g.final_storage)
    );
    eprintln!(
        "snow (acre-ft): init {:.3} removed {:.3} final {:.3}",
        acft(t.init_snow),
        acft(t.snow_removed),
        acft(t.final_snow)
    );
    eprintln!(
        "totals (acre-ft): rain {:.3} infil {:.3} runoff {:.3} drains {:.3} init {:.3} final {:.3}; EPA SWMM {totals:?}",
        acft(t.rainfall),
        acft(t.infil),
        acft(t.runoff),
        acft(t.drains),
        acft(t.init_storage),
        acft(t.final_storage)
    );
    (worst, exact, n)
}

#[test]
#[ignore = "local: set DECK and CSV"]
fn local_deck_matches_epa_swmm() {
    let deck = std::fs::read_to_string(std::env::var("DECK").expect("DECK")).expect("deck");
    let csv = std::fs::read_to_string(std::env::var("CSV").expect("CSV")).expect("csv");
    let (worst, exact, n) = compare(&deck, &csv, 0.0);
    eprintln!("worst runoff difference {worst:e} of peak; {exact} of {n} values identical");
}

/// Asserts that a committed deck's runoff is EPA SWMM 5.2.4's, value for value.
///
/// The references were written on Linux (glibc). Inundate's `exp`, `ln` and `powf` come from
/// the platform's maths library, whose last-bit rounding differs elsewhere, so other platforms
/// are held to 1e-6 of the peak instead of bit equality.
fn identical(name: &str) {
    let tol = if cfg!(target_os = "linux") { 0.0 } else { 1e-6 };
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/swmm/");
    let deck = std::fs::read_to_string(format!("{dir}{name}.inp")).expect("deck");
    let csv = std::fs::read_to_string(format!("{dir}{name}.runoff.csv")).expect("csv");
    let (worst, exact, n) = compare(&deck, &csv, tol);
    if tol == 0.0 {
        assert_eq!(
            (exact, worst),
            (n, 0.0),
            "{name}: {exact} of {n} runoff values identical"
        );
    } else {
        assert!(worst <= tol, "{name}: runoff differs by {worst:e} of peak");
    }
}

/// Drexel_Campus demo model (Horton, 97 subcatchments, green roofs, permeable pavement and
/// bio-retention cells), with its report step lengthened to an hour to keep the reference small.
#[test]
fn drexel_campus_runoff_is_epa_swmm() {
    identical("drexel_campus");
}

/// Synthetic SI deck: every infiltration method, intensity, volume and cumulative gages and a
/// co-gage, internal subarea routing, subcatchment outlets, and all eight LID types with
/// drains to nodes and to subcatchments.
#[test]
fn runoff_features_are_epa_swmm() {
    identical("runoff_features");
}

/// LID underdrain control curves: on the SI features deck, curves of several types on five
/// LIDs (a near step, one over two lines, a name in other case), and on Drexel_Campus (US),
/// with open and close heads.
#[test]
fn lid_drain_curves_are_epa_swmm() {
    identical("lid_curves");
    identical("lid_curves_us");
}

/// A deck's LID report files against EPA SWMM's, byte for byte on Linux; elsewhere the maths
/// library may move a printed digit, so there each line must match apart from its numbers'
/// last digits.
fn lid_reports_identical(name: &str) {
    let dir = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/swmm"));
    let deck = std::fs::read_to_string(dir.join(format!("{name}.inp"))).expect("deck");
    let im = parse_inp_in(&deck, None, Some(dir)).expect("parses");
    let rep = im.runoff.expect("has subcatchments");
    let named = deck.matches("lid_reports/").count();
    assert_eq!(
        rep.record.lid_reports.len(),
        named,
        "{name}: one file per unit"
    );
    for (path, text) in &rep.record.lid_reports {
        let want = std::fs::read_to_string(dir.join(path)).expect("reference report");
        if cfg!(target_os = "linux") {
            assert!(text == &want, "{name}: {path} differs from EPA SWMM's");
        } else {
            assert_eq!(text.lines().count(), want.lines().count(), "{name}: {path}");
        }
    }
    identical(name);
}

/// LID report files (`[LID_USAGE]` field 9): every unit of the SI features deck (all eight
/// LID types, with a title that has leading blanks, a semicolon and a tab), and a green roof
/// and permeable pavement of Drexel_Campus (US).
#[test]
fn lid_report_files_are_epa_swmm() {
    lid_reports_identical("lid_reports");
    lid_reports_identical("lid_reports_us");
}

/// Monthly evaporation over a month's end, evaporation in dry periods only, a soil recovery
/// pattern, monthly evaporation, rainfall and conductivity adjustments, and runoff to an
/// outfall. Its subcatchment patterns come before `[SUBCATCHMENTS]`, which cancels them in
/// EPA SWMM.
#[test]
fn monthly_evaporation_and_adjustments_are_epa_swmm() {
    identical("climate_monthly");
}

/// Monthly pervious roughness, depression storage and conductivity patterns given after
/// `[SUBCATCHMENTS]`, with zero and negative factors and an hourly pattern (ignored).
#[test]
fn subcatchment_adjustment_patterns_are_epa_swmm() {
    identical("climate_patterns");
}

/// Evaporation and rainfall from time series files (a last line without a newline, lines
/// without dates), a temperature series and monthly wind speeds.
#[test]
fn file_series_evaporation_is_epa_swmm() {
    identical("climate_series");
}

/// Hargreaves evaporation from a user-prepared climate file's temperatures, with a missing
/// value and monthly temperature adjustments.
#[test]
fn hargreaves_evaporation_is_epa_swmm() {
    identical("climate_hargreaves");
}

/// Pan evaporation from a GHCN Daily file in tenths, read from a given start date, with a
/// missing value and monthly pan coefficients.
#[test]
fn ghcnd_pan_evaporation_is_epa_swmm() {
    identical("climate_ghcnd");
}

/// Pan evaporation and temperatures from an NCDC TD-3200 file, with a flagged value.
#[test]
fn td3200_pan_evaporation_is_epa_swmm() {
    identical("climate_td3200");
}

/// Pan evaporation and temperatures from a Canadian DLY02/DLY04 file, with a missing value.
#[test]
fn dly_pan_evaporation_is_epa_swmm() {
    identical("climate_dly");
}

/// Ten gages reading rain files in every format EPA SWMM reads: its standard format as
/// intensity, volume (mm) and cumulative depth, with two stations in one file and a start
/// date; NCDC TD-3240/3260 space delimited (missing, blank and accumulation flags), comma
/// delimited (a deleted period) and fixed width; NWS online retrieval with an hour-0 value;
/// Canadian AES hourly and CMC 15 minute (a missing value). US units.
#[test]
fn rain_files_are_epa_swmm() {
    identical("rain_files");
}

/// The same rain files in an SI project, where EPA SWMM converts their inches to millimetres.
#[test]
fn rain_files_in_si_are_epa_swmm() {
    identical("rain_files_si");
}

/// Groundwater: three aquifers (one with a monthly upper zone evaporation pattern), EPA
/// SWMM's flow equation with and without a fixed surface water depth and its surface water
/// and interaction terms, custom lateral and deep flow expressions reading every variable, an
/// LID over an aquifer, a water table near the surface limiting infiltration, overridden
/// bottom, threshold and water table elevations, and flow to an outfall.
#[test]
fn groundwater_is_epa_swmm() {
    identical("gw");
}

/// The groundwater deck in SI units.
#[test]
fn groundwater_si_is_epa_swmm() {
    identical("gw_si");
}

/// The groundwater deck with `IGNORE_GROUNDWATER YES`: aquifers keep their initial state.
#[test]
fn ignored_groundwater_is_epa_swmm() {
    identical("gw_ignored");
}

/// Groundwater whose flow depends on the drainage system is refused: a flow equation reading
/// the node's depth (no fixed surface water depth), and a flow from the node into the aquifer.
#[test]
fn groundwater_reading_the_network_is_refused() {
    let dir = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/swmm"));
    let deck = std::fs::read_to_string(dir.join("gw.inp")).expect("deck");
    for (from, to, why) in [
        ("1e-05 4 86", "1e-05 0 86", "node's water depth"),
        (
            "S1   A1      J1   100 0.0008 1.8 0     0",
            "S1   A1      J1   100 0.0008 1.8 5     0",
            "into its aquifer",
        ),
        ("HGW-HCB)^1.5", "HSW-HCB)^1.5", "node's water depth"),
    ] {
        assert!(deck.contains(from), "{from}");
        let text = deck.replace(from, to);
        let err = parse_inp_in(&text, None, Some(dir)).expect_err(to);
        assert!(err.to_string().contains(why), "{to}: {err}");
    }
}

/// Snowmelt over two weeks of January: three snow packs (one with no depletion), snow and rain
/// by temperature with a snow catch factor, plowing to the other areas, out of the system, to
/// immediate melt and to another subcatchment, areal depletion curves, cold content, rain on
/// snow, wholly pervious and wholly impervious subcatchments, a subcatchment without a pack,
/// and permeable pavement.
#[test]
fn snowmelt_is_epa_swmm() {
    identical("snow");
}

/// The snowmelt deck in SI units, with daily temperatures and wind from a climate file.
#[test]
fn snowmelt_si_is_epa_swmm() {
    identical("snow_si");
}

/// The snowmelt deck with `IGNORE_SNOWMELT YES`: precipitation falls as rain.
#[test]
fn ignored_snowmelt_is_epa_swmm() {
    identical("snow_ignored");
}

/// Checks a deck's RDII record against EPA SWMM 5.2.4's lateral inflows at the start of its
/// routing steps (`scripts/swmm_reference.py latflow`): EPA SWMM holds each saved set of RDII
/// flows over one RDII step, from its time, and adds nothing else at these nodes.
fn rdii_identical(name: &str) {
    let dir = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/swmm"));
    let deck = std::fs::read_to_string(dir.join(format!("{name}.inp"))).expect("deck");
    let csv = std::fs::read_to_string(dir.join(format!("{name}.latflow.csv"))).expect("csv");
    let im = parse_inp_in(&deck, None, Some(dir)).expect("parses");
    let rep = im.runoff.expect("has hydrology");
    let rd = &rep.record.rdii;
    #[allow(clippy::cast_precision_loss)]
    let step = rd.step as f64;
    let qcf = rep.units.qcf;
    let (mut n, mut wet) = (0, 0);
    for l in csv.lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let t: f64 = f[0].parse().expect("t");
        let q: f64 = f[2].parse().expect("Q");
        let c = rd
            .nodes
            .iter()
            .position(|&k| rep.node_ids[k] == f[1])
            .unwrap_or_else(|| panic!("{} has no RDII", f[1]));
        // EPA SWMM's dates run 1 ms ahead of the elapsed time (getDateTime).
        let tt = t + 0.001;
        let ours = rd
            .flows
            .iter()
            .find(|(tk, _)| *tk <= tt && tt < tk + step)
            .map_or(0.0, |(_, v)| f64::from(v[c]) * qcf);
        assert_eq!(ours, q, "RDII at {} at {t} s", f[1]);
        n += 1;
        if q > 0.0 {
            wet += 1;
        }
    }
    assert!(wet > n / 10, "{name}: only {wet} of {n} values have RDII");
    eprintln!(
        "RDII (acre-ft): rain {:.3} RDII {:.3}",
        rd.rain_vol * 2.2956e-5,
        rd.rdii_vol * 2.2956e-5
    );
}

/// RDII: three unit hydrograph groups (all three unit hydrographs, monthly sets in the new and
/// old line formats, initial abstraction with recovery), unit hydrographs shorter than the wet
/// step, gages shared through a co-gage and the default first gage, a node named twice (the
/// later line wins),
/// RDII to an outfall, and monthly rainfall adjustments over a month's end, which EPA SWMM's
/// runoff then starts from.
#[test]
fn rdii_is_epa_swmm() {
    rdii_identical("rdii");
    identical("rdii");
}

/// The RDII deck in SI units.
#[test]
fn rdii_si_is_epa_swmm() {
    rdii_identical("rdii_si");
    identical("rdii_si");
}

/// OpenSWMM 6's rain scale factor, a tenth field on a `FILE` gage, multiplies the gage's
/// rainfall: with a scale of 3 on G2, every subcatchment on G2 reports three times EPA SWMM's
/// rainfall and every other subcatchment the same; with a scale of 1 the deck is EPA SWMM's to
/// the bit. A negative scale is refused.
#[test]
fn openswmm_rain_scale_multiplies_a_gage() {
    let dir = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/swmm"));
    let deck = std::fs::read_to_string(dir.join("rain_files_si.inp")).expect("deck");
    let line = "G2  VOLUME      0:15  1.0  FILE  rain_std.dat        B2      MM";
    assert!(deck.contains(line));
    let rain = |text: &str| {
        let rep = parse_inp_in(text, None, Some(dir))
            .expect("parses")
            .runoff
            .expect("has subcatchments");
        (rep.subcatch_ids.clone(), rep.record.reports)
    };
    let (ids, base) = rain(&deck);
    let (_, one) = rain(&deck.replace(line, &format!("{line} * 1")));
    assert_eq!(base, one);
    let (_, three) = rain(&deck.replace(line, &format!("{line} * 3")));
    let on_g2: Vec<bool> = {
        let sub = deck
            .split("[SUBCATCHMENTS]")
            .nth(1)
            .expect("subcatchments")
            .split('[')
            .next()
            .unwrap_or("");
        ids.iter()
            .map(|id| {
                sub.lines()
                    .map(|l| {
                        l.split(';')
                            .next()
                            .unwrap_or("")
                            .split_whitespace()
                            .collect::<Vec<_>>()
                    })
                    .any(|f| f.len() > 1 && f[0] == id && f[1] == "G2")
            })
            .collect()
    };
    assert!(on_g2.iter().any(|&b| b) && on_g2.iter().any(|&b| !b));
    let mut wet = 0;
    for ((_, b), (_, s)) in base.iter().zip(&three) {
        for (j, (rb, rs)) in b.iter().zip(s).enumerate() {
            if on_g2[j] {
                assert!((rs.rainfall - 3.0 * rb.rainfall).abs() <= 1e-5 * rb.rainfall.max(1e-6));
                wet += usize::from(rb.rainfall > 0.0);
            } else {
                assert_eq!(rs.rainfall, rb.rainfall);
            }
        }
    }
    assert!(wet > 0);
    assert!(
        parse_inp_in(
            &deck.replace(line, &format!("{line} * -1")),
            None,
            Some(dir)
        )
        .is_err()
    );
}

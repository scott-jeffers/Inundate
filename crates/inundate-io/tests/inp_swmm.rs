//! `.inp` decks checked against EPA SWMM 5.2.4 itself.
//!
//! Each deck in `tests/swmm/` comes with reference values written by
//! `scripts/swmm_reference.py` from an EPA SWMM 5.2.4 run (swmm-toolkit 0.17.0). Rerun that
//! script to regenerate them; never edit them by hand.

use inundate_io::inp::parse_inp;

const CFS: f64 = 0.3048 * 0.3048 * 0.3048;

/// Rows `t, id, value` of a reference CSV, header skipped.
fn reference(csv: &str) -> Vec<(f64, String, f64)> {
    csv.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (
                f[0].parse().expect("t"),
                f[1].to_string(),
                f[2].parse().expect("value"),
            )
        })
        .collect()
}

/// Dated and relative time series (spec 8): every node's external inflow equals EPA SWMM
/// 5.2.4's at the start of every fifth routing step over 45 hours. The deck has entries
/// before the start, several entries on a line, month names, a dateless entry after a dated
/// one (timed from that date's midnight, not from the start), a leap day, and a series that
/// begins and ends within the run (zero outside).
#[test]
fn dated_time_series_match_epa_swmm() {
    let im = parse_inp(include_str!("swmm/dated_series.inp"), None).expect("parses");
    let m = &im.model;
    let rows = reference(include_str!("swmm/dated_series.latflow.csv"));
    assert_eq!(rows.len(), 540 * 4);
    let mut worst = 0.0_f64;
    for (t, id, q_swmm) in rows {
        let Some(i) = m.node_ids.iter().position(|n| *n == id) else {
            assert_eq!(id, "O1");
            assert_eq!(q_swmm, 0.0);
            continue;
        };
        // EPA SWMM looks the series up 1 ms after the step's start (swmm5.c, getDateTime adds
        // 1 ms to the elapsed time), with times kept as days in a double, so its values are
        // only good to the series' slope times a millisecond or so (1.4e-6 cfs here).
        let q = m.sources_over(t + 1e-3, t + 1e-3)[i] / CFS;
        let err = (q - q_swmm).abs();
        assert!(err < 1e-5, "{id} at {t} s: Inundate {q}, EPA SWMM {q_swmm}");
        worst = worst.max(err);
    }
    eprintln!("worst difference from EPA SWMM 5.2.4: {worst:e} cfs");
}

/// One 500 ft conduit of each shape, free outfall, 4 cfs steady inflow (spec 3.3, 8). After
/// four hours both engines carry 4 cfs in every conduit. The upstream depths differ by the
/// methods' treatment of a short conduit draining freely, not by the shapes: the circle,
/// closed rectangle and trapezoid that Inundate read before sit in the same band (−4.6 %,
/// −8.1 %, −6.3 %; `docs/results/inp-shapes.md`). Each shape stays within 13 % of EPA SWMM,
/// except `FILLED_CIRCULAR`, where EPA SWMM's perimeter counts the sediment surface at the
/// wrong depth (`inundate-geom` tests) and its depth is twice Inundate's.
#[test]
fn every_shape_carries_steady_flow_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    let mut im = parse_inp(include_str!("swmm/shapes_steady.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 20.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let at_end = |text: &str| -> Vec<(String, f64, f64)> {
        text.lines()
            .skip(1)
            .filter(|l| l.starts_with("14400"))
            .map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (
                    f[1].to_string(),
                    f[3].parse().unwrap_or(f64::NAN),
                    f[4].parse().unwrap_or(f64::NAN),
                )
            })
            .collect()
    };
    let ours = at_end(&csv);
    let swmm = at_end(include_str!("swmm/shapes_steady.report.csv"));
    let mut seen = 0;
    for (id, h, q) in &swmm {
        let Some(o) = ours.iter().find(|o| o.0 == *id) else {
            continue;
        };
        if id.starts_with('C') {
            assert!(
                (o.2 - 4.0).abs() < 1e-3 && (q - 4.0).abs() < 1e-3,
                "{id}: {} vs {q}",
                o.2
            );
            seen += 1;
        } else if id.starts_with('J') {
            let rel = (o.1 - h) / h;
            if id == "JFC" {
                assert!(rel < -0.4, "{id}: {rel}");
            } else {
                assert!(
                    rel.abs() < 0.13,
                    "{id}: Inundate {} ft, EPA SWMM {h} ft",
                    o.1
                );
            }
        }
    }
    assert_eq!(seen, 21);
}

/// Storage units of every EPA SWMM 5.2.4 shape (`storage_units.inp`): six units, one per shape
/// (a tabular curve that narrows between 4 and 6 ft, functional, cylindrical, conical,
/// paraboloid and pyramidal), each starting 1 ft deep, filled by a 12 cfs hydrograph and
/// draining through a 1.5 ft pipe to an outfall held at 1 ft above the units' inverts.
///
/// - **Geometry:** EPA SWMM's own depth and volume at every unit every five minutes
///   (`storage_units.storage.csv`) agree with Inundate's volume function to 1e-9: the
///   closed forms differ only by EPA SWMM's π, 3.141592654 (1.3e-10).
/// - **Routing:** peak depths agree within 0.02 ft and peak pipe flows within 0.3%. Over the
///   whole run depths differ by at most 0.21 ft, on the rising limb; the cylinder, a constant
///   area as Inundate stored before area curves, differs by 0.10 ft
///   (`docs/results/inp-storage.md`).
#[test]
fn storage_units_hold_water_as_epa_swmm_does() {
    use inundate_geom::VolumeFn;
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    const FT: f64 = 0.3048;
    let mut im = parse_inp(include_str!("swmm/storage_units.inp"), None).expect("parses");
    let mut pairs = 0;
    for l in include_str!("swmm/storage_units.storage.csv")
        .lines()
        .skip(1)
    {
        let f: Vec<&str> = l.split(',').collect();
        let (d, v): (f64, f64) = (f[2].parse().expect("depth"), f[3].parse().expect("volume"));
        let i = im
            .model
            .node_ids
            .iter()
            .position(|n| n == f[1])
            .expect("unit");
        let VolumeFn::Sum(parts) = &im.model.net.volumes[i] else {
            panic!("{}: storage and conduit end", f[1])
        };
        let ours = parts[0].volume(im.model.node_inverts[i] + d * FT) / FT.powi(3);
        assert!(
            (ours - v).abs() <= 1e-9 * v,
            "{} at {d} ft: Inundate {ours} ft³, EPA SWMM {v} ft³",
            f[1]
        );
        pairs += 1;
    }
    assert_eq!(pairs, 864);

    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    // Unit depths and pipe flows by (time, id).
    let series = |text: &str| -> BTreeMap<(String, String), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[1].starts_with("SU_") {
                3
            } else if f[1].starts_with("C_") {
                4
            } else {
                continue;
            };
            m.insert(
                (f[1].to_string(), f[0].to_string()),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/storage_units.report.csv"));
    let mut peaks: BTreeMap<&str, (f64, f64, f64)> = BTreeMap::new();
    for ((id, t), v) in &swmm {
        let o = ours[&(id.clone(), t.clone())];
        let p = peaks.entry(id).or_insert((f64::MIN, f64::MIN, 0.0));
        *p = (p.0.max(o), p.1.max(*v), p.2.max((o - v).abs()));
    }
    assert_eq!(peaks.len(), 12);
    for (id, (o, s, worst)) in peaks {
        if id.starts_with("C_") {
            assert!((o - s).abs() < 3e-3 * s, "{id}: peak {o} vs {s} cfs");
        } else {
            assert!((o - s).abs() < 0.02, "{id}: peak {o} vs {s} ft");
            assert!(worst < 0.25, "{id}: depths differ by {worst} ft");
        }
    }
}

/// Orifices of every kind EPA SWMM 5.2.4 reads (`orifices.inp`): a side orifice (closed
/// rectangle) and a bottom orifice (circle) from tanks into junctions draining to free
/// outfalls; a side orifice between two tanks whose flow reverses when the second tank is
/// filled; a bottom orifice from that tank into a held outfall above its crest (submerged); and
/// a side orifice into a held outfall above mid-opening.
///
/// Depths agree within 0.03 ft and orifice flows within 3 % of their peaks, except at `T4`.
/// There the steady outflow of 15 cfs lies in the jump of EPA SWMM's submerged side-orifice
/// law at the crown (13.2 cfs on the weir side, 15.6 on the orifice side). EPA SWMM reports
/// the tank stuck at 2.5046 ft with 14.46 cfs leaving; Inundate's continuous law (spec 6.1)
/// settles at 2.646 ft with the full 15 cfs (`docs/results/inp-orifices.md`).
#[test]
fn orifices_discharge_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/orifices.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let series = |text: &str| -> BTreeMap<(String, String), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[2] == "node" { 3 } else { 4 };
            m.insert(
                (f[1].to_string(), f[0].to_string()),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/orifices.report.csv"));
    let mut worst: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    for ((id, t), v) in &swmm {
        let Some(o) = ours.get(&(id.clone(), t.clone())) else {
            continue;
        };
        let w = worst.entry(id).or_insert((0.0, 0.0));
        *w = (w.0.max((o - v).abs()), w.1.max(v.abs()));
    }
    for (id, (diff, peak)) in &worst {
        match *id {
            "T4" | "OR4" | "O1" | "O2" | "O3" | "O4" => {}
            id if id.starts_with("OR") => {
                assert!(*diff <= 0.03 * peak, "{id}: {diff} cfs of {peak}");
            }
            id if id.starts_with('C') => {}
            id => assert!(*diff <= 0.03, "{id}: {diff} ft"),
        }
    }
    assert_eq!(worst.keys().filter(|k| k.starts_with("OR")).count(), 5);
    // T4 on the plateau (2 to 3 h): Inundate settles where its continuous law passes 15 cfs;
    // EPA SWMM sticks at the crown (2.5 ft) with less leaving than entering.
    let at =
        |m: &BTreeMap<(String, String), f64>, id: &str, t: u32| m[&(id.to_string(), t.to_string())];
    assert!(
        (at(&ours, "OR4", 10_800) - 15.0).abs() < 1e-3,
        "{}",
        at(&ours, "OR4", 10_800)
    );
    assert!(
        (at(&ours, "T4", 10_800) - 2.646).abs() < 1e-3,
        "{}",
        at(&ours, "T4", 10_800)
    );
    assert!((at(&swmm, "T4", 10_800) - 2.5046).abs() < 1e-3);
    assert!((at(&swmm, "OR4", 10_800) - 14.46).abs() < 1e-2);
}

/// EPA SWMM weirs of every kind Inundate reads, against EPA SWMM 5.2.4
/// (`docs/results/inp-weirs.md`): every depth within 0.03 ft and every weir flow within 3 % of
/// its peak, except where EPA SWMM's surcharged law jumps (W5, and the tanks it drains).
#[test]
fn weirs_discharge_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/weirs.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let series = |text: &str| -> BTreeMap<(String, String), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[2] == "node" { 3 } else { 4 };
            m.insert(
                (f[1].to_string(), f[0].to_string()),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/weirs.report.csv"));
    let mut worst: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    for ((id, t), v) in &swmm {
        let Some(o) = ours.get(&(id.clone(), t.clone())) else {
            continue;
        };
        let w = worst.entry(id).or_insert((0.0, 0.0));
        *w = (w.0.max((o - v).abs()), w.1.max(v.abs()));
    }
    for (id, (diff, peak)) in &worst {
        match *id {
            "W5" | "B3" | "T3" | "O1" | "O2" | "O3" | "O4" => {}
            id if id.starts_with('W') => {
                assert!(*diff <= 0.03 * peak, "{id}: {diff} cfs of {peak}");
            }
            id if id.starts_with('C') => {}
            id => assert!(*diff <= 0.03, "{id}: {diff} ft"),
        }
    }
    assert_eq!(worst.keys().filter(|k| k.starts_with('W')).count(), 5);
    // B3 on its plateau (5.5 h): Inundate settles where the Villemonte weir, continued above
    // the crown, passes 30 cfs (2.02938 ft, solved by hand); EPA SWMM chatters at the crown
    // (2 ft) with less leaving than entering.
    let at =
        |m: &BTreeMap<(String, String), f64>, id: &str, t: u32| m[&(id.to_string(), t.to_string())];
    assert!((at(&ours, "W5", 19_800) - 30.0).abs() < 1e-3);
    assert!((at(&ours, "B3", 19_800) - 2.029_38).abs() < 1e-4);
    assert!((at(&swmm, "B3", 19_800) - 2.0).abs() < 3e-3);
    assert!(at(&swmm, "W5", 19_800) < 29.5);
    // Away from that plateau T3 and B3 agree within 0.03 ft.
    for id in ["T3", "B3"] {
        for ((e, t), v) in &swmm {
            let t: u32 = t.parse().expect("time");
            if e == id && !(18_000..=21_600).contains(&t) {
                assert!((at(&ours, id, t) - v).abs() <= 0.03, "{id} at {t} s");
            }
        }
    }
}

/// EPA SWMM outlets of every kind, against EPA SWMM 5.2.4 (`docs/results/inp-outlets.md`):
/// every depth within 0.03 ft and every outlet flow within 3 % of its peak, except R3 while
/// the two tanks it joins are level: its depth rating then reverses with a jump, and EPA SWMM's
/// flow alternates between large values of either sign from one report time to the next.
#[test]
fn outlets_discharge_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/outlets.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let series = |text: &str| -> BTreeMap<(String, String), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[2] == "node" { 3 } else { 4 };
            m.insert(
                (f[1].to_string(), f[0].to_string()),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/outlets.report.csv"));
    let at = |m: &BTreeMap<(String, String), f64>, id: &str, t: &str| {
        m[&(id.to_string(), t.to_string())]
    };
    let mut worst: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    // T3 and B3 are level at the first report time and from 4 to 7.08 h.
    let level = |t: u32| t <= 300 || (14_400..=25_500).contains(&t);
    for ((id, t), v) in &swmm {
        let Some(o) = ours.get(&(id.clone(), t.clone())) else {
            continue;
        };
        if id == "R3" && level(t.parse().expect("time")) {
            continue;
        }
        let w = worst.entry(id).or_insert((0.0, 0.0));
        *w = (w.0.max((o - v).abs()), w.1.max(v.abs()));
    }
    for (id, (diff, peak)) in &worst {
        match *id {
            "O1" | "O2" | "O3" | "O4" => {}
            id if id.starts_with('R') => {
                assert!(*diff <= 0.03 * peak, "{id}: {diff} cfs of {peak}");
            }
            id if id.starts_with('C') => {}
            id => assert!(*diff <= 0.03, "{id}: {diff} ft"),
        }
    }
    assert_eq!(worst.keys().filter(|k| k.starts_with('R')).count(), 5);
    // There EPA SWMM's R3 alternates between −16.9 and 11.3 cfs, while Inundate's follows the
    // tanks: T3 fills from B3 at under 3 cfs.
    let (lo, hi) = swmm
        .iter()
        .filter(|((id, t), _)| {
            id == "R3" && (14_400..=25_500).contains(&t.parse::<u32>().expect("t"))
        })
        .fold((f64::MAX, f64::MIN), |(lo, hi), (_, &v)| {
            (lo.min(v), hi.max(v))
        });
    assert!(lo < -16.0 && hi > 11.0, "{lo} {hi}");
    assert!(
        ours.iter()
            .filter(|((id, t), _)| id == "R3"
                && (14_400..=25_500).contains(&t.parse::<u32>().expect("t")))
            .all(|(_, v)| v.abs() < 3.0)
    );
    // R2 is gated: T2 settles at the outfall's 1.5 ft and nothing flows back.
    assert!((at(&ours, "T2", "43200") - 1.5).abs() < 1e-3);
    assert!(
        ours.iter()
            .filter(|((id, _), _)| id == "R2")
            .all(|(_, &v)| v >= 0.0)
    );
}

/// EPA SWMM's five pump types (spec 6.1), each wet well W1–W5 filled by the same hydrograph
/// (0 to 15 cfs over an hour, 15 cfs for two hours, back to 0 over the fourth): pumps.inp,
/// against EPA SWMM 5.2.4's report in pumps.report.csv. See docs/results/inp-pumps.md.
#[test]
fn pumps_discharge_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/pumps.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let series = |text: &str| -> BTreeMap<(String, u32), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[2] == "node" { 3 } else { 4 };
            m.insert(
                (f[1].to_string(), f[0].parse().expect("time")),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/pumps.report.csv"));
    let window = |m: &BTreeMap<(String, u32), f64>, id: &str, t0: u32, t1: u32| -> Vec<f64> {
        m.iter()
            .filter(|((i, t), _)| i == id && (t0..=t1).contains(t))
            .map(|(_, &v)| v)
            .collect()
    };
    let mut worst: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    for ((id, t), v) in &swmm {
        let o = ours[&(id.clone(), *t)];
        let w = worst.entry(id).or_insert((0.0, 0.0));
        *w = (w.0.max((o - v).abs()), w.1.max(v.abs()));
    }
    assert_eq!(worst.len(), 17);
    for (id, (diff, peak)) in &worst {
        match *id {
            // The head pumps (type 3) and the depth pump (type 4) with what they feed.
            "P3" | "P4" | "C4" => assert!(*diff <= 0.03 * peak, "{id}: {diff} cfs of {peak}"),
            "W2" | "W3" | "W4" | "J4" | "O4" => assert!(*diff <= 0.03, "{id}: {diff} ft"),
            // EPA SWMM's levels lag by about a routing step, which W1's step pump and start-up
            // depth leave in its level (one step's inflow is 0.106 ft).
            "W1" => assert!(*diff <= 0.08, "{id}: {diff} ft"),
            // Fixed outfalls; P1, P2, P5 and W5 are checked below.
            _ => {}
        }
    }
    // Step curves (types 1 and 2): with the inflow between two steps, Inundate's pump settles on
    // the step and passes the inflow; EPA SWMM's alternates between the steps on either side.
    for (t0, t1) in [(1800, 3300), (3900, 10_800)] {
        let inflow = window(&ours, "P3", t0, t1);
        let pump = if t0 == 1800 { "P1" } else { "P2" };
        for (q, i) in window(&ours, pump, t0, t1).iter().zip(&inflow) {
            assert!((q - i).abs() < 0.02, "{pump}: {q} cfs, inflow {i}");
        }
        let theirs = window(&swmm, pump, t0, t1);
        let (lo, hi) = theirs
            .iter()
            .fold((f64::MAX, f64::MIN), |(lo, hi), &v| (lo.min(v), hi.max(v)));
        assert!(hi - lo >= 6.0, "{pump}: EPA SWMM from {lo} to {hi} cfs");
    }
    // Startup and shutoff depths (type 5 here): W5 cycles between 2 and 4 ft, overshooting
    // each by at most one step's inflow (0.106 ft) or pumping (0.184 ft), as EPA SWMM's does.
    for m in [&ours, &swmm] {
        for v in window(m, "W5", 1500, 43_200) {
            assert!((2.0 - 0.184..=4.0 + 0.106).contains(&v), "W5 at {v} ft");
        }
    }
}

/// EPA SWMM control rules on pumps and outlets (spec 6.2): controls.inp, six wet wells filled
/// by the same hydrograph as pumps.inp, against EPA SWMM 5.2.4's report in
/// controls.report.csv. See docs/results/inp-controls.md.
#[test]
fn control_rules_act_as_in_epa_swmm() {
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/controls.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let series = |text: &str| -> BTreeMap<(String, u32), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[2] == "node" { 3 } else { 4 };
            m.insert(
                (f[1].to_string(), f[0].parse().expect("time")),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/controls.report.csv"));
    let of = |m: &BTreeMap<(String, u32), f64>, id: &str| -> Vec<(u32, f64)> {
        m.iter()
            .filter(|((i, _), _)| i == id)
            .map(|((_, t), &v)| (*t, v))
            .collect()
    };
    let mut worst: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    for ((id, t), v) in &swmm {
        // P2's speed changes as W2 crosses 2 ft and 6 ft; a report time within 0.05 ft of
        // either can fall on different sides in the two engines.
        let w2 = swmm[&("W2".to_string(), *t)];
        if id == "P2" && ((w2 - 2.0).abs() < 0.05 || (w2 - 6.0).abs() < 0.05) {
            continue;
        }
        let o = ours[&(id.clone(), *t)];
        let w = worst.entry(id).or_insert((0.0, 0.0));
        *w = (w.0.max((o - v).abs()), w.1.max(v.abs()));
    }
    assert_eq!(worst.len(), 18);
    for (id, (diff, peak)) in &worst {
        match *id {
            // Settings from a fixed value with priorities (P2), a control curve (R3), a time
            // series on an inflow premise (R4) and a PID controller (R5).
            "P2" | "R3" | "R4" | "R5" => {
                assert!(*diff <= 0.03 * peak, "{id}: {diff} cfs of {peak}");
            }
            "W2" | "W3" | "W4" | "W5" => assert!(*diff <= 0.03, "{id}: {diff} ft"),
            // P1 and P6 switch on and off at depths, times and flows; see below.
            _ => {}
        }
    }
    // R1 (`TIME > 2 AND DEPTH > 3 OR HEAD > 108`): P1 stays off for the first 2 h, although W1
    // fills to its rim, because a false AND ends EPA SWMM's evaluation before the OR.
    for m in [&ours, &swmm] {
        assert!(of(m, "P1").iter().all(|&(t, q)| t > 7200 || q == 0.0));
        assert!(of(m, "P1").iter().any(|&(t, q)| t <= 7800 && q > 0.0));
    }
    // P6 starts as often in both engines at report times (when it went from idle to running).
    let starts = |m: &BTreeMap<(String, u32), f64>, id: &str| {
        of(m, id)
            .windows(2)
            .filter(|w| w[0].1 == 0.0 && w[1].1 > 0.0)
            .count()
    };
    assert_eq!(starts(&ours, "P6"), starts(&swmm, "P6"));
    // At every 5 s step (the deck with `REPORT_STEP 00:00:05`), against EPA SWMM 5.2.4's run of
    // that deck (`docs/results/inp-controls.md`): P1 first starts at the same step, 7205 s, and
    // pumps 89,569 ft³ in EPA SWMM; P6 starts 9 times and pumps 161,317 ft³. P1 switches every
    // few steps, so which report times catch it running differs between the engines.
    let fine =
        include_str!("swmm/controls.inp").replace("REPORT_STEP 00:05:00", "REPORT_STEP 00:00:05");
    let mut im = parse_inp(&fine, None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, _) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    let fine = series(&csv);
    let p1 = of(&fine, "P1");
    assert_eq!(
        p1.iter().find(|&&(_, q)| q > 0.0).map(|&(t, _)| t),
        Some(7205)
    );
    let volume = |q: &[(u32, f64)]| q.iter().map(|&(_, q)| q * 5.0).sum::<f64>();
    assert!(
        (volume(&p1) - 89_569.0).abs() <= 0.005 * 89_569.0,
        "P1: {} ft³",
        volume(&p1)
    );
    let p6 = of(&fine, "P6");
    assert!(
        (volume(&p6) - 161_317.0).abs() <= 0.005 * 161_317.0,
        "P6: {} ft³",
        volume(&p6)
    );
    assert_eq!(starts(&fine, "P6"), 9);
    // R6A starts P6 once W6 passes 4 ft: W6 overshoots by at most one step's inflow.
    assert!(of(&ours, "W6").iter().all(|&(_, h)| h <= 4.0 + 0.106));
}

/// Control rules on orifices, weirs and conduits (spec 6.2) against EPA SWMM 5.2.4: an orifice
/// closing and opening at a full stroke per 15 minutes (OR1), an orifice on a control curve
/// (OR2), a weir raised to half height by a premise on OR1's setting and then shut (WR3), a
/// trapezoidal weir held at 60 % (WR4), a V-notch weir half open (WR5), and a conduit closed
/// for 1.5 h (C6). `docs/results/inp-gates.md` reports the run.
#[test]
fn gate_rules_act_as_in_epa_swmm() {
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/gates.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-5, "{sum:?}");
    let series = |text: &str| -> BTreeMap<(String, u32), f64> {
        let mut m = BTreeMap::new();
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            let col = if f[2] == "node" { 3 } else { 4 };
            m.insert(
                (f[1].to_string(), f[0].parse().expect("time")),
                f[col].parse().expect("value"),
            );
        }
        m
    };
    let ours = series(&csv);
    let swmm = series(include_str!("swmm/gates.report.csv"));
    let mut worst: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
    for ((id, t), v) in &swmm {
        // At 300 s S3 and O3 are both within 0.001 ft of 102.5 ft, where Villemonte's factor
        // is ill-conditioned: EPA SWMM gives 0.21 cfs with S3 falling, Inundate the inflow.
        if id == "WR3" && *t == 300 {
            continue;
        }
        let o = ours[&(id.clone(), *t)];
        let w = worst.entry(id).or_insert((0.0, 0.0));
        *w = (w.0.max((o - v).abs()), w.1.max(v.abs()));
    }
    assert_eq!(worst.len(), 18);
    for (id, (diff, peak)) in &worst {
        match *id {
            "OR1" | "OR2" | "WR3" | "WR4" | "WR5" => {
                assert!(*diff <= 0.005 * peak, "{id}: {diff} cfs of {peak}");
            }
            "S1" | "S2" | "S3" | "S4" | "S5" => assert!(*diff <= 0.02, "{id}: {diff} ft"),
            // S6 and C6: see below.
            _ => {}
        }
    }
    // C6 is closed at the same report times in both engines: from 1 h until 1.5 h later.
    let closed = |m: &BTreeMap<(String, u32), f64>| -> Vec<u32> {
        m.iter()
            .filter(|((i, _), q)| i == "C6" && **q == 0.0)
            .map(|((_, t), _)| *t)
            .collect()
    };
    assert_eq!(closed(&ours), closed(&swmm));
    assert_eq!(
        closed(&ours),
        (3900..=9000).step_by(300).collect::<Vec<_>>()
    );
    // While it is closed S6 holds all the inflow (10 cfs). Once S6 is above C6's crown (2 ft),
    // Inundate's S6 rises by the inflow over the storage's own area, π (40 ft)². EPA SWMM also
    // counts the closed conduit's water surface, (w₁ + w_mid) L/4 at S6 (dwflow.c,
    // findSurfArea), so its S6 rises about 5 % more slowly.
    let s6 = |t: u32| ours[&("S6".to_string(), t)];
    let rise = 10.0 * 300.0 / (std::f64::consts::PI * 40.0 * 40.0);
    for t in (4500..=9000).step_by(300) {
        let d = s6(t) - s6(t - 300);
        assert!((d - rise).abs() <= 1e-3 * rise, "S6 at {t}: {d} ft");
    }
    // WR3 is shut after 8 h: no flow once S3 has drained to its raised crest.
    assert!(
        ours.iter()
            .filter(|((i, t), _)| i == "WR3" && *t >= 29_100)
            .all(|(_, q)| *q == 0.0)
    );
}

/// Probe `Rk` drains a 4000 ft storage `Pk` through `10 h^0.5` cfs times the setting that
/// rule `Ak` gives it from curve `Kk` of its premise's left-hand side; the setting a run
/// applied is the flow over `10 √h`.
fn probe_setting(q: f64, h: f64) -> f64 {
    q / (10.0 * h.sqrt())
}

/// `expressions.inp`'s probes and how closely each setting must match EPA SWMM's, with EPA
/// SWMM's state as input. Where EPA SWMM's own critical depth, normal depth and circle area
/// enter (conduit depth at a free-falling end, conduit velocity), Inundate's exact ones
/// differ from them; `scripts/check_conduit_premises.py` reproduces EPA SWMM's values to
/// 1e-5 ft with EPA SWMM's functions and gives these differences with the exact ones
/// (`docs/results/inp-expressions.md`). A setting is 0.2 plus 0.8 of the premise's place in
/// its curve's range.
const PROBES: [(&str, &str, f64); 17] = [
    ("1", "SQRT(SA volume)/10", 1e-6),
    // C1's outlet end falls freely early on: exact critical and normal depths.
    ("2", "C1 depth", 1e-3),
    ("3", "C1 velocity", 5e-4),
    // Area of a circle: EPA SWMM's 51-entry table against the exact area.
    ("4", "C2 velocity", 1e-4),
    ("5", "C1 full flow", 1e-6),
    ("6", "C2 slope", 1e-6),
    ("7", "J1 + O2 full depths", 1e-6),
    ("8", "C1 length, C2 full depth and full flow", 1e-6),
    ("9", "W1 depth", 1e-6),
    ("10", "OR1 depth", 1e-6),
    ("11", "RT depth", 1e-6),
    ("12", "J1 volume + 0.5 STEP(T - 0.125)", 1e-6),
    ("13", "ABS(SIN(...T))", 1e-6),
    // C3 falls freely into O6 throughout.
    ("14", "C3 depth", 0.03),
    ("15", "C3 velocity", 4e-3),
    ("16", "C2 depth", 1e-6),
    ("17", "SB volume", 1e-6),
];

#[test]
fn premises_read_epa_swmm_state_as_epa_swmm_does() {
    // Each rule's premise is evaluated on EPA SWMM's own state: its depths at SA, SB and J1
    // and flows in C1 to C5 at the end of the 5 s step before t, when EPA SWMM evaluates the
    // rules for the step ending at t (`expressions.state.csv`, from a run reporting every
    // 5 s). The setting Inundate's controls give each probe outlet must be the one EPA
    // SWMM applied over that step, read from the probe's flow and depth at t. This checks
    // the premises (node volume, conduit and structure depths, conduit velocity, named
    // variables and expressions) apart from the two engines' different hydraulics.
    use inundate_hydraulics::step::StructureKind;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/expressions.inp"), None).expect("parses");
    let mut rows: BTreeMap<u32, BTreeMap<String, f64>> = BTreeMap::new();
    for l in include_str!("swmm/expressions.state.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let col = if f[2] == "node" { 3 } else { 4 };
        rows.entry(f[0].parse().expect("t"))
            .or_default()
            .insert(f[1].to_string(), f[col].parse().expect("value"));
    }
    let m = &im.model;
    let node = |id: &str| m.node_ids.iter().position(|n| n == id).expect("node");
    let link = |id: &str| m.link_ids.iter().position(|n| n == id).expect("link");
    let nc = m.net.conduits.len();
    let probe_links: Vec<usize> = PROBES
        .iter()
        .map(|(k, _, _)| link(&format!("R{k}")))
        .collect();
    let nodes: Vec<(&str, usize, f64)> = ["SA", "SB", "J1"]
        .into_iter()
        .map(|id| (id, node(id), m.node_inverts[node(id)]))
        .collect();
    let conduits: Vec<(&str, usize)> = ["C1", "C2", "C3", "C4", "C5"]
        .into_iter()
        .map(|id| (id, link(id)))
        .collect();
    let mut state = m.initial_state();
    let g = im.options.g;
    // Rule B sets W1, whose setting W1's depth depends on, from the start.
    im.controls
        .apply(&mut im.model, &state, 0.0, 5.0, &vec![0.0; state.eta.len()]);
    let mut worst = [0.0_f64; 17];
    let mut samples = 0;
    for (t, now) in &rows {
        // EPA SWMM's results at its end time (43 200 s) do not follow its last step's
        // setting: run to 43 210 s, its 43 200 s results do, and those at 43 210 s do not.
        if t % 600 != 0 || *t == 43_200 {
            continue;
        }
        let before = &rows[&(t - 5)];
        for &(id, i, invert) in &nodes {
            state.eta[i] = invert + before[id] * 0.3048;
        }
        for &(id, j) in &conduits {
            state.q[j] = before[id] * CFS;
        }
        im.model.update_outfalls(&state, g);
        let inflow = vec![0.0; state.eta.len()];
        im.controls
            .apply(&mut im.model, &state, f64::from(t - 5), 5.0, &inflow);
        for (k, (name, _, _)) in PROBES.iter().enumerate() {
            let ours = match &im.model.net.structures[probe_links[k] - nc].kind {
                StructureKind::Rating(r) => r.setting,
                other => panic!("R{name} is {other:?}"),
            };
            let swmm = probe_setting(now[&format!("R{name}")], now[&format!("P{name}")]);
            worst[k] = worst[k].max((ours - swmm).abs());
        }
        samples += 1;
    }
    assert_eq!(samples, 71);
    for (k, (name, what, tol)) in PROBES.iter().enumerate() {
        assert!(
            worst[k] <= *tol,
            "probe {name} ({what}): setting off by {}",
            worst[k]
        );
    }
}

#[test]
fn expressions_run_as_in_epa_swmm() {
    // A full run of the deck. Premises that do not depend on the flow (full flow, slope,
    // full depths and length through named variables and expressions; J1's volume, which
    // is 0 in EPA SWMM as in Inundate, plus a STEP of the time; a sine of the time) give
    // the same probe flows as EPA SWMM's at every report time but the last (see
    // `premises_read_epa_swmm_state_as_epa_swmm_does`). The others follow the two
    // engines' hydraulics, which differ here (docs/results/inp-expressions.md).
    use inundate_io::inp::simulate_inp;
    use std::collections::BTreeMap;
    let mut im = parse_inp(include_str!("swmm/expressions.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    // 270 000 m³ leaves the storages.
    assert!(sum.mass_error < 1e-9 * sum.outflow, "{sum:?}");
    let mut ours: BTreeMap<(String, u32), f64> = BTreeMap::new();
    for l in csv.lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        if f[2] == "link" {
            ours.insert(
                (f[1].to_string(), f[0].parse().expect("t")),
                f[4].parse().expect("Q"),
            );
        }
    }
    let mut checked = 0;
    for l in include_str!("swmm/expressions.report.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let t: u32 = f[0].parse().expect("t");
        if !["R5", "R6", "R7", "R8", "R12", "R13"].contains(&f[1]) || t == 43_200 {
            continue;
        }
        let swmm: f64 = f[4].parse().expect("Q");
        let o = ours[&(f[1].to_string(), t)];
        assert!(
            (o - swmm).abs() < 5e-5,
            "{} at {t} s: {o} cfs, EPA SWMM {swmm}",
            f[1]
        );
        checked += 1;
    }
    assert_eq!(checked, 6 * 143);
}

/// Natural channels on `[TRANSECTS]` (`transects.inp`; spec 3.3), at steady inflow:
/// - **A transect trapezoid is the trapezoid.** Transect `TZ` (10 ft bottom, 2:1 sides, one n)
///   gives the upstream depth of the `TRAPEZOIDAL` conduit beside it, to 1e-9 ft.
/// - **Compound channels reach their normal depth.** A 20 ft channel between flood plains 4 ft
///   higher (n 0.08 left, 0.035 channel, 0.06 right), 20,000 ft at 0.1 %, carrying 900 cfs,
///   and the same with a meander factor of 1.4, flow at the normal depths of the summed
///   subsection conveyances: the upstream junctions stand at that depth's energy, to 0.01 ft.
/// - EPA SWMM 5.2.4's depths are in `transects.report.csv` for comparison: its transect
///   trapezoid is within 0.2 % of its own trapezoid, and its compound channels stand 1.5 ft
///   above their normal depth (`docs/results/inp-transects.md`).
#[test]
fn transects_carry_steady_flow_at_normal_depth() {
    use inundate_io::inp::simulate_inp;
    let mut im = parse_inp(include_str!("swmm/transects.inp"), Some(150.0)).expect("parses");
    // With the entrance energy (spec 3.1), which the levels below include.
    im.options.entrance_energy = true;
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-4, "{sum:?}");
    let depth = |id: &str| -> f64 {
        csv.lines()
            .filter(|l| l.starts_with("21600,"))
            .find_map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[1] == id).then(|| f[3].parse().expect("h"))
            })
            .expect("node")
    };
    let (tz, tr) = (depth("JTZ"), depth("JTR"));
    assert!(
        (tz - tr).abs() < 1e-9,
        "transect {tz} ft, trapezoid {tr} ft"
    );
    // Normal depth of the compound channel, in feet, by bisection on the summed conveyance.
    let normal = |n_ch: f64| -> f64 {
        let q = |y: f64| -> f64 {
            let k = |a: f64, p: f64, n: f64| a * (a / p).powf(2.0 / 3.0) / n;
            let mut c = k(20.0 * y, 20.0 + 2.0 * y.min(4.0), n_ch);
            if y > 4.0 {
                let d = y - 4.0;
                c += k(100.0 * d, 100.0 + d, 0.08) + k(100.0 * d, 100.0 + d, 0.06);
            }
            1.486 * c * 0.001_f64.sqrt()
        };
        let (mut lo, mut hi) = (0.1, 10.0);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if q(mid) < 900.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    };
    // The upstream junction holds still water, which loses its velocity head entering the
    // channel (spec 3.1, entrance energy): it stands at the normal-flow energy.
    let energy = |y: f64| {
        let a = 20.0 * y + if y > 4.0 { 200.0 * (y - 4.0) } else { 0.0 };
        y + 900.0 * 900.0 / (2.0 * 32.174 * a * a)
    };
    for (id, n_ch) in [("JCP", 0.035), ("JME", 0.035 * 1.4_f64.sqrt())] {
        let (h, en) = (depth(id), energy(normal(n_ch)));
        assert!(
            (h - en).abs() < 0.01,
            "{id}: {h} ft against the normal-flow energy {en} ft"
        );
    }
}

/// Spec 3.3: a conduit of `N` barrels carrying `N` times the flow of one barrel stands at the
/// depths of that one barrel: at the normal-flow energy upstream of a long free-surface reach,
/// and at EPA SWMM's head plus the entrance's velocity head under a surcharge (`barrels.inp`;
/// `docs/results/inp-barrels.md`).
#[test]
fn barrels_carry_their_share_at_one_barrels_depth() {
    use inundate_io::inp::simulate_inp;
    let mut im = parse_inp(include_str!("swmm/barrels.inp"), Some(150.0)).expect("parses");
    // With the entrance energy (spec 3.1), which the levels below include.
    im.options.entrance_energy = true;
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-4, "{sum:?}");
    let at = |text: &str, id: &str, col: usize| -> f64 {
        text.lines()
            .filter(|l| l.starts_with("21600,"))
            .find_map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[1] == id).then(|| f[col].parse().expect("value"))
            })
            .expect("element")
    };
    let reference = include_str!("swmm/barrels.report.csv");

    for (one, many, link, flow) in [
        ("JB1", "JB3", "CB3", 60.0),
        ("JC1", "JC2", "CC2", 12.0),
        ("JP1", "JP2", "CP2", 20.0),
    ] {
        // From the final state, not the report: its nine decimals can round two levels
        // 7e-11 m apart (JP1 and JP2 with the entrance energy) to values 1e-9 ft apart.
        let level = |id: &str| {
            let i = im
                .model
                .node_ids
                .iter()
                .position(|n| n == id)
                .expect("node");
            state.eta[i] / 0.3048
        };
        let (a, b) = (level(one), level(many));
        assert!((a - b).abs() < 1e-9, "{one} {a} ft, {many} {b} ft");
        assert!((at(&csv, link, 4) - flow).abs() < 1e-6 * flow, "{link}");
    }
    // Normal depth of one barrel, in feet, by bisection on Manning's formula at 0.1 %.
    let normal = |q: f64, n: f64, area_perimeter: &dyn Fn(f64) -> (f64, f64)| -> f64 {
        let (mut lo, mut hi) = (1e-6, 1.9);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            let (a, p) = area_perimeter(mid);
            if 1.486 / n * a * (a / p).powf(2.0 / 3.0) * 0.001_f64.sqrt() < q {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    };
    let box_normal = normal(20.0, 0.015, &|y| (5.0 * y, 5.0 + 2.0 * y));
    let pipe_normal = normal(6.0, 0.013, &|y| {
        let t = 2.0 * (1.0 - y).acos();
        ((t - t.sin()) / 2.0, t)
    });
    // The upstream junctions hold still water, which loses its velocity head entering the
    // conduit (spec 3.1, entrance energy): they stand at the normal-flow energy.
    let head = |q: f64, a: f64| q * q / (2.0 * 32.174 * a * a);
    let pipe_area = |y: f64| {
        let t = 2.0 * (1.0 - y).acos();
        (t - t.sin()) / 2.0
    };
    for (id, en) in [
        ("JB1", box_normal + head(20.0, 5.0 * box_normal)),
        ("JC1", pipe_normal + head(6.0, pipe_area(pipe_normal))),
    ] {
        let h = at(&csv, id, 3);
        assert!(
            (h - en).abs() < 0.01,
            "{id}: {h} ft against the normal-flow energy {en} ft"
        );
    }
    // Full pipes: the friction head, which EPA SWMM's single conduit also resolves, and the
    // velocity head of 10 cfs in a full 2 ft pipe lost at the entrance, which it does not.
    let (h, swmm) = (at(&csv, "JP1", 3), at(reference, "JP1", 3));
    let en = swmm + head(10.0, std::f64::consts::PI);
    assert!(
        (h - en).abs() < 0.01,
        "JP1: {h} ft, EPA SWMM {swmm} ft plus the entrance's velocity head"
    );
}

/// Spec 6.1: a culvert under inlet control passes, at steady inflow, exactly its inlet's
/// rating, so its headwater is the rating's inverse at that flow, as in EPA SWMM
/// (`culverts.inp`; `docs/results/inp-culverts.md`). The same box without a culvert code
/// stands at its critical entrance energy, below the rating, which adds the inlet's losses.
#[test]
fn culverts_pass_their_inlet_rating() {
    use inundate_geom::Section;
    use inundate_hydraulics::culvert::InletControl;
    use inundate_io::inp::simulate_inp;
    const FT: f64 = 0.3048;
    let mut im = parse_inp(include_str!("swmm/culverts.inp"), Some(150.0)).expect("parses");
    // With the entrance energy (spec 3.1), which the levels below include.
    im.options.entrance_energy = true;
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-4, "{sum:?}");
    let at = |text: &str, id: &str, col: usize| -> f64 {
        text.lines()
            .filter(|l| l.starts_with("21600,"))
            .find_map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[1] == id).then(|| f[col].parse().expect("value"))
            })
            .expect("element")
    };
    let reference = include_str!("swmm/culverts.report.csv");
    let boxed = Section::Trapezoid {
        bottom: 5.0 * FT,
        left: 0.0,
        right: 0.0,
        depth: 3.0 * FT,
        closed: true,
    };
    for (pond, link, code, section, q_cfs) in [
        ("PB", "CB", 9, boxed, 150.0),
        ("PC", "CC", 4, Section::circular(3.0 * FT), 50.0),
    ] {
        let ic = InletControl::new(code, &section, 0.02)
            .expect("rises")
            .expect("a culvert");
        let q = q_cfs * FT * FT * FT;
        let (mut lo, mut hi) = (0.0, 30.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if ic.rate(mid).0 < q {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let headwater = lo / FT;
        // At every reported time the flow is at most the rating of the headwater.
        let series = |id: &str, col: usize| -> Vec<f64> {
            csv.lines()
                .filter_map(|l| {
                    let f: Vec<&str> = l.split(',').collect();
                    (f.len() > col && f[1] == id).then(|| f[col].parse().expect("value"))
                })
                .collect()
        };
        let (hw, flow) = (series(pond, 3), series(link, 4));
        assert!(hw.len() > 20 && hw.len() == flow.len());
        for (h, q) in hw.iter().zip(&flow) {
            let cap = ic.rate(h * FT).0 / (FT * FT * FT);
            assert!(
                *q <= cap * (1.0 + 1e-9) + 1e-9,
                "{link}: {q} cfs over the rating {cap} cfs at {h} ft"
            );
        }
        let (h, swmm) = (at(&csv, pond, 3), at(reference, pond, 3));
        assert!((at(&csv, link, 4) - q_cfs).abs() < 1e-6 * q_cfs, "{link}");
        assert!(
            (h - headwater).abs() < 1e-6,
            "{pond}: {h} ft against the rating's {headwater} ft"
        );
        assert!(
            (h - swmm).abs() < 1e-3,
            "{pond}: {h} ft, EPA SWMM {swmm} ft"
        );
    }
    // The same box with no culvert code: the still pond enters it at its critical energy
    // (spec 3.1, entrance energy). 150 cfs in a 5 ft box would stand at a critical depth above
    // its 3 ft crown, so the entrance runs just full and `E = 3 + (Q / A)² / 2g`, A = 15 ft².
    // The inlet's rating, with its losses, stands above that.
    let (pn, pb) = (at(&csv, "PN", 3), at(&csv, "PB", 3));
    let ec = 3.0 + (150.0_f64 / 15.0).powi(2) / (2.0 * 32.174);
    assert!((pn - ec).abs() < 1e-3, "PN: {pn} ft against {ec} ft");
    assert!(pn < pb, "PN {pn} ft, PB {pb} ft");
}

/// Spec 6.1: roadway weirs over culverts follow EPA SWMM 5.2.4's `roadway.c` (`roadways.inp`;
/// `docs/results/inp-roadways.md`): pond levels as EPA SWMM's on paved and gravel roads, with a
/// fixed coefficient, and under tailwater, where the flow over the road is HDS-5's law at the
/// levels found.
#[test]
fn roadway_weirs_pass_their_hds5_flow() {
    use inundate_io::inp::simulate_inp;
    let mut im = parse_inp(include_str!("swmm/roadways.inp"), Some(150.0)).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-4, "{sum:?}");
    let at = |text: &str, t: &str, id: &str, col: usize| -> f64 {
        text.lines()
            .filter(|l| l.starts_with(&format!("{t},")))
            .find_map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[1] == id).then(|| f[col].parse().expect("value"))
            })
            .expect("element")
    };
    let reference = include_str!("swmm/roadways.report.csv");
    for (pond, tol) in [("PA", 1e-3), ("PB", 1e-3), ("PC", 1e-3), ("PD", 5e-3)] {
        for t in ["3600", "21600"] {
            let (h, swmm) = (at(&csv, t, pond, 3), at(reference, t, pond, 3));
            assert!(
                (h - swmm).abs() < tol,
                "{pond} at {t} s: {h} ft, EPA SWMM {swmm} ft"
            );
        }
    }
    for n in ["A", "B", "C", "D"] {
        let flow = at(&csv, "21600", &format!("C{n}"), 4) + at(&csv, "21600", &format!("R{n}"), 4);
        assert!(
            (flow - 600.0).abs() < 1e-6 * 600.0,
            "system {n}: {flow} cfs"
        );
    }
    // Under tailwater: Q = C_r k_t L h^1.5 at the steady levels, in feet (pond and road
    // crest at 100 + 6 ft, junction invert 96 ft).
    let h = at(&csv, "21600", "PD", 3) - 6.0;
    let t = at(&csv, "21600", "DD", 3) - 10.0;
    let r = t / h;
    assert!((0.8..0.85).contains(&r), "submergence ratio {r}");
    let cr = 3.03 + 0.02 * (h - 0.7) / 3.3;
    let kt = 1.0 - 0.02 * (r - 0.8) / 0.05;
    let q = cr * kt * 200.0 * h.powf(1.5);
    let road = at(&csv, "21600", "RD", 4);
    assert!(
        (road - q).abs() < 1e-6 * q,
        "RD {road} cfs against HDS-5's {q} cfs"
    );
}

/// Spec 3.1: EPA SWMM's `[LOSSES]` (`losses.inp`). Each pair runs the same conduit without and
/// with local losses; the rise of the upstream junction is compared with EPA SWMM 5.2.4's.
/// A full 2 ft pipe at 8 cfs loses `1.8 u²/2g = 0.1812` ft in both engines; the free-surface
/// backwater pair rises 0.0387 ft against EPA SWMM's 0.0403 ft. The gated pipe keeps its dead
/// end dry, and the ungated one fills it (`docs/results/inp-losses.md`).
#[test]
fn local_losses_raise_the_grade_line_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    let mut im = parse_inp(include_str!("swmm/losses.inp"), Some(150.0)).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-4, "{sum:?}");
    let at = |text: &str, id: &str| -> f64 {
        text.lines()
            .filter(|l| l.starts_with("14400,"))
            .find_map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[1] == id).then(|| f[3].parse().expect("value"))
            })
            .expect("element")
    };
    let swmm = include_str!("swmm/losses.report.csv");
    let u = 8.0 / std::f64::consts::PI;
    let full = 1.8 * u * u / (2.0 * 32.174);
    let rise = |t: &str, a: &str, b: &str| at(t, b) - at(t, a);
    assert!((rise(&csv, "JP0", "JP1") - full).abs() < 1e-3, "full pipe");
    assert!(
        (rise(swmm, "JP0", "JP1") - full).abs() < 1e-3,
        "EPA SWMM full pipe"
    );
    let (ours, theirs) = (rise(&csv, "JF0", "JF1"), rise(swmm, "JF0", "JF1"));
    assert!(
        (ours - theirs).abs() < 0.1 * theirs,
        "free surface: {ours} ft against EPA SWMM's {theirs} ft"
    );
    assert!(
        at(&csv, "JG1") < 1e-6 && at(swmm, "JG1") < 1e-6,
        "gated dead end"
    );
    assert!(
        (at(&csv, "JH1") - at(swmm, "JH1")).abs() < 1e-3,
        "ungated dead end"
    );
}

/// Spec 8: EPA SWMM's ponding and DUMMY links (`ponding_dummy.inp`). A junction with a ponded
/// area holds its excess over that area and drains it back: its peak stands within 3 % of EPA
/// SWMM 5.2.4's (14.13 against 13.84 ft) and its pipe carries the same volume within 0.5 %.
/// The same junction without a ponded area floods. A DUMMY link passes all the water reaching
/// its sump, which stays dry, uphill to the next junction, as in EPA SWMM
/// (`docs/results/inp-ponding-dummy.md`).
#[test]
fn ponded_junctions_and_dummy_links_behave_as_in_epa_swmm() {
    use inundate_io::inp::simulate_inp;
    let mut im = parse_inp(include_str!("swmm/ponding_dummy.inp"), Some(150.0)).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-4, "{sum:?}");
    let swmm = include_str!("swmm/ponding_dummy.report.csv");
    // Peak (column 3 depth, 4 flow) and sum over the 5-minute reports of an element.
    let stats = |text: &str, id: &str, col: usize| -> (f64, f64) {
        text.lines()
            .skip(1)
            .filter_map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[1] == id).then(|| f[col].parse::<f64>().unwrap_or(0.0))
            })
            .fold((0.0_f64, 0.0), |(m, s), v| (m.max(v), s + v))
    };
    let (ours, theirs) = (stats(&csv, "JP", 3).0, stats(swmm, "JP", 3).0);
    assert!(
        ours > 13.0 && (ours - theirs).abs() < 0.03 * theirs,
        "JP {ours} vs {theirs}"
    );
    let (ours, theirs) = (stats(&csv, "CP", 4).1, stats(swmm, "CP", 4).1);
    assert!(
        (ours - theirs).abs() < 0.005 * theirs,
        "CP volume {ours} vs {theirs}"
    );
    assert!(
        (stats(&csv, "JF", 3).0 - 6.0).abs() < 0.01,
        "JF floods at its rim"
    );
    let (ours, theirs) = (stats(&csv, "CD", 4), stats(swmm, "CD", 4));
    assert!(
        (ours.1 - theirs.1).abs() < 0.005 * theirs.1,
        "CD volume {ours:?} vs {theirs:?}"
    );
    assert!(stats(&csv, "JD", 3).0 < 0.01, "the sump stays dry");
}

/// Spec 3.3: EPA SWMM force mains (`forcemain_hw.inp`, `forcemain_dw.inp`). Two full 1 ft
/// force mains, 2,000 ft, carry 2 and 4 cfs into an outfall held 11 ft above the junctions'
/// inverts. The head lost above that level agrees with EPA SWMM 5.2.4's within 0.2 % under
/// Hazen–Williams (C = 120, the same law), and within 0.6 % under Darcy–Weisbach (0.06 in of
/// roughness), where EPA SWMM takes Swamee–Jain's approximation of Colebrook–White
/// (`docs/results/force-mains.md`).
#[test]
fn force_mains_lose_head_as_epa_swmm_does() {
    use inundate_io::inp::simulate_inp;
    for (deck, reference, tol) in [
        (
            include_str!("swmm/forcemain_hw.inp"),
            include_str!("swmm/forcemain_hw.report.csv"),
            0.002,
        ),
        (
            include_str!("swmm/forcemain_dw.inp"),
            include_str!("swmm/forcemain_dw.report.csv"),
            0.006,
        ),
    ] {
        let mut im = parse_inp(deck, Some(150.0)).expect("parses");
        let mut state = im.model.initial_state();
        let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
        assert!(sum.mass_error < 1e-4, "{sum:?}");
        let at = |text: &str, id: &str| -> f64 {
            text.lines()
                .filter(|l| l.starts_with("10800,"))
                .find_map(|l| {
                    let f: Vec<&str> = l.split(',').collect();
                    (f[1] == id).then(|| f[3].parse().expect("value"))
                })
                .expect("element")
        };
        for id in ["J1", "J2"] {
            let (ours, theirs) = (at(&csv, id) - 11.0, at(reference, id) - 11.0);
            assert!(
                (ours - theirs).abs() < tol * theirs,
                "{id}: {ours} ft against EPA SWMM's {theirs} ft"
            );
        }
    }
}

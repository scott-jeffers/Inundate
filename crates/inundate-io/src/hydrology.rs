//! The hydrology sections of a SWMM 5 `.inp` file (spec 8): `[RAINGAGES]`,
//! `[SUBCATCHMENTS]`, `[SUBAREAS]`, `[INFILTRATION]`, `[LID_CONTROLS]` and `[LID_USAGE]`,
//! read as EPA SWMM 5.2.4 reads them (`gage.c`, `subcatch.c`, `infil.c`, `lid.c`,
//! `table.c`; public domain) into [`inundate_hydrology`]'s runoff model.

use inundate_hydrology::climate::{ClimateInput, EvapType, FileUnits, TempSource};
use inundate_hydrology::datetime::{DateTime, decode_time, get_double, str_to_date, str_to_time};
use inundate_hydrology::gage::{Gage, RainType, Series};
use inundate_hydrology::gwater::{self, Aquifer, Groundwater};
use inundate_hydrology::infil::{Infil, Method};
use inundate_hydrology::lid::{DrainTo, LidProc, LidRpt, LidType, LidUnit};
use inundate_hydrology::mathexpr::Expr;
use inundate_hydrology::rain::{RainFileGage, RainRecord, read_rain_file};
use inundate_hydrology::rdii::{self, RdiiInflow, UnitHyd};
use inundate_hydrology::snow::{self, Snowmelt, Snowpack};
use inundate_hydrology::table::series_from_file;
use inundate_hydrology::{Input, Outlet, RouteTo, Runoff, RunoffRecord, Subcatch, Units};
use std::collections::HashMap;

/// What the runoff model gave: subcatchment ids and its record.
#[derive(Debug, Clone, PartialEq)]
pub struct RunoffReport {
    /// Subcatchment ids, in file order.
    pub subcatch_ids: Vec<String>,
    /// The record: node inflows, report rows and totals.
    pub record: RunoffRecord,
    /// `UCF(LANDAREA)`-style factors of the file, for reporting volumes.
    pub units: Units,
    /// The node ids that the record's node indices refer to.
    pub node_ids: Vec<String>,
}

/// A section's rows.
pub(crate) type Rows = Vec<Vec<String>>;

/// Whether `s` begins with keyword `k`, ignoring case (EPA SWMM's `match`).
fn kw(s: &str, k: &str) -> bool {
    s.to_ascii_uppercase().starts_with(k)
}

/// C's `atoi`: the leading integer of `s`, 0 if none.
fn atoi(s: &str) -> i64 {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut k = usize::from(b.first().is_some_and(|c| *c == b'+' || *c == b'-'));
    while k < b.len() && b[k].is_ascii_digit() {
        k += 1;
    }
    t[..k].parse().unwrap_or(0)
}

/// Sections and options the runoff model needs.
pub(crate) struct Sections<'a> {
    pub gages: Rows,
    pub subcatchments: Rows,
    pub subareas: Rows,
    pub infiltration: Rows,
    pub lid_controls: Rows,
    pub lid_usage: Rows,
    pub timeseries: Rows,
    pub evaporation: Rows,
    pub temperature: Rows,
    pub adjustments: Rows,
    /// Rows of `adjustments` that a later `[SUBCATCHMENTS]` line cancels.
    pub adjustments_reset: std::collections::HashSet<usize>,
    pub patterns: Rows,
    pub aquifers: Rows,
    pub groundwater: Rows,
    pub gwf: Rows,
    pub snowpacks: Rows,
    pub hydrographs: Rows,
    pub rdii: Rows,
    /// `Title[0]`: the first line of `[TITLE]` as EPA SWMM keeps it.
    pub title: String,
    /// `[CURVES]`: each curve's type and points.
    pub curves: &'a crate::inp::Curves,
    pub opt: &'a dyn Fn(&str) -> Option<String>,
    /// Reads a file named in the deck (relative to the deck's folder).
    pub read_file: &'a dyn Fn(&str) -> Result<String, String>,
}

/// EPA SWMM's `strcomp`: equal ignoring case.
fn strcomp(a: &str, b: &str) -> bool {
    a.eq_ignore_ascii_case(b)
}

/// `[PATTERNS]` as EPA SWMM reads them (`inflow_readDwfPattern`): each pattern's type and up
/// to 24 factors (1 where not given).
fn read_patterns(rows: &Rows) -> Result<HashMap<String, (bool, [f64; 24])>, String> {
    let mut out: HashMap<String, (bool, [f64; 24], usize)> = HashMap::new();
    for r in rows {
        if r.len() < 2 {
            return Err(format!("[PATTERNS] line needs 2 fields: {}", r.join(" ")));
        }
        let mut n = 1;
        if !out.contains_key(&r[0]) {
            let monthly = if kw(&r[1], "MONTHLY") {
                true
            } else if kw(&r[1], "DAILY") || kw(&r[1], "HOURLY") || kw(&r[1], "WEEKEND") {
                false
            } else {
                return Err(format!("pattern {}: type {}", r[0], r[1]));
            };
            out.insert(r[0].clone(), (monthly, [1.0; 24], 0));
            n = 2;
        }
        let p = out.get_mut(&r[0]).expect("inserted");
        while r.len() > n && p.2 < 24 {
            p.1[p.2] = get_double(&r[n]).ok_or_else(|| format!("pattern {}: {}", r[0], r[n]))?;
            p.2 += 1;
            n += 1;
        }
    }
    Ok(out.into_iter().map(|(k, v)| (k, (v.0, v.1))).collect())
}

/// Twelve numbers from `r[from..]`, or EPA SWMM's message.
fn twelve(r: &[String], from: usize, what: &str) -> Result<[f64; 12], String> {
    if r.len() < from + 12 {
        return Err(format!("{what} needs 12 values: {}", r.join(" ")));
    }
    let mut x = [0.0; 12];
    for i in 0..12 {
        x[i] = get_double(&r[from + i]).ok_or_else(|| format!("{what}: {}", r[from + i]))?;
    }
    Ok(x)
}

/// Reads the hydrology sections and runs the runoff model over the period. `nodes` are the
/// file's node ids (any order); the record's node indices refer to it.
///
/// # Errors
///
/// A message naming the line or object for anything EPA SWMM would refuse, or that Inundate
/// does not read yet.
#[allow(clippy::too_many_lines)]
pub(crate) fn run(
    s: &Sections<'_>,
    us_units: bool,
    nodes: &[String],
    inverts: &[f64],
    report_step_s: f64,
) -> Result<RunoffReport, String> {
    let units = Units {
        si: !us_units,
        qcf: if us_units { 1.0 } else { 0.02832 },
    };
    let opt = |k: &str| (s.opt)(k);
    let date = |d: &str, t: &str| -> Result<DateTime, String> {
        let day = str_to_date(&opt(d).ok_or_else(|| format!("{d} missing"))?)
            .ok_or_else(|| format!("{d}: not a date"))?;
        let time = opt(t)
            .map_or(Some(0.0), |v| str_to_time(&v))
            .ok_or_else(|| format!("{t}: not a time"))?;
        Ok(day + time)
    };
    let start = date("START_DATE", "START_TIME")?;
    let end = date("END_DATE", "END_TIME")?;
    let step_secs = |k: &str, default: i64| -> Result<i64, String> {
        // project.c, project_readOption: H:MM:SS (or decimal hours) as whole seconds.
        opt(k).map_or(Ok(default), |v| {
            let t = str_to_time(&v).ok_or_else(|| format!("{k}: not a time"))?;
            let (h, m, sec) = decode_time(t);
            #[allow(clippy::cast_possible_truncation)]
            let secs = sec + 60 * m + 3600 * (h + 24 * (t as i64));
            if secs <= 0 {
                return Err(format!("{k} must be positive"));
            }
            Ok(secs)
        })
    };
    let wet_step = step_secs("WET_STEP", 300)?;
    let dry_step = step_secs("DRY_STEP", 3600)?;
    let dry_days = opt("DRY_DAYS").map_or(Ok(0.0), |v| {
        get_double(&v)
            .filter(|d| *d >= 0.0)
            .ok_or_else(|| format!("DRY_DAYS {v}"))
    })?;
    let default_method = opt("INFILTRATION").map_or(Ok(Method::Horton), |v| {
        Method::from_keyword(&v).ok_or_else(|| format!("INFILTRATION {v} is not a method"))
    })?;

    // Time series as EPA SWMM stores them (table_readTimeseries): each series' current day
    // starts at the simulation start date and time (input.c).
    let mut series_ix: HashMap<String, usize> = HashMap::new();
    let mut series: Vec<Series> = Vec::new();
    let mut last_date: Vec<DateTime> = Vec::new();
    for r in &s.timeseries {
        if r.len() < 3 {
            continue;
        }
        if strcomp(&r[1], "FILE") {
            let text = (s.read_file)(&r[2]).map_err(|e| format!("time series {}: {e}", r[0]))?;
            let ser = series_from_file(&r[0], text, start)?;
            let j = *series_ix.entry(r[0].clone()).or_insert_with(|| {
                series.push(Series::default());
                last_date.push(start);
                series.len() - 1
            });
            series[j] = ser;
            continue;
        }
        let j = *series_ix.entry(r[0].clone()).or_insert_with(|| {
            series.push(Series::default());
            last_date.push(start);
            series.len() - 1
        });
        let mut k = 1;
        while k < r.len() {
            if let Some(d) = str_to_date(&r[k]) {
                last_date[j] = d;
                k += 1;
            }
            let t = r
                .get(k)
                .ok_or_else(|| format!("time series {}: a date needs a time", r[0]))?;
            let t = get_double(t)
                .map(|h| h / 24.0)
                .or_else(|| str_to_time(t))
                .ok_or_else(|| format!("time series {}: time {t}", r[0]))?;
            let x = last_date[j] + t;
            let y = r
                .get(k + 1)
                .and_then(|v| get_double(v))
                .ok_or_else(|| format!("time series {}: a time needs a value", r[0]))?;
            series[j].x.push(x);
            series[j].y.push(y);
            k += 2;
        }
    }

    // [RAINGAGES]: Name Format Interval SCF TIMESERIES Series, or
    // Name Format Interval SCF FILE File Station Units [Start].
    let mut gage_ix = HashMap::new();
    let mut gages = Vec::new();
    let mut rain_files = RainFiles::default();
    for r in &s.gages {
        if r.len() < 5 {
            return Err(format!("[RAINGAGES] line needs 5 fields: {}", r.join(" ")));
        }
        if kw(&r[4], "FILE") {
            gage_ix.insert(r[0].clone(), gages.len());
            gages.push(read_file_gage(r, &units, s, &mut rain_files, &mut series)?);
            continue;
        }
        if !kw(&r[4], "TIMESERIES") || r.len() < 6 {
            return Err(format!(
                "rain gage {}: expected TIMESERIES and a name",
                r[0]
            ));
        }
        let rain_type = RainType::from_keyword(&r[1])
            .ok_or_else(|| format!("rain gage {}: rain type {}", r[0], r[1]))?;
        let interval = if let Some(h) = get_double(&r[2]) {
            (h * 3600.0 + 0.5).floor()
        } else {
            let t = str_to_time(&r[2]).ok_or_else(|| format!("rain gage {}: interval", r[0]))?;
            (t * 86_400.0 + 0.5).floor()
        };
        if interval <= 0.0 {
            return Err(format!("rain gage {}: interval must be positive", r[0]));
        }
        let scf = get_double(&r[3]).ok_or_else(|| format!("rain gage {}: SCF", r[0]))?;
        let ts = *series_ix
            .get(&r[5])
            .ok_or_else(|| format!("rain gage {} names unknown time series {}", r[0], r[5]))?;
        gage_ix.insert(r[0].clone(), gages.len());
        #[allow(clippy::cast_possible_truncation)]
        gages.push(Gage::new(ts, rain_type, interval as i64, scf));
    }
    // EPA SWMM requires strictly increasing times (table_validate).
    for (name, &j) in &series_ix {
        if !series[j].file && series[j].x.windows(2).any(|w| w[1] <= w[0]) {
            return Err(format!("time series {name}: times must increase"));
        }
    }

    let node_ix: HashMap<&str, usize> = nodes
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let sc_ix: HashMap<String, usize> = s
        .subcatchments
        .iter()
        .enumerate()
        .map(|(i, r)| (r[0].clone(), i))
        .collect();

    // Snow pack parameter sets, indexed by first appearance.
    let mut snow_ix: HashMap<String, usize> = HashMap::new();
    let mut snowmelts: Vec<Snowmelt> = Vec::new();
    for r in &s.snowpacks {
        snow_ix.entry(r[0].clone()).or_insert_with(|| {
            snowmelts.push(Snowmelt::new(&r[0]));
            snowmelts.len() - 1
        });
    }

    // [SUBCATCHMENTS]: Name Gage Outlet Area %Imperv Width %Slope CurbLen [SnowPack].
    let mut subcatch = Vec::new();
    for r in &s.subcatchments {
        if r.len() < 8 {
            return Err(format!(
                "[SUBCATCHMENTS] line needs 8 fields: {}",
                r.join(" ")
            ));
        }
        let pack = match r.get(8) {
            Some(n) => Some(
                *snow_ix
                    .get(n)
                    .ok_or_else(|| format!("subcatchment {} names unknown snow pack {n}", r[0]))?,
            ),
            None => None,
        };
        let gage = *gage_ix
            .get(&r[1])
            .ok_or_else(|| format!("subcatchment {} names unknown rain gage {}", r[0], r[1]))?;
        let outlet = match (node_ix.get(r[2].as_str()), sc_ix.get(&r[2])) {
            (Some(_), Some(_)) => {
                return Err(format!(
                    "subcatchment {}: outlet {} is both a node and a subcatchment",
                    r[0], r[2]
                ));
            }
            (Some(&n), None) => Outlet::Node(n),
            (None, Some(&k)) => Outlet::Subcatch(k),
            (None, None) => {
                return Err(format!(
                    "subcatchment {} names unknown outlet {}",
                    r[0], r[2]
                ));
            }
        };
        let mut x = [0.0; 5];
        for i in 0..5 {
            x[i] = get_double(&r[3 + i])
                .filter(|v| *v >= 0.0)
                .ok_or_else(|| format!("subcatchment {}: field {}", r[0], r[3 + i]))?;
        }
        let mut sc = Subcatch::new(&r[0], Some(gage), outlet, x[0], x[1], x[2], x[3], &units);
        sc.snowpack = pack.map(Snowpack::new);
        subcatch.push(sc);
    }
    // [SNOWPACKS] (snow_readMeltParams): Name Surface Cmin Cmax Tbase FWF SD0 FW0 SNN0/SD100,
    // or Name REMOVAL Dplow Fout Fimp Fperv Fimelt Fsub [Subcatch].
    for r in &s.snowpacks {
        if r.len() < 8 {
            return Err(format!("[SNOWPACKS] line needs 8 fields: {}", r.join(" ")));
        }
        let k = snow::WORDS
            .iter()
            .position(|w| kw(&r[1], w))
            .ok_or_else(|| format!("snow pack {}: keyword {}", r[0], r[1]))?;
        let n = if k == snow::REMOVAL { 6 } else { 7 };
        if r.len() < n + 2 {
            return Err(format!(
                "[SNOWPACKS] line needs {} fields: {}",
                n + 2,
                r.join(" ")
            ));
        }
        let mut x = [0.0; 7];
        for i in 0..n {
            x[i] =
                get_double(&r[i + 2]).ok_or_else(|| format!("snow pack {}: {}", r[0], r[i + 2]))?;
        }
        let mut to = None;
        if k == snow::REMOVAL && r.len() >= 9 {
            to = Some(*sc_ix.get(&r[8]).ok_or_else(|| {
                format!(
                    "snow pack {} sends snow to unknown subcatchment {}",
                    r[0], r[8]
                )
            })?);
        }
        snowmelts[snow_ix[&r[0]]].set_params(k, &mut x, to, &units);
    }
    let ignore_snowmelt = match (s.opt)("IGNORE_SNOWMELT") {
        None => false,
        Some(v) if kw(&v, "YES") => true,
        Some(v) if kw(&v, "NO") => false,
        Some(v) => return Err(format!("IGNORE_SNOWMELT {v}")),
    };
    let find_sc = |name: &str| -> Result<usize, String> {
        sc_ix
            .get(name)
            .copied()
            .ok_or_else(|| format!("unknown subcatchment {name}"))
    };

    // [SUBAREAS]: Subcatch N-Imperv N-Perv S-Imperv S-Perv PctZero RouteTo [PctRouted].
    for r in &s.subareas {
        if r.len() < 7 {
            return Err(format!("[SUBAREAS] line needs 7 fields: {}", r.join(" ")));
        }
        let j = find_sc(&r[0])?;
        let mut x = [0.0; 5];
        for i in 0..5 {
            x[i] = get_double(&r[1 + i])
                .filter(|v| *v >= 0.0)
                .ok_or_else(|| format!("subareas of {}: field {}", r[0], r[1 + i]))?;
        }
        let route = if kw(&r[6], "OUTLET") {
            RouteTo::Outlet
        } else if kw(&r[6], "IMPERV") {
            RouteTo::Imperv
        } else if kw(&r[6], "PERV") {
            RouteTo::Perv
        } else {
            return Err(format!("subareas of {}: routing {}", r[0], r[6]));
        };
        let routed = match r.get(7) {
            Some(v) => Some(
                get_double(v)
                    .filter(|p| (0.0..=100.0).contains(p))
                    .ok_or_else(|| format!("subareas of {}: percent routed {v}", r[0]))?,
            ),
            None => None,
        };
        subcatch[j].set_subareas(x[0], x[1], x[2], x[3], x[4], route, routed, &units);
    }

    // [INFILTRATION]: Subcatch p1 p2 ... [Method].
    for r in &s.infiltration {
        let j = find_sc(&r[0])?;
        let mut ntoks = r.len();
        let mut m = default_method;
        if let Some(k) = Method::from_keyword(&r[ntoks - 1]) {
            m = k;
            ntoks -= 1;
        }
        let n = match m {
            Method::Horton | Method::ModHorton => 5,
            _ => 4,
        };
        if ntoks < n {
            return Err(format!(
                "[INFILTRATION] line needs {n} fields: {}",
                r.join(" ")
            ));
        }
        let mut x = [0.0; 5];
        for i in 1..n {
            x[i - 1] = get_double(&r[i])
                .ok_or_else(|| format!("infiltration of {}: field {}", r[0], r[i]))?;
        }
        if matches!(m, Method::Horton | Method::ModHorton) && ntoks > n {
            x[n - 1] = get_double(&r[n])
                .ok_or_else(|| format!("infiltration of {}: field {}", r[0], r[n]))?;
        }
        subcatch[j].infil = Some(
            Infil::new(m, x, units.rainfall(), units.raindepth())
                .ok_or_else(|| format!("infiltration of {}: invalid parameters", r[0]))?,
        );
    }

    // [LID_CONTROLS], line by line in file order as EPA SWMM reads them.
    let mut lid_ix: HashMap<String, usize> = HashMap::new();
    let mut lid_procs: Vec<LidProc> = Vec::new();
    for r in &s.lid_controls {
        lid_ix.entry(r[0].clone()).or_insert_with(|| {
            lid_procs.push(LidProc::new(&r[0]));
            lid_procs.len() - 1
        });
    }
    for r in &s.lid_controls {
        if r.len() < 2 {
            return Err(format!(
                "[LID_CONTROLS] line needs 2 fields: {}",
                r.join(" ")
            ));
        }
        let p = &mut lid_procs[lid_ix[&r[0]]];
        if let Some(t) = LidType::from_keyword(&r[1]) {
            p.lid_type = Some(t);
            continue;
        }
        let nums = |from: usize, to: usize| -> Result<Vec<f64>, String> {
            if r.len() < to {
                return Err(format!(
                    "[LID_CONTROLS] line needs {to} fields: {}",
                    r.join(" ")
                ));
            }
            (from..to)
                .map(|i| {
                    get_double(&r[i])
                        .filter(|v| *v >= 0.0)
                        .ok_or_else(|| format!("LID control {}: field {}", r[0], r[i]))
                })
                .collect()
        };
        let (rd, rf) = (units.raindepth(), units.rainfall());
        let layer = r[1].to_ascii_uppercase();
        if layer.starts_with("SURFACE") {
            let mut x = nums(2, 7)?;
            if x[1] >= 1.0 {
                return Err(format!("LID control {}: vegetation volume fraction", r[0]));
            }
            if x[0] == 0.0 {
                x[1] = 0.0;
            }
            p.surface.thickness = x[0] / rd;
            p.surface.void_frac = 1.0 - x[1];
            p.surface.roughness = x[2];
            p.surface.surf_slope = x[3] / 100.0;
            p.surface.side_slope = x[4];
        } else if layer.starts_with("SOIL") {
            let x = nums(2, 9)?;
            p.soil.thickness = x[0] / rd;
            p.soil.porosity = x[1];
            p.soil.field_cap = x[2];
            p.soil.wilt_point = x[3];
            p.soil.k_sat = x[4] / rf;
            p.soil.k_slope = x[5];
            p.soil.suction = x[6] / rd;
        } else if layer.starts_with("STORAGE") {
            let mut x = nums(2, 6)?;
            let covered = r.get(6).is_some_and(|v| kw(v, "YES"));
            x[1] /= x[1] + 1.0;
            p.storage.thickness = x[0] / rd;
            p.storage.void_frac = x[1];
            p.storage.k_sat = x[2] / rf;
            p.storage.clog_factor = x[3];
            p.storage.covered = covered;
        } else if layer.starts_with("PAVEMENT") {
            let mut x = nums(2, 7)?;
            let regen_days = match r.get(7) {
                Some(v) => get_double(v)
                    .filter(|d| *d >= 0.0)
                    .ok_or_else(|| format!("LID control {}: field {v}", r[0]))?,
                None => 0.0,
            };
            let regen_degree = match r.get(8) {
                Some(v) => get_double(v)
                    .filter(|d| (0.0..=1.0).contains(d))
                    .ok_or_else(|| format!("LID control {}: field {v}", r[0]))?,
                None => 0.0,
            };
            x[1] /= x[1] + 1.0;
            p.pavement.thickness = x[0] / rd;
            p.pavement.void_frac = x[1];
            p.pavement.imperv_frac = x[2];
            p.pavement.k_sat = x[3] / rf;
            p.pavement.clog_factor = x[4];
            p.pavement.regen_days = regen_days;
            p.pavement.regen_degree = regen_degree;
        } else if layer.starts_with("DRAINMAT") {
            if r.len() < 5 {
                return Err(format!(
                    "[LID_CONTROLS] line needs 5 fields: {}",
                    r.join(" ")
                ));
            }
            if p.lid_type == Some(LidType::GreenRoof) {
                let x = nums(2, 5)?;
                p.drain_mat.thickness = x[0] / rd;
                p.drain_mat.void_frac = x[1];
                p.drain_mat.roughness = x[2];
            }
        } else if layer.starts_with("DRAIN") {
            if r.len() < 6 {
                return Err(format!(
                    "[LID_CONTROLS] line needs 6 fields: {}",
                    r.join(" ")
                ));
            }
            let mut x = [0.0; 6];
            for i in 2..8 {
                if r.len() > i {
                    x[i - 2] = get_double(&r[i])
                        .filter(|v| *v >= 0.0)
                        .ok_or_else(|| format!("LID control {}: field {}", r[0], r[i]))?;
                }
            }
            p.drain.coeff = x[0];
            p.drain.expon = x[1];
            p.drain.offset = x[2] / rd;
            p.drain.delay = x[3] * 3600.0;
            p.drain.h_open = x[4] / rd;
            p.drain.h_close = x[5] / rd;
            // The control curve, of any type, by name (EPA SWMM's `project_findObject` ignores
            // case); its points are used as written.
            p.drain.q_curve = None;
            if r.len() >= 9 {
                let c = s
                    .curves
                    .iter()
                    .find(|(k, _)| strcomp(k, &r[8]))
                    .ok_or_else(|| format!("LID control {}: unknown curve {}", r[0], r[8]))?;
                p.drain.q_curve = Some(c.1.1.clone());
            }
        } else if layer.starts_with("REMOVALS") {
            return Err(format!(
                "LID control {}: pollutant removals are not read (no water quality)",
                r[0]
            ));
        } else {
            return Err(format!("LID control {}: unknown layer {}", r[0], r[1]));
        }
    }

    // [LID_USAGE]: Subcatch LID Number Area Width InitSat FromImp ToPerv
    // [RptFile DrainTo FromPerv]. EPA SWMM puts each new unit at the head of its
    // subcatchment's list.
    let len = units.length();
    let mut rpt_paths = std::collections::HashSet::new();
    for r in &s.lid_usage {
        if r.len() < 8 {
            return Err(format!("[LID_USAGE] line needs 8 fields: {}", r.join(" ")));
        }
        let j = find_sc(&r[0])?;
        let k = *lid_ix
            .get(&r[1])
            .ok_or_else(|| format!("LID usage in {} names unknown LID {}", r[0], r[1]))?;
        let n = atoi(&r[2]);
        if n < 0 {
            return Err(format!("LID usage in {}: number {}", r[0], r[2]));
        }
        if n == 0 {
            continue;
        }
        let mut x = [0.0; 6];
        for i in 3..=7 {
            x[i - 3] = get_double(&r[i])
                .filter(|v| *v >= 0.0)
                .ok_or_else(|| format!("LID usage in {}: field {}", r[0], r[i]))?;
        }
        if x[2] > 100.0 || x[3] > 100.0 {
            return Err(format!("LID usage in {}: a percentage over 100", r[0]));
        }
        // A detailed report file (`createLidRptFile`, `initLidRptFile`).
        let rpt = if r.len() >= 9 && r[8] != "*" {
            if !rpt_paths.insert(r[8].clone()) {
                return Err(format!(
                    "LID usage in {}: report file {} is named twice",
                    r[0], r[8]
                ));
            }
            Some(LidRpt::new(r[8].clone(), &s.title, &r[1], &r[0], us_units))
        } else {
            None
        };
        let mut drain_to = DrainTo::Outlet;
        if r.len() >= 10 && r[9] != "*" {
            drain_to = if let Some(&s) = sc_ix.get(&r[9]) {
                DrainTo::Subcatch(s)
            } else if let Some(&n) = node_ix.get(r[9].as_str()) {
                DrainTo::Node(n)
            } else {
                return Err(format!("LID usage in {} drains to unknown {}", r[0], r[9]));
            };
        }
        if let Some(v) = r.get(10) {
            x[5] = get_double(v)
                .filter(|p| (0.0..=100.0).contains(p))
                .ok_or_else(|| format!("LID usage in {}: field {v}", r[0]))?;
        }
        let unit = LidUnit::new(
            k,
            n,
            x[0] / (len * len),
            x[1] / len,
            x[2] / 100.0,
            x[3] / 100.0,
            x[4] > 0.0,
            x[5] / 100.0,
            drain_to,
        );
        let mut unit = unit;
        unit.rpt = rpt;
        subcatch[j].lids.insert(0, unit);
    }

    let patterns = read_patterns(&s.patterns)?;
    let climate = read_climate(s, &units, &series_ix, &patterns, &sc_ix, &mut subcatch)?;
    // A gage reading the series that evaporation or temperature is read from would share its
    // read position with them in EPA SWMM; Inundate keeps them apart, so refuses that.
    for g in &gages {
        if matches!(climate.evap_type, EvapType::Timeseries(k) if k == g.series)
            || matches!(climate.temp_source, TempSource::Series(k) if k == g.series)
        {
            return Err("a rain gage reads the time series used for evaporation or \
                        temperature"
                .into());
        }
    }
    let (unit_hyds, rdii_inflows, ignore_rdii) =
        read_rdii(s, &units, &gage_ix, &node_ix, &mut gages)?;
    let (aquifers, ignore_groundwater) = read_groundwater(
        s,
        &units,
        &patterns,
        &sc_ix,
        &node_ix,
        inverts,
        &mut subcatch,
    )?;
    let runoff = Runoff::new(Input {
        units,
        start,
        end,
        wet_step,
        dry_step,
        dry_days,
        climate,
        series,
        gages,
        subcatch,
        lid_procs,
        aquifers,
        ignore_groundwater,
        snowmelts,
        ignore_snowmelt,
        unit_hyds,
        rdii_inflows,
        ignore_rdii,
    })?;
    let subcatch_ids = runoff
        .subcatchments()
        .iter()
        .map(|s| s.id.clone())
        .collect();
    let record = runoff.run(nodes.len(), report_step_s)?;
    Ok(RunoffReport {
        subcatch_ids,
        record,
        units,
        node_ids: nodes.to_vec(),
    })
}

/// `[HYDROGRAPHS]` and `[RDII]` as EPA SWMM reads them (`rdii_readUnitHydParams`,
/// `readOldUHFormat`, `rdii_readRdiiInflow`), with `IGNORE_RDII`. A gage named by a unit
/// hydrograph group counts as used, as in EPA SWMM.
#[allow(clippy::type_complexity)]
fn read_rdii(
    s: &Sections<'_>,
    units: &Units,
    gage_ix: &HashMap<String, usize>,
    node_ix: &HashMap<&str, usize>,
    gages: &mut [Gage],
) -> Result<(Vec<UnitHyd>, Vec<RdiiInflow>, bool), String> {
    let mut uh_ix: HashMap<String, usize> = HashMap::new();
    let mut uhs: Vec<UnitHyd> = Vec::new();
    for r in &s.hydrographs {
        uh_ix.entry(r[0].clone()).or_insert_with(|| {
            uhs.push(UnitHyd::new(&r[0]));
            uhs.len() - 1
        });
    }
    let num = |t: &str, id: &str| get_double(t).ok_or_else(|| format!("unit hydrograph {id}: {t}"));
    for r in &s.hydrographs {
        let j = uh_ix[&r[0]];
        if r.len() == 2 {
            let g = *gage_ix.get(&r[1]).ok_or_else(|| {
                format!("unit hydrograph {} names unknown rain gage {}", r[0], r[1])
            })?;
            uhs[j].rain_gage = g;
            gages[g].is_used = true;
            continue;
        }
        if r.len() < 6 {
            return Err(format!(
                "[HYDROGRAPHS] line needs 6 fields: {}",
                r.join(" ")
            ));
        }
        // datetime_findMonth: the first three letters, ignoring case.
        let b = r[1].to_ascii_uppercase();
        let m = [
            "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC",
        ]
        .iter()
        .position(|w| b.len() >= 3 && &b[..3] == *w)
        .map_or(0, |i| i + 1);
        if m == 0 && !kw(&r[1], "ALL") {
            return Err(format!("unit hydrograph {}: month {}", r[0], r[1]));
        }
        if let Some(k) = rdii::UH_TYPES.iter().position(|w| kw(&r[2], w)) {
            let mut x = [0.0; 6];
            for i in 0..3 {
                x[i] = num(&r[i + 3], &r[0])?;
            }
            for i in 3..6 {
                if r.len() > i + 3 {
                    x[i] = num(&r[i + 3], &r[0])?;
                }
            }
            uhs[j].set_params(k, m, &x);
        } else {
            // readOldUHFormat: three R-T-K sets, then the initial abstraction.
            if r.len() < 11 {
                return Err(format!(
                    "[HYDROGRAPHS] line needs 11 fields: {}",
                    r.join(" ")
                ));
            }
            let mut p = [0.0; 9];
            for i in 0..9 {
                p[i] = num(&r[i + 2], &r[0])?;
            }
            let mut x = [0.0; 6];
            for i in 0..3 {
                if r.len() > i + 11 {
                    x[i + 3] = num(&r[i + 11], &r[0])?;
                }
            }
            for k in 0..3 {
                for i in 0..3 {
                    x[i] = p[3 * k + i];
                    uhs[j].set_params(k, m, &x);
                }
            }
        }
    }
    let mut by_node: HashMap<usize, RdiiInflow> = HashMap::new();
    for r in &s.rdii {
        if r.len() < 3 {
            return Err(format!("[RDII] line needs 3 fields: {}", r.join(" ")));
        }
        let node = *node_ix
            .get(r[0].as_str())
            .ok_or_else(|| format!("[RDII] names unknown node {}", r[0]))?;
        let unit_hyd = *uh_ix
            .get(&r[1])
            .ok_or_else(|| format!("[RDII] names unknown unit hydrograph {}", r[1]))?;
        let a = get_double(&r[2])
            .filter(|a| *a >= 0.0)
            .ok_or_else(|| format!("RDII of {}: area {}", r[0], r[2]))?;
        by_node.insert(
            node,
            RdiiInflow {
                node,
                unit_hyd,
                area: a / units.landarea(),
            },
        );
    }
    let mut inflows: Vec<RdiiInflow> = by_node.into_values().collect();
    inflows.sort_by_key(|f| f.node);
    let ignore = match (s.opt)("IGNORE_RDII") {
        None => false,
        Some(v) if kw(&v, "YES") => true,
        Some(v) if kw(&v, "NO") => false,
        Some(v) => return Err(format!("IGNORE_RDII {v}")),
    };
    Ok((uhs, inflows, ignore))
}

/// `[AQUIFERS]`, `[GROUNDWATER]` and `[GWF]` as EPA SWMM reads them
/// (`gwater_readAquiferParams`, `gwater_readGroundwaterParams`, `gwater_readFlowExpression`),
/// with `IGNORE_GROUNDWATER`. `inverts` are the nodes' invert elevations in user units.
fn read_groundwater(
    s: &Sections<'_>,
    units: &Units,
    patterns: &HashMap<String, (bool, [f64; 24])>,
    sc_ix: &HashMap<String, usize>,
    node_ix: &HashMap<&str, usize>,
    inverts: &[f64],
    subcatch: &mut [Subcatch],
) -> Result<(Vec<Aquifer>, bool), String> {
    let mut aquifers: Vec<Aquifer> = Vec::new();
    let mut aq_ix: HashMap<String, usize> = HashMap::new();
    for r in &s.aquifers {
        if r.len() < 13 {
            return Err(format!("[AQUIFERS] line needs 13 fields: {}", r.join(" ")));
        }
        if aq_ix.contains_key(&r[0]) {
            return Err(format!("aquifer {} is defined twice", r[0]));
        }
        let mut x = [0.0; 12];
        for i in 1..13 {
            x[i - 1] = get_double(&r[i]).ok_or_else(|| format!("aquifer {}: {}", r[0], r[i]))?;
        }
        let mut a = Aquifer::new(&r[0], x, units);
        if r.len() > 13 {
            let (monthly, f) = patterns
                .get(&r[13])
                .ok_or_else(|| format!("aquifer {}: unknown pattern {}", r[0], r[13]))?;
            let mut m = [0.0; 12];
            m.copy_from_slice(&f[..12]);
            a.upper_evap_pat = Some(m);
            a.pat_not_monthly = !monthly;
        }
        aq_ix.insert(r[0].clone(), aquifers.len());
        aquifers.push(a);
    }
    for r in &s.groundwater {
        if r.len() < 3 {
            return Err(format!(
                "[GROUNDWATER] line needs 3 fields: {}",
                r.join(" ")
            ));
        }
        let j = *sc_ix
            .get(&r[0])
            .ok_or_else(|| format!("[GROUNDWATER] names unknown subcatchment {}", r[0]))?;
        if r.len() < 11 {
            return Err(format!(
                "[GROUNDWATER] line needs 11 fields: {}",
                r.join(" ")
            ));
        }
        let k = *aq_ix
            .get(&r[1])
            .ok_or_else(|| format!("[GROUNDWATER] names unknown aquifer {}", r[1]))?;
        let n = *node_ix
            .get(r[2].as_str())
            .ok_or_else(|| format!("[GROUNDWATER] names unknown node {}", r[2]))?;
        let mut x = [0.0; 7];
        for i in 0..7 {
            x[i] = get_double(&r[i + 3])
                .ok_or_else(|| format!("groundwater of {}: {}", r[0], r[i + 3]))?;
        }
        let mut opt = [None; 4];
        for i in 0..4 {
            let m = i + 10;
            if r.len() > m && !r[m].starts_with('*') {
                opt[i] = Some(
                    get_double(&r[m])
                        .ok_or_else(|| format!("groundwater of {}: {}", r[0], r[m]))?,
                );
            }
        }
        // EPA SWMM keeps a subcatchment's flow expressions apart from its groundwater object.
        let (lat, deep) = subcatch[j]
            .groundwater
            .take()
            .map_or((None, None), |g| (g.lat_expr, g.deep_expr));
        let mut gw = Groundwater::new(k, n, inverts[n] / units.length(), x, opt, units);
        gw.lat_expr = lat;
        gw.deep_expr = deep;
        subcatch[j].groundwater = Some(gw);
    }
    let mut exprs: HashMap<usize, (Option<Expr>, Option<Expr>)> = HashMap::new();
    for r in &s.gwf {
        if r.len() < 3 {
            return Err(format!("[GWF] line needs 3 fields: {}", r.join(" ")));
        }
        let j = *sc_ix
            .get(&r[0])
            .ok_or_else(|| format!("[GWF] names unknown subcatchment {}", r[0]))?;
        let lat = if kw(&r[1], "LAT") {
            true
        } else if kw(&r[1], "DEEP") {
            false
        } else {
            return Err(format!("[GWF] of {}: keyword {}", r[0], r[1]));
        };
        let text = r[2..].join(" ");
        let e = Expr::parse(&text, &gwater::var_index)
            .ok_or_else(|| format!("[GWF] of {}: not a valid math expression", r[0]))?;
        let slot = exprs.entry(j).or_default();
        if lat {
            slot.0 = Some(e);
        } else {
            slot.1 = Some(e);
        }
    }
    for (j, (lat, deep)) in exprs {
        if let Some(gw) = &mut subcatch[j].groundwater {
            if lat.is_some() {
                gw.lat_expr = lat;
            }
            if deep.is_some() {
                gw.deep_expr = deep;
            }
        }
    }
    let ignore = match (s.opt)("IGNORE_GROUNDWATER") {
        None => false,
        Some(v) if kw(&v, "YES") => true,
        Some(v) if kw(&v, "NO") => false,
        Some(v) => return Err(format!("IGNORE_GROUNDWATER {v}")),
    };
    if !ignore {
        for sc in subcatch.iter() {
            if sc
                .groundwater
                .as_ref()
                .is_some_and(Groundwater::reads_node_depth)
            {
                return Err(format!(
                    "groundwater of {}: its flow reads the node's water depth, which comes from \
                     routing (give a fixed surface water depth): not supported yet",
                    sc.id
                ));
            }
        }
    }
    Ok((aquifers, ignore))
}

/// `[EVAPORATION]`, `[TEMPERATURE]` and `[ADJUSTMENTS]` as EPA SWMM reads them
/// (`climate_readEvapParams`, `climate_readParams`, `climate_readAdjustments`), with the
/// subcatchments' monthly patterns.
#[allow(clippy::too_many_lines)]
fn read_climate(
    s: &Sections<'_>,
    units: &Units,
    series_ix: &HashMap<String, usize>,
    patterns: &HashMap<String, (bool, [f64; 24])>,
    sc_ix: &HashMap<String, usize>,
    subcatch: &mut [Subcatch],
) -> Result<ClimateInput, String> {
    let mut c = ClimateInput::default();
    let find_series = |name: &str| -> Result<usize, String> {
        series_ix
            .get(name)
            .copied()
            .ok_or_else(|| format!("unknown time series {name}"))
    };
    // A monthly pattern's twelve factors; another type of pattern is ignored, as EPA SWMM
    // ignores it.
    let monthly = |name: &str| -> Result<Option<[f64; 12]>, String> {
        let (m, f) = patterns
            .get(name)
            .ok_or_else(|| format!("unknown pattern {name}"))?;
        let mut x = [0.0; 12];
        x.copy_from_slice(&f[..12]);
        Ok(m.then_some(x))
    };
    for r in &s.evaporation {
        let k = &r[0];
        if kw(k, "RECOVERY") {
            let name = r.get(1).ok_or("evaporation RECOVERY needs a pattern")?;
            c.recovery = monthly(name)?;
            continue;
        }
        if kw(k, "DRY_ONLY") {
            let v = r.get(1).ok_or("evaporation DRY_ONLY needs YES or NO")?;
            c.dry_only = if strcomp(v, "NO") {
                false
            } else if strcomp(v, "YES") {
                true
            } else {
                return Err(format!("evaporation DRY_ONLY {v}"));
            };
            continue;
        }
        let is_temp = kw(k, "TEMPERATURE");
        if !is_temp && r.len() < 2 {
            return Err(format!(
                "[EVAPORATION] line needs 2 fields: {}",
                r.join(" ")
            ));
        }
        if kw(k, "CONSTANT") {
            let x = get_double(&r[1]).ok_or_else(|| format!("evaporation {}", r[1]))?;
            c.evap_type = EvapType::Constant;
            c.monthly_evap = [x; 12];
        } else if kw(k, "MONTHLY") {
            c.evap_type = EvapType::Monthly;
            c.monthly_evap = twelve(r, 1, "evaporation MONTHLY")?;
        } else if kw(k, "TIMESERIES") {
            c.evap_type = EvapType::Timeseries(find_series(&r[1])?);
        } else if is_temp {
            c.evap_type = EvapType::Temperature;
        } else if kw(k, "FILE") {
            c.evap_type = EvapType::File;
            if r.len() > 1 {
                c.pan_coeff = twelve(r, 1, "evaporation FILE pan coefficients")?;
            }
        } else {
            return Err(format!("evaporation {k}"));
        }
    }
    for r in &s.temperature {
        let k = &r[0];
        if kw(k, "TIMESERIES") {
            let name = r.get(1).ok_or("temperature TIMESERIES needs a name")?;
            c.temp_source = TempSource::Series(find_series(name)?);
        } else if kw(k, "FILE") {
            let name = r.get(1).ok_or("temperature FILE needs a file name")?;
            c.temp_source = TempSource::File;
            let text = (s.read_file)(name).map_err(|e| format!("climate file {name}: {e}"))?;
            c.file = Some((name.clone(), text));
            c.file_start = inundate_hydrology::datetime::NO_DATE;
            if let Some(d) = r.get(2)
                && !d.starts_with('*')
            {
                c.file_start =
                    str_to_date(d).ok_or_else(|| format!("climate file start date {d}"))?;
            }
            c.file_units = None;
            if let Some(u) = r.get(3) {
                c.file_units = Some(if kw(u, "C10") {
                    FileUnits::C10
                } else if kw(u, "C") {
                    FileUnits::C
                } else if kw(u, "F") {
                    FileUnits::F
                } else {
                    return Err(format!("climate file units {u}"));
                });
            }
        } else if kw(k, "WINDSPEED") {
            let v = r.get(1).ok_or("WINDSPEED needs MONTHLY or FILE")?;
            if strcomp(v, "FILE") {
                c.wind_from_file = true;
            } else {
                c.wind_from_file = false;
                c.wind_monthly = twelve(r, 2, "WINDSPEED MONTHLY")?;
            }
        } else if kw(k, "SNOWMELT") {
            if r.len() < 7 {
                return Err(format!("SNOWMELT needs 6 values: {}", r.join(" ")));
            }
            let mut x = [0.0; 6];
            for i in 1..7 {
                x[i - 1] = get_double(&r[i]).ok_or_else(|| format!("SNOWMELT {}", r[i]))?;
            }
            if units.si {
                x[0] = 9. / 5. * x[0] + 32.0;
            }
            c.snotmp = x[0];
            c.tipm = x[1];
            c.rnm = x[2];
            c.elev = x[3] / units.length();
            c.anglat = x[4];
            c.dtlong = x[5] / 60.0;
        } else if kw(k, "ADC") {
            if r.len() < 12 {
                return Err(format!("ADC needs 10 values: {}", r.join(" ")));
            }
            let i = if kw(&r[1], "IMPERV") {
                0
            } else if kw(&r[1], "PERV") {
                1
            } else {
                return Err(format!("ADC {}", r[1]));
            };
            for j in 0..10 {
                c.adc[i][j] = get_double(&r[j + 2])
                    .filter(|y| (0.0..=1.0).contains(y))
                    .ok_or_else(|| format!("ADC {}", r[j + 2]))?;
            }
        } else {
            return Err(format!("[TEMPERATURE] keyword {k}"));
        }
    }
    for (row, r) in s.adjustments.iter().enumerate() {
        if r.len() == 1 {
            continue;
        }
        let k = &r[0];
        if kw(k, "TEMP") {
            c.adjust_temp = twelve(r, 1, "TEMPERATURE adjustments")?;
        } else if kw(k, "EVAP") {
            c.adjust_evap = twelve(r, 1, "EVAPORATION adjustments")?;
        } else if kw(k, "RAIN") {
            c.adjust_rain = twelve(r, 1, "RAINFALL adjustments")?;
        } else if kw(k, "CONDUCT") {
            c.adjust_hydcon = twelve(r, 1, "CONDUCTIVITY adjustments")?;
            for v in &mut c.adjust_hydcon {
                if *v <= 0.0 {
                    *v = 1.0;
                }
            }
        } else if kw(k, "N-PERV") || kw(k, "DSTORE") || kw(k, "INFIL") {
            if r.len() < 3 {
                return Err(format!(
                    "[ADJUSTMENTS] line needs 3 fields: {}",
                    r.join(" ")
                ));
            }
            let j = *sc_ix
                .get(&r[1])
                .ok_or_else(|| format!("adjustment for unknown subcatchment {}", r[1]))?;
            let mut p = monthly(&r[2])?;
            if s.adjustments_reset.contains(&row) {
                p = None;
            }
            if kw(k, "N-PERV") {
                subcatch[j].nperv_pattern = p;
            } else if kw(k, "DSTORE") {
                subcatch[j].dstore_pattern = p;
            } else {
                subcatch[j].infil_pattern = p;
            }
        } else {
            return Err(format!("[ADJUSTMENTS] keyword {k}"));
        }
    }
    Ok(c)
}

/// Whether the evaporation rate can be other than zero at some time.
pub(crate) fn evaporation_possible(evaporation: &Rows, adjustments: &Rows) -> bool {
    let mut zero = true;
    for r in evaporation {
        let k = &r[0];
        if kw(k, "RECOVERY") || kw(k, "DRY_ONLY") {
            continue;
        }
        zero = if kw(k, "CONSTANT") || kw(k, "MONTHLY") {
            r[1..].iter().all(|v| get_double(v) == Some(0.0))
        } else {
            false
        };
    }
    let adjusted = adjustments
        .iter()
        .any(|r| kw(&r[0], "EVAP") && r[1..].iter().any(|v| get_double(v) != Some(0.0)));
    !zero || adjusted
}

/// The rain files read so far: each station's record, from the first gage that names it, and
/// the file it came from (`rain.c`'s interface file, where `findGageInFile` takes the first
/// header with the gage's station ID).
#[derive(Default)]
struct RainFiles {
    stations: Vec<(String, String, RainRecord)>,
}

/// A rain gage reading a rain file (`gage_readParams`, `readGageFileFormat`), with its record
/// read as `rain.c` reads it.
fn read_file_gage(
    r: &[String],
    units: &Units,
    s: &Sections<'_>,
    files: &mut RainFiles,
    series: &mut Vec<Series>,
) -> Result<Gage, String> {
    if r.len() < 8 {
        return Err(format!(
            "[RAINGAGES] FILE line needs 8 fields: {}",
            r.join(" ")
        ));
    }
    let rain_type = RainType::from_keyword(&r[1])
        .ok_or_else(|| format!("rain gage {}: rain type {}", r[0], r[1]))?;
    let interval = if let Some(h) = get_double(&r[2]) {
        h * 3600.0
    } else {
        let t = str_to_time(&r[2]).ok_or_else(|| format!("rain gage {}: interval", r[0]))?;
        (t * 86_400.0 + 0.5).floor()
    };
    if interval <= 0.0 {
        return Err(format!("rain gage {}: interval must be positive", r[0]));
    }
    let scf = get_double(&r[3]).ok_or_else(|| format!("rain gage {}: SCF", r[0]))?;
    let mm = if kw(&r[7], "IN") {
        false
    } else if kw(&r[7], "MM") {
        true
    } else {
        return Err(format!("rain gage {}: units {}", r[0], r[7]));
    };
    let mut start = inundate_hydrology::datetime::NO_DATE;
    if let Some(d) = r.get(8)
        && !d.starts_with('*')
    {
        let d = str_to_date(d).ok_or_else(|| format!("rain gage {}: start date {d}", r[0]))?;
        // EPA SWMM stores it through a float (`x[4] = (float) aDate`).
        #[allow(clippy::cast_possible_truncation)]
        {
            start = f64::from(d as f32);
        }
    }
    let (fname, station) = (&r[5], &r[6]);
    // rainFileConflict: one station, two files.
    if files
        .stations
        .iter()
        .any(|(st, f, _)| st.eq_ignore_ascii_case(station) && !f.eq_ignore_ascii_case(fname))
    {
        return Err(format!(
            "rain gage {}: station {station} is read from another file too",
            r[0]
        ));
    }
    if !files.stations.iter().any(|(st, _, _)| st == station) {
        let text = (s.read_file)(fname).map_err(|e| format!("rain gage {}: {e}", r[0]))?;
        #[allow(clippy::cast_possible_truncation)]
        let g = RainFileGage {
            rain_type,
            interval: interval as i64,
            station: station.clone(),
            mm,
            start,
        };
        let rec =
            read_rain_file(fname, text, &g).map_err(|e| format!("rain gage {}: {e}", r[0]))?;
        files.stations.push((station.clone(), fname.clone(), rec));
    }
    let rec = &files
        .stations
        .iter()
        .find(|(st, _, _)| st == station)
        .expect("read above")
        .2;
    // OpenSWMM 6 reads a tenth field, a rain scale factor that multiplies the gage's record
    // ("Rainfall Scaling Factors" in its report). EPA SWMM 5.2.4 ignores it; it is read here so
    // that such a file is run as OpenSWMM runs it, not silently at another rainfall.
    let scale = match r.get(9) {
        None => 1.0,
        Some(v) => get_double(v)
            .filter(|x| *x >= 0.0 && x.is_finite())
            .ok_or_else(|| format!("rain gage {}: rain scale factor {v}", r[0]))?,
    };
    if r.len() > 10 {
        return Err(format!("rain gage {}: too many fields", r[0]));
    }
    series.push(Series {
        x: rec.values.iter().map(|v| v.0).collect(),
        y: rec.values.iter().map(|v| f64::from(v.1) * scale).collect(),
        ..Series::default()
    });
    let mut g = Gage::new(series.len() - 1, RainType::Volume, rec.interval, scf);
    g.from_file = true;
    if units.si {
        g.units_factor = 25.40;
    }
    Ok(g)
}

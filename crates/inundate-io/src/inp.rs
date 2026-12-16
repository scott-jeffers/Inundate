//! EPA SWMM 5 `.inp` input (spec 8), hydraulics subset.
//!
//! Reads the sections and options that define a dynamic-wave drainage network: junctions,
//! outfalls, storage units with their area curves, conduits with every closed and tabulated
//! EPA SWMM section, orifices, weirs and outlets, external flow inflows with time series
//! (relative or dated entries), and the routing and reporting times. Everything is converted to SI on input; results are
//! written back in the file's own units.
//!
//! Nothing is ignored silently. Sections that carry no hydraulics (map, tags, labels, report
//! selection) are skipped; options that Inundate's method does not need (SWMM's own solver
//! controls) are listed in [`InpModel::notes`]; anything else is an error.
//!
//! The format follows the EPA SWMM 5.2 User's Manual (Rossman 2022), Appendix D, and EPA SWMM
//! 5.2.4's own readers (public domain), whose behaviour is followed where the manual is silent;
//! each such place names its source file. `tests/inp_swmm.rs` checks decks against EPA SWMM
//! 5.2.4 runs.

use super::{
    Model, ModelError, Outside, RawConduit, RawInflow, RawJunction, RawNetwork, RawOrifice,
    RawOutfall, RawRating, RawStorage, RawSwmmPump, RawWeir, SEGMENT_MARK, SwmmPumpCurve,
    WeirOpening, build_model,
};
use inundate_geom::{AreaCurve, Section, Shape, ShapeKind};
use inundate_hydraulics::step::{
    End, Losses, NormalFlowLimit, Rating, RatingCurve, Roadway, SolverWork, State, StepOptions,
    Structure, StructureKind, Weir, darcy_friction_factor, stable_dt, step,
};
use std::collections::HashMap;

use crate::controls::{ConduitFacts, Context as ControlContext, Controls};
use crate::step_control::{StepControl, StepMemory, next_step, pump_event_step, step_error};
use std::fmt::Write as _;

pub(crate) const FT: f64 = 0.3048;
const CFS: f64 = FT * FT * FT;

/// Conductance of a junction's flooding overflow, m²/s per m of head over its rim: large
/// enough that a node floods within millimetres of its rim (1 m³/s over 1 mm), solved exactly
/// as a clipped outflow (spec 6.1, 8).
pub const FLOOD_CONDUCTANCE: f64 = 1e3;

/// A DUMMY conduit's rating of its first node's depth, `(m, m³/s)`: `FLOOD_CONDUCTANCE`
/// m³/s per metre (spec 8). EPA SWMM passes on all the water reaching the node in the same
/// step (dynwave.c, `findNonConduitFlow`); this holds the node within a few millimetres of its
/// invert for any inflow under 1 m³/s (the pump law also tapers within 1 mm of empty) and
/// passes the same water, solved implicitly.
const DUMMY_RATING: [(f64, f64); 2] = [(0.0, 0.0), (1e3, FLOOD_CONDUCTANCE * 1e3)];

/// Sections with no hydraulic content for a network without subcatchments.
const INERT: &[&str] = &[
    "TITLE",
    "REPORT",
    "TAGS",
    "MAP",
    "COORDINATES",
    "VERTICES",
    "LABELS",
    "SYMBOLS",
    "POLYGONS",
    "BACKDROP",
    "PROFILES",
];

/// SWMM options that steer SWMM's own solver or hydrology, which Inundate does not use.
const SOLVER_OPTIONS: &[&str] = &[
    "INFILTRATION",
    "SKIP_STEADY_STATE",
    "SWEEP_START",
    "SWEEP_END",
    "DRY_DAYS",
    "WET_STEP",
    "DRY_STEP",
    "VARIABLE_STEP",
    "LENGTHENING_STEP",
    "MAX_TRIALS",
    "HEAD_TOLERANCE",
    "SYS_FLOW_TOL",
    "LAT_FLOW_TOL",
    "MINIMUM_STEP",
    "THREADS",
    "MIN_SLOPE",
    "SURCHARGE_METHOD",
];

/// A model read from a `.inp` file.
#[derive(Debug, Clone, PartialEq)]
pub struct InpModel {
    /// The network, in SI.
    pub model: Model,
    /// Whether the file is in US units (feet, ft³/s); results are written in them.
    pub us_units: bool,
    /// Simulation length, s.
    pub duration_s: f64,
    /// Report interval, s.
    pub report_step_s: f64,
    /// Report start, s after the simulation start (a whole number of report steps): no rows
    /// are written before it.
    pub report_start_s: f64,
    /// Routing step from the file, s (an upper bound on Inundate's step).
    pub routing_step_s: f64,
    /// Step options for the model.
    pub options: StepOptions,
    /// Number of links in the file (flooding overflows follow them in the network).
    pub file_links: usize,
    /// The file's `NORMAL_FLOW_LIMITED` (EPA SWMM's default `BOTH` when absent; `None` for
    /// `NONE`). Applied only in the SWMM 5 compatibility mode (spec 8).
    pub swmm_normal_flow: Option<NormalFlowLimit>,
    /// The file's `INERTIAL_DAMPING` is `PARTIAL` (EPA SWMM's default when absent). Applied
    /// only in the SWMM 5 compatibility mode (spec 4.3, 8).
    pub swmm_damping: bool,
    /// Options and settings read but not used, with the reason.
    pub notes: Vec<String>,
    /// Control rules and pump switches, with their state (spec 6.2).
    pub controls: Controls,
    /// The runoff model's record, for a file with subcatchments (spec 8, hydrology).
    pub runoff: Option<crate::hydrology::RunoffReport>,
    /// Step-error control (spec 4.4): off when read; the CLI turns it on.
    pub step_control: Option<StepControl>,
    /// What the step-error control carries between steps, and between a snapshot and its
    /// resumed run.
    pub step_memory: Option<StepMemory>,
}

fn clock_seconds(s: &str) -> Option<f64> {
    // H:MM[:SS] or decimal hours.
    if s.contains(':') {
        let parts: Vec<f64> = s
            .split(':')
            .map(|p| p.parse::<f64>().ok())
            .collect::<Option<_>>()?;
        let (h, m, sec) = (
            parts[0],
            parts.get(1).copied().unwrap_or(0.0),
            parts.get(2).copied().unwrap_or(0.0),
        );
        Some(3600.0 * h + 60.0 * m + sec)
    } else {
        s.parse::<f64>().ok().map(|h| 3600.0 * h)
    }
}

/// A date as days since a fixed epoch (proleptic Gregorian), or `None` if `s` is not a date.
///
/// As EPA SWMM 5.2 reads dates (`datetime.c`, `datetime_strToDate` with its default
/// month-day-year order): month, day and year separated by `/` or `-`, the month a number or
/// its first three letters (`01/15/2002`, `1-15-2002`, `JAN-15-2002`), a year from 1 to 9999 and
/// a day that exists in that month. A token without `/` or `-` is never a date.
pub(crate) fn date_days(s: &str) -> Option<i64> {
    if !s.contains(['/', '-']) {
        return None;
    }
    let p: Vec<&str> = s.split(['/', '-']).collect();
    let [m, d, y] = p[..] else { return None };
    let month = match m.parse::<i64>() {
        Ok(m) => m,
        Err(_) => {
            const MONTHS: [&str; 12] = [
                "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC",
            ];
            let up = m.to_ascii_uppercase();
            1 + MONTHS.iter().position(|n| up == *n)? as i64
        }
    };
    let (d, y): (i64, i64) = (d.parse().ok()?, y.parse().ok()?);
    let leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    let days_in = [
        31,
        if leap { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    if !((1..=9999).contains(&y) && (1..=12).contains(&month)) {
        return None;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    if !(1..=days_in[(month - 1) as usize]).contains(&d) {
        return None;
    }
    let (y, m) = if month <= 2 {
        (y - 1, month + 12)
    } else {
        (y, month)
    };
    Some(365 * y + y / 4 - y / 100 + y / 400 + (153 * (m - 3) + 2) / 5 + d)
}

/// `[PATTERNS]` for dry-weather inflows (EPA SWMM 5.2.4 inflow.c, inflow_readDwfPattern):
/// each pattern's type (0 monthly, 1 daily, 2 hourly, 3 weekend) and up to 24 factors, 1
/// where not given.
fn read_dwf_patterns(rows: &[Vec<String>]) -> Result<HashMap<String, (usize, [f64; 24])>, String> {
    let mut out: HashMap<String, (usize, [f64; 24], usize)> = HashMap::new();
    for r in rows {
        // EPA SWMM's names are case-insensitive (hash.c), so a pattern is keyed in capitals.
        let key = r[0].to_ascii_uppercase();
        let mut n = 1;
        if !out.contains_key(&key) {
            let kind = ["MONTHLY", "DAILY", "HOURLY", "WEEKEND"]
                .iter()
                .position(|k| r[1].eq_ignore_ascii_case(k))
                .ok_or_else(|| format!("pattern {}: type {}", r[0], r[1]))?;
            out.insert(key.clone(), (kind, [1.0; 24], 0));
            n = 2;
        }
        let p = out.get_mut(&key).expect("inserted");
        while r.len() > n && p.2 < 24 {
            p.1[p.2] = inundate_hydrology::datetime::get_double(&r[n])
                .ok_or_else(|| format!("pattern {}: {}", r[0], r[n]))?;
            p.2 += 1;
            n += 1;
        }
    }
    Ok(out.into_iter().map(|(k, v)| (k, (v.0, v.1))).collect())
}

/// The simulation start in EPA SWMM's `DateTime` (days since 30 December 1899).
fn when_days(opts: &HashMap<String, String>) -> Option<f64> {
    use inundate_hydrology::datetime::{str_to_date, str_to_time};
    let d = str_to_date(opts.get("START_DATE")?)?;
    let t = opts
        .get("START_TIME")
        .map_or(Some(0.0), |v| str_to_time(v))?;
    Some(d + t)
}

/// Reads one `[TIMESERIES]` line into its series, as EPA SWMM 5.2 does (`table.c`,
/// `table_readTimeseries`): after the name, any number of `[date] time value` entries. A
/// date sets the series' current day; a time is decimal hours or `H:MM[:SS]` after that
/// day's midnight, or after the simulation start until the series has seen a date (EPA SWMM
/// starts every series' current day at the start date and time, `input.c`). Times are
/// returned in seconds after the simulation start, `start` being its absolute time in
/// seconds on [`date_days`]'s epoch.
fn read_series_line(
    row: &[String],
    start: f64,
    last_day: &mut Option<f64>,
    pts: &mut Vec<(f64, f64)>,
) -> Result<(), String> {
    let mut k = 1;
    while k < row.len() {
        if let Some(d) = date_days(&row[k]) {
            #[allow(clippy::cast_precision_loss)]
            let day = d as f64 * 86_400.0 - start;
            *last_day = Some(day);
            k += 1;
        }
        let (Some(t), Some(v)) = (row.get(k), row.get(k + 1)) else {
            return Err(format!("time series {}: a time needs a value", row[0]));
        };
        let t = clock_seconds(t).ok_or_else(|| format!("time series {}: time {t}", row[0]))?;
        let v: f64 = v
            .parse()
            .map_err(|e| format!("time series {}: value {v}: {e}", row[0]))?;
        pts.push((last_day.unwrap_or(0.0) + t, v));
        k += 2;
    }
    Ok(())
}

/// Reads a SWMM 5 `.inp` file. Conduits longer than `max_segment` (m), if given, are split
/// into equal segments (spec 3.1).
///
/// # Errors
///
/// [`ModelError::Unsupported`] for a section, option or element type outside the subset, or
/// an inconsistent network; [`ModelError::Parse`] for malformed lines.
#[allow(clippy::too_many_lines)]
pub fn parse_inp(text: &str, max_segment: Option<f64>) -> Result<InpModel, ModelError> {
    parse_inp_in(text, max_segment, None)
}

/// A line's tokens as EPA SWMM 5.2.4 splits them (`input.c`, `getTokens`): runs of blanks
/// separate tokens, and a double-quoted run is one token without its quotes, blanks included
/// (an unclosed quote runs to the end of the line). The comment is already cut off.
fn swmm_tokens(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut rest = line;
    loop {
        rest = rest.trim_start_matches([' ', '\t', '\r', '\n']);
        if rest.is_empty() {
            return out;
        }
        if let Some(q) = rest.strip_prefix('"') {
            let end = q.find('"').unwrap_or(q.len());
            out.push(q[..end].to_string());
            rest = q.get(end + 1..).unwrap_or("");
        } else {
            let end = rest.find([' ', '\t', '\r', '\n']).unwrap_or(rest.len());
            out.push(rest[..end].to_string());
            rest = &rest[end..];
        }
    }
}

/// [`parse_inp`] for a file in folder `dir`: files the deck names (time series, climate and
/// rain files) are read relative to it, as EPA SWMM reads them relative to the input file's
/// folder. Without `dir` they are read relative to the working folder.
///
/// # Errors
///
/// As [`parse_inp`], and a named file that cannot be read.
#[allow(clippy::too_many_lines)]
pub fn parse_inp_in(
    text: &str,
    max_segment: Option<f64>,
    dir: Option<&std::path::Path>,
) -> Result<InpModel, ModelError> {
    let read_file = |name: &str| -> Result<String, String> {
        let p = std::path::Path::new(name);
        let path = match dir {
            Some(d) if p.is_relative() => d.join(p),
            _ => p.to_path_buf(),
        };
        std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))
    };
    let parse = |m: String| ModelError::Parse(m);
    let bad = |m: String| ModelError::Unsupported(m);
    let mut sections: Vec<(String, Vec<Vec<String>>)> = Vec::new();
    for raw in text.lines() {
        let line = raw.split(';').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('[') {
            let name = line
                .trim_matches(|c| c == '[' || c == ']')
                .to_ascii_uppercase();
            sections.push((name, Vec::new()));
            continue;
        }
        let Some(last) = sections.last_mut() else {
            return Err(parse(format!("line outside any section: {line}")));
        };
        last.1.push(swmm_tokens(line));
    }
    let mut notes = Vec::new();
    let mut opts: HashMap<String, String> = HashMap::new();
    let get = |name: &str| -> Vec<Vec<String>> {
        sections
            .iter()
            .filter(|(n, _)| n == name)
            .flat_map(|(_, rows)| rows.clone())
            .collect()
    };
    // A section's rows, each with at least `min` fields (EPA SWMM's own minimums, ERR_ITEMS:
    // junc_readParams 2, outfall_readParams 3, link_readXsectParams 6 for the standard
    // shapes, conduit_readParams 7, inflow_readExtInflow 3, table_readTimeseries 3). Shorter lines are errors.
    let rows = |name: &str, min: usize| -> Result<Vec<Vec<String>>, ModelError> {
        let rs = get(name);
        if let Some(r) = rs.iter().find(|r| r.len() < min) {
            return Err(parse(format!(
                "[{name}] line needs at least {min} fields: {}",
                r.join(" ")
            )));
        }
        Ok(rs)
    };
    for (name, _) in &sections {
        let known = INERT.contains(&name.as_str())
            || [
                "OPTIONS",
                "EVAPORATION",
                "JUNCTIONS",
                "OUTFALLS",
                "STORAGE",
                "CURVES",
                "CONDUITS",
                "LOSSES",
                "ORIFICES",
                "WEIRS",
                "OUTLETS",
                "PUMPS",
                "CONTROLS",
                "XSECTIONS",
                "TRANSECTS",
                "INFLOWS",
                "TIMESERIES",
                "RAINGAGES",
                "SUBCATCHMENTS",
                "SUBAREAS",
                "INFILTRATION",
                "LID_CONTROLS",
                "LID_USAGE",
                "TEMPERATURE",
                "ADJUSTMENTS",
                "PATTERNS",
                "DWF",
                "AQUIFERS",
                "GROUNDWATER",
                "GWF",
                "SNOWPACKS",
                "HYDROGRAPHS",
                "RDII",
            ]
            .contains(&name.as_str());
        if !known {
            return Err(bad(format!("section [{name}] is not read yet")));
        }
    }
    for row in get("OPTIONS") {
        let key = row[0].to_ascii_uppercase();
        let val = row[1..].join(" ");
        opts.insert(key, val);
    }
    let opt = |k: &str| opts.get(k).map(String::as_str);
    let us_units = match opt("FLOW_UNITS")
        .unwrap_or("CFS")
        .to_ascii_uppercase()
        .as_str()
    {
        "CFS" => true,
        "CMS" => false,
        u => return Err(bad(format!("FLOW_UNITS {u}: only CFS and CMS are read"))),
    };
    let (len, flow) = if us_units { (FT, CFS) } else { (1.0, 1.0) };
    if let Some(r) = opt("FLOW_ROUTING")
        && !r.eq_ignore_ascii_case("DYNWAVE")
    {
        return Err(bad(format!(
            "FLOW_ROUTING {r}: Inundate routes dynamic waves only"
        )));
    }
    // EPA SWMM ponds only at a junction with a ponded area (dynwave.c, `canPond`; node.c,
    // node_getPondedArea). Such a junction stores water above its full depth over that area
    // and loses none to flooding (spec 8).
    let ponding = match opt("ALLOW_PONDING") {
        None => false,
        Some(p) if p.eq_ignore_ascii_case("NO") => false,
        Some(p) if p.eq_ignore_ascii_case("YES") => true,
        Some(p) => return Err(bad(format!("ALLOW_PONDING {p}: not YES or NO"))),
    };
    if ponding
        && !get("JUNCTIONS")
            .iter()
            .any(|r| r.get(5).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0) > 0.0)
    {
        notes.push(
            "option ALLOW_PONDING YES: no junction has a ponded area, so nothing ponds (as in \
             EPA SWMM)"
                .into(),
        );
    }
    let offsets_are_depths =
        !opt("LINK_OFFSETS").is_some_and(|v| v.eq_ignore_ascii_case("ELEVATION"));
    let options = StepOptions::default();
    // EPA SWMM's partial damping is its default when absent. The core engine keeps full
    // advection at every Froude number; the damping applies only under --swmm5 (spec 4.3, 8).
    let swmm_damping = match opt("INERTIAL_DAMPING")
        .map(str::to_ascii_uppercase)
        .as_deref()
    {
        None | Some("PARTIAL") => true,
        Some("NONE") => false,
        Some(o) => return Err(bad(format!("INERTIAL_DAMPING {o} is not supported"))),
    };
    // EPA SWMM 5.2 reads NORMAL_FLOW_LIMITED as SLOPE, FROUDE, BOTH or NONE, BOTH by default
    // (keywords.c, NormalFlowWords; project.c).
    let swmm_normal_flow = match opt("NORMAL_FLOW_LIMITED")
        .map(str::to_ascii_uppercase)
        .as_deref()
    {
        None | Some("BOTH") => Some(NormalFlowLimit::Both),
        Some("SLOPE") => Some(NormalFlowLimit::Slope),
        Some("FROUDE") => Some(NormalFlowLimit::Froude),
        Some("NONE") => None,
        Some(o) => return Err(bad(format!("NORMAL_FLOW_LIMITED {o} is not supported"))),
    };
    let when = |d: &str, t: &str| -> Result<f64, ModelError> {
        let days = date_days(opt(d).ok_or_else(|| bad(format!("{d} missing")))?)
            .ok_or_else(|| parse(format!("{d}: expected MM/DD/YYYY")))?;
        let secs = clock_seconds(opt(t).unwrap_or("0:00:00"))
            .ok_or_else(|| parse(format!("{t}: expected HH:MM:SS")))?;
        #[allow(clippy::cast_precision_loss)]
        Ok(days as f64 * 86_400.0 + secs)
    };
    let start = when("START_DATE", "START_TIME")?;
    let end = when("END_DATE", "END_TIME")?;
    let duration_s = end - start;
    let report_step_s = clock_seconds(opt("REPORT_STEP").unwrap_or("0:15:00"))
        .ok_or_else(|| parse("REPORT_STEP".into()))?;
    // A report start after the start (EPA SWMM's ReportStart) drops the rows before it. The
    // rows stay at whole report steps from the simulation start, so a report start between
    // them is refused rather than moved.
    let report_start_s = if opts.contains_key("REPORT_START_DATE") {
        let rs = when("REPORT_START_DATE", "REPORT_START_TIME")? - start;
        let k = (rs / report_step_s).round();
        if rs < -1e-6 || (rs - k * report_step_s).abs() > 1e-6 {
            return Err(bad(
                "a report start before the simulation start, or between its report steps, \
                 is not supported yet"
                    .into(),
            ));
        }
        k * report_step_s
    } else {
        0.0
    };
    let routing_step_s = opt("ROUTING_STEP")
        .map(|v| clock_seconds(v).or_else(|| v.parse().ok()))
        .unwrap_or(Some(20.0))
        .ok_or_else(|| parse("ROUTING_STEP".into()))?;
    // ROUTING_STEP is given in seconds in SWMM 5 (possibly as H:MM:SS).
    let routing_step_s = if opt("ROUTING_STEP").is_some_and(|v| !v.contains(':')) {
        opt("ROUTING_STEP")
            .and_then(|v| v.parse().ok())
            .unwrap_or(routing_step_s)
    } else {
        routing_step_s
    };
    if !(duration_s > 0.0 && report_step_s > 0.0 && routing_step_s > 0.0) {
        return Err(bad(
            "need a positive duration, report step and routing step".into(),
        ));
    }
    let junction_area = opt("MIN_SURFAREA")
        .map(|v| {
            v.parse::<f64>()
                .map_err(|e| parse(format!("MIN_SURFAREA: {e}")))
        })
        .transpose()?
        .filter(|&a| a > 0.0)
        .map(|a| a * len * len);
    // RDII needs the hydrology too: its gages, wet step and climate adjustments.
    let has_subcatchments = !get("SUBCATCHMENTS").is_empty() || !get("RDII").is_empty();
    for (k, v) in &opts {
        let used = [
            "FLOW_UNITS",
            "FLOW_ROUTING",
            "ALLOW_PONDING",
            "FORCE_MAIN_EQUATION",
            "LINK_OFFSETS",
            "INERTIAL_DAMPING",
            "NORMAL_FLOW_LIMITED",
            "START_DATE",
            "START_TIME",
            "END_DATE",
            "END_TIME",
            "REPORT_START_DATE",
            "REPORT_START_TIME",
            "REPORT_STEP",
            "ROUTING_STEP",
            "MIN_SURFAREA",
            "RULE_STEP",
        ];
        if used.contains(&k.as_str()) {
            continue;
        }
        // IGNORE_* NO asks for what is modelled anyway, or refused where absent.
        if [
            "IGNORE_RAINFALL",
            "IGNORE_SNOWMELT",
            "IGNORE_GROUNDWATER",
            "IGNORE_RDII",
            "IGNORE_ROUTING",
            "IGNORE_QUALITY",
        ]
        .contains(&k.as_str())
            && v.eq_ignore_ascii_case("NO")
        {
            continue;
        }
        // The runoff model reads these (spec 8, hydrology).
        if has_subcatchments
            && [
                "INFILTRATION",
                "WET_STEP",
                "DRY_STEP",
                "DRY_DAYS",
                "IGNORE_GROUNDWATER",
                "IGNORE_SNOWMELT",
                "IGNORE_RDII",
            ]
            .contains(&k.as_str())
        {
            continue;
        }
        if k == "MIN_SLOPE" {
            notes.push(format!(
                "option {k} {v}: used only for the conduit slopes, full flows and normal \
depths that control rules read"
            ));
        } else if SOLVER_OPTIONS.contains(&k.as_str()) {
            notes.push(format!(
                "option {k} {v}: SWMM solver or hydrology control, not used"
            ));
        } else {
            return Err(bad(format!("option {k} {v} is not supported")));
        }
    }
    // Evaporation also draws water from open channels and storage units in EPA SWMM's routing
    // (link.c, conduit_getLossRate; node.c, storage_getLosses), which Inundate's routing does
    // not model yet: such networks are refused when evaporation can be non-zero.
    let evaporating =
        crate::hydrology::evaporation_possible(&rows("EVAPORATION", 1)?, &rows("ADJUSTMENTS", 1)?);

    let num = |row: &[String], i: usize, what: &str| -> Result<f64, ModelError> {
        row.get(i)
            .ok_or_else(|| parse(format!("{what}: missing field {i} in {}", row.join(" "))))?
            .parse::<f64>()
            .map_err(|e| parse(format!("{what}: {e} in {}", row.join(" "))))
    };
    let opt_num = |row: &[String], i: usize| row.get(i).and_then(|v| v.parse::<f64>().ok());

    // Junctions: invert, max depth, initial depth, surcharge depth, ponded area.
    struct J {
        id: String,
        invert: f64,
        max_depth: f64,
        sur_depth: f64,
        /// Ponded area, m² (zero unless `ALLOW_PONDING YES`).
        ponded_area: f64,
    }
    let mut js = Vec::new();
    for r in rows("JUNCTIONS", 2)? {
        let init = opt_num(&r, 3).unwrap_or(0.0);
        if init != 0.0 {
            return Err(bad(format!(
                "junction {}: initial depth is not read yet",
                r[0]
            )));
        }
        js.push(J {
            id: r[0].clone(),
            invert: num(&r, 1, "junction")? * len,
            max_depth: opt_num(&r, 2).unwrap_or(0.0) * len,
            sur_depth: opt_num(&r, 4).unwrap_or(0.0) * len,
            ponded_area: if ponding {
                opt_num(&r, 5).unwrap_or(0.0).max(0.0) * len * len
            } else {
                0.0
            },
        });
    }
    let mut outfalls = Vec::new();
    for r in rows("OUTFALLS", 3)? {
        let kind = r.get(2).map(|k| k.to_ascii_uppercase()).unwrap_or_default();
        let (stage, gated_at) = match kind.as_str() {
            "FREE" | "NORMAL" => (None, 3),
            "FIXED" => (Some(num(&r, 3, "outfall stage")? * len), 4),
            k => {
                return Err(bad(format!(
                    "outfall {}: type {k} is not supported yet",
                    r[0]
                )));
            }
        };
        let gated = r
            .get(gated_at)
            .is_some_and(|g| g.eq_ignore_ascii_case("YES"));
        if r.len() > gated_at + 1 {
            return Err(bad(format!("outfall {}: Route To is not supported", r[0])));
        }
        outfalls.push(RawOutfall {
            id: r[0].clone(),
            invert: num(&r, 1, "outfall")? * len,
            kind,
            stage,
            gated,
        });
    }
    let curves = read_curves(&rows("CURVES", 2)?).map_err(parse)?;
    let transects = read_transects(&rows("TRANSECTS", 1)?, len).map_err(parse)?;
    let mut storages = Vec::new();
    for r in rows("STORAGE", 6)? {
        storages.push(read_storage(&r, &curves, len, evaporating, &mut notes)?);
    }
    let invert_of: HashMap<String, f64> = js
        .iter()
        .map(|j| (j.id.clone(), j.invert))
        .chain(outfalls.iter().map(|o| (o.id.clone(), o.invert)))
        .chain(storages.iter().map(|st| (st.id.clone(), st.invert)))
        .collect();

    // Cross-sections.
    let mut xsec: HashMap<String, Section> = HashMap::new();
    // The shape keyword of each link's section, for the weirs' shape checks.
    let mut xsec_shape: HashMap<String, String> = HashMap::new();
    // Each conduit's number of barrels, where more than one.
    let mut barrels: HashMap<String, u32> = HashMap::new();
    // Each conduit's culvert code, where it has one.
    let mut culverts: HashMap<String, u32> = HashMap::new();
    // Each force main's roughness field: Hazen–Williams C, or the Darcy–Weisbach roughness
    // height in inches or millimetres (link.c, conduit_validate).
    let mut force_mains: HashMap<String, f64> = HashMap::new();
    let darcy = match opt("FORCE_MAIN_EQUATION")
        .map(str::to_ascii_uppercase)
        .as_deref()
    {
        None | Some("H-W") => false,
        Some("D-W") => true,
        Some(v) => return Err(bad(format!("FORCE_MAIN_EQUATION {v}: not H-W or D-W"))),
    };
    for r in rows("XSECTIONS", 6)? {
        let shape = r[1].to_ascii_uppercase();
        if shape == "IRREGULAR" {
            // EPA SWMM (link.c, link_readXsectParams): the transect's name in the first field.
            let t = transects
                .get(&r[2])
                .ok_or_else(|| bad(format!("link {}: unknown transect {}", r[0], r[2])))?;
            xsec.insert(r[0].clone(), Section::Shaped(t.clone()));
            xsec_shape.insert(r[0].clone(), shape);
            continue;
        }
        // A DUMMY conduit (EPA SWMM 5.2.4 dynwave.c, `findNonConduitFlow`) passes on all the
        // water reaching its first node; it becomes a pass-through link below (spec 8).
        if shape == "DUMMY" {
            xsec_shape.insert(r[0].clone(), shape);
            continue;
        }
        if shape == "STREET" {
            return Err(bad(format!(
                "link {}: shape {shape} is not supported yet",
                r[0]
            )));
        }
        // EPA SWMM (link.c, link_readXsectParams): four numeric geometry fields, then barrels
        // and a culvert code. A CUSTOM section has its height and its SHAPE curve's name in
        // the first two, and the other two are not read.
        let custom = shape == "CUSTOM";
        let g = if custom {
            [num(&r, 2, "geometry")?, 0.0, 0.0, 0.0]
        } else {
            [
                num(&r, 2, "geometry")?,
                num(&r, 3, "geometry")?,
                num(&r, 4, "geometry")?,
                num(&r, 5, "geometry")?,
            ]
        };
        // Barrels (EPA SWMM reads them with `atoi` and refuses fewer than one; they count for
        // conduits only, so they are applied when the conduit is read).
        if let Some(b) = r.get(6) {
            let count = b
                .parse::<f64>()
                .ok()
                .filter(|c| c.is_finite() && *c >= 1.0 && *c < 256.0)
                .ok_or_else(|| bad(format!("link {}: invalid number of barrels {b}", r[0])))?;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            if count.trunc() > 1.0 {
                barrels.insert(r[0].clone(), count.trunc() as u32);
            }
        }
        // Culvert code (EPA SWMM reads it with `atoi`, refuses a negative one, and ignores
        // codes above 57 in `culvert_getInflow`); conduits only, applied when read.
        if let Some(code) = r.get(7) {
            let v = code
                .parse::<f64>()
                .ok()
                .filter(|c| c.is_finite() && *c >= 0.0)
                .ok_or_else(|| bad(format!("link {}: invalid culvert code {code}", r[0])))?;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let v = v.trunc().min(f64::from(u32::MAX)) as u32;
            if v > 0 {
                culverts.insert(r[0].clone(), v);
            }
        }
        let shaped = |s: Result<Shape, String>| {
            s.map(Section::Shaped)
                .map_err(|e| bad(format!("link {}: {e}", r[0])))
        };
        // HORIZ_ELLIPSE, VERT_ELLIPSE, ARCH (xsect.c, xsect_setParams): a zero width makes the
        // first field the standard size code; otherwise a positive third field is one.
        let sized = |kind: ShapeKind| -> Result<Section, ModelError> {
            let code = if g[1] == 0.0 { g[0] } else { g[2] };
            if code > 0.0 {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                shaped(Shape::standard_size(kind, code.floor() as usize))
            } else {
                shaped(Shape::ellipse_or_arch(kind, g[0] * len, g[1] * len))
            }
        };
        let sec = match shape.as_str() {
            "CUSTOM" => {
                let (kind, pts) = curves
                    .get(&r[3])
                    .ok_or_else(|| bad(format!("link {}: unknown shape curve {}", r[0], r[3])))?;
                if kind != "SHAPE" {
                    return Err(bad(format!(
                        "link {}: curve {} is a {kind} curve, not a SHAPE curve",
                        r[0], r[3]
                    )));
                }
                shaped(Shape::custom(g[0] * len, pts))?
            }
            "CIRCULAR" => Section::circular(g[0] * len),
            // A force main (spec 3.3): a circle, with its Hazen–Williams C or Darcy–Weisbach
            // roughness height in the second field (xsect.c, xsect_setParams).
            "FORCE_MAIN" => {
                if g[1] <= 0.0 {
                    return Err(bad(format!("link {}: invalid FORCE_MAIN roughness", r[0])));
                }
                force_mains.insert(r[0].clone(), g[1]);
                Section::circular(g[0] * len)
            }
            "TRAPEZOIDAL" => Section::Trapezoid {
                bottom: g[1] * len,
                left: g[2],
                right: g[3],
                depth: g[0] * len,
                closed: false,
            },
            "RECT_OPEN" | "RECT_CLOSED" => {
                if shape == "RECT_OPEN" && g[2] != 0.0 {
                    return Err(bad(format!(
                        "link {}: RECT_OPEN with sides left out of the perimeter is not supported yet",
                        r[0]
                    )));
                }
                Section::Trapezoid {
                    bottom: g[1] * len,
                    left: 0.0,
                    right: 0.0,
                    depth: g[0] * len,
                    closed: shape == "RECT_CLOSED",
                }
            }
            // A triangle is a trapezoid with no bottom: full height, top width.
            "TRIANGULAR" => Section::Trapezoid {
                bottom: 0.0,
                left: 0.5 * g[1] / g[0],
                right: 0.5 * g[1] / g[0],
                depth: g[0] * len,
                closed: false,
            },
            "RECT_TRIANGULAR" => {
                shaped(Shape::rect_triangular(g[0] * len, g[1] * len, g[2] * len))?
            }
            "RECT_ROUND" => shaped(Shape::rect_round(g[0] * len, g[1] * len, g[2] * len))?,
            "MODBASKETHANDLE" => shaped(Shape::mod_basket(g[0] * len, g[1] * len, g[2] * len))?,
            "FILLED_CIRCULAR" => shaped(Shape::filled_circular(g[0] * len, g[1] * len))?,
            "PARABOLIC" => shaped(Shape::parabolic(g[0] * len, g[1] * len))?,
            "POWER" => shaped(Shape::power(g[0] * len, g[1] * len, g[2]))?,
            "EGG" => shaped(Shape::tabulated(ShapeKind::Egg, g[0] * len))?,
            "HORSESHOE" => shaped(Shape::tabulated(ShapeKind::Horseshoe, g[0] * len))?,
            "GOTHIC" => shaped(Shape::tabulated(ShapeKind::Gothic, g[0] * len))?,
            "CATENARY" => shaped(Shape::tabulated(ShapeKind::Catenary, g[0] * len))?,
            "SEMIELLIPTICAL" => shaped(Shape::tabulated(ShapeKind::SemiElliptical, g[0] * len))?,
            "BASKETHANDLE" => shaped(Shape::tabulated(ShapeKind::BasketHandle, g[0] * len))?,
            "SEMICIRCULAR" => shaped(Shape::tabulated(ShapeKind::SemiCircular, g[0] * len))?,
            "HORIZ_ELLIPSE" => sized(ShapeKind::HorizEllipse)?,
            "VERT_ELLIPSE" => sized(ShapeKind::VertEllipse)?,
            "ARCH" => sized(ShapeKind::Arch)?,
            s => {
                return Err(bad(format!(
                    "link {}: shape {s} is not an EPA SWMM shape",
                    r[0]
                )));
            }
        };
        if !sec.is_valid() {
            return Err(bad(format!("link {}: invalid {shape} section", r[0])));
        }
        xsec.insert(r[0].clone(), sec);
        xsec_shape.insert(r[0].clone(), shape);
    }
    // Local losses (EPA SWMM 5.2.4 `link.c`, `link_readLossParams`; public domain; spec 3.1):
    // `Link Kentry Kexit Kavg [FlapGate] [SeepRate]`, the coefficients non-negative. A later
    // line for the same link replaces the earlier one.
    let mut losses: HashMap<String, (Losses, bool)> = HashMap::new();
    for r in rows("LOSSES", 4)? {
        let id = r[0].clone();
        let mut k = [0.0; 3];
        for (i, v) in k.iter_mut().enumerate() {
            *v = r[i + 1]
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| bad(format!("[LOSSES] {id}: invalid coefficient {}", r[i + 1])))?;
        }
        let flap = match r.get(4).map(|s| s.to_ascii_uppercase()) {
            None => false,
            Some(s) if s == "NO" => false,
            Some(s) if s == "YES" => true,
            Some(s) => {
                return Err(bad(format!(
                    "[LOSSES] {id}: flap gate {s} is not YES or NO"
                )));
            }
        };
        if let Some(s) = r.get(5) {
            let seep = s
                .parse::<f64>()
                .map_err(|_| bad(format!("[LOSSES] {id}: invalid seepage rate {s}")))?;
            if seep != 0.0 {
                return Err(bad(format!(
                    "[LOSSES] {id}: seepage from conduits is not routed yet"
                )));
            }
        }
        let l = Losses {
            entry: k[0],
            exit: k[1],
            avg: k[2],
        };
        losses.insert(id, (l, flap));
    }
    let conduit_ids: Vec<String> = get("CONDUITS").into_iter().map(|r| r[0].clone()).collect();
    if let Some((id, _)) = losses
        .iter()
        .find(|(id, (l, flap))| (!l.is_none() || *flap) && !conduit_ids.contains(id))
    {
        return Err(bad(format!(
            "[LOSSES] {id}: local losses and flap gates are read for conduits only"
        )));
    }
    let mut conduits = Vec::new();
    if evaporating {
        // xsect_isOpen: the shapes whose Amax is 1 lose water to evaporation in EPA SWMM.
        for r in rows("CONDUITS", 7)? {
            if let Some(shape) = xsec_shape.get(&r[0])
                && matches!(
                    shape.as_str(),
                    "RECT_OPEN"
                        | "TRAPEZOIDAL"
                        | "TRIANGULAR"
                        | "PARABOLIC"
                        | "POWER"
                        | "IRREGULAR"
                        | "STREET"
                )
            {
                return Err(bad(format!(
                    "conduit {}: evaporation from open channels is not routed yet",
                    r[0]
                )));
            }
        }
    }
    let mut dummies = Vec::new();
    // EPA SWMM raises both end nodes' full depths to a DUMMY link's offsets (its crown, with
    // no height; link.c, link_validate).
    let mut dummy_crowns: Vec<(String, f64)> = Vec::new();
    for r in rows("CONDUITS", 7)? {
        let id = r[0].clone();
        let offset = |i: usize, node: &str| -> Result<f64, ModelError> {
            let v = r.get(i).map_or("0", String::as_str);
            if v == "*" {
                return Ok(0.0);
            }
            let v = v
                .parse::<f64>()
                .map_err(|e| parse(format!("conduit {id}: {e}")))?
                * len;
            if offsets_are_depths {
                Ok(v)
            } else {
                let inv = invert_of
                    .get(node)
                    .ok_or_else(|| bad(format!("conduit {id} names unknown node {node}")))?;
                Ok(v - inv)
            }
        };
        if xsec_shape.get(&id).is_some_and(|s| s == "DUMMY") {
            // EPA SWMM refuses a dummy link out of a storage unit (link.c, conduit_validate).
            if get("STORAGE").iter().any(|st| st[0] == r[1]) {
                return Err(bad(format!(
                    "conduit {id}: a DUMMY link cannot leave storage unit {}",
                    r[1]
                )));
            }
            dummy_crowns.push((r[1].clone(), offset(5, &r[1])?));
            dummy_crowns.push((r[2].clone(), offset(6, &r[2])?));
            dummies.push(RawSwmmPump {
                id,
                from: r[1].clone(),
                to: r[2].clone(),
                curve: SwmmPumpCurve::Depth(DUMMY_RATING.to_vec()),
                on: true,
                on_depth: 0.0,
                off_depth: 0.0,
            });
            continue;
        }
        let section = xsec
            .get(&id)
            .cloned()
            .ok_or_else(|| bad(format!("conduit {id} has no cross-section")))?;
        if opt_num(&r, 7).is_some_and(|q| q != 0.0) {
            return Err(bad(format!(
                "conduit {id}: an initial flow is not read yet"
            )));
        }
        if opt_num(&r, 8).is_some_and(|q| q > 0.0) {
            return Err(bad(format!(
                "conduit {id}: a flow limit is not supported yet"
            )));
        }
        // A force main's law when full, and EPA SWMM's equivalent Manning's n for it when not
        // (forcmain.c, forcemain_getEquivN; spec 3.3). EPA SWMM's formulas are in feet.
        let (friction, equiv_n) = match force_mains.get(&id) {
            None => (super::RawFriction::Manning, None),
            Some(&rough) => {
                let d_ft = section.depth() / FT;
                if darcy {
                    let eps = rough * if us_units { 0.0254 } else { 0.001 };
                    let f = darcy_friction_factor(1e12, eps / section.depth());
                    (
                        super::RawFriction::DarcyWeisbach {
                            roughness: eps,
                            viscosity: super::water_viscosity(),
                        },
                        Some((f / 185.0).sqrt() * d_ft.powf(1.0 / 6.0)),
                    )
                } else {
                    let length_ft = num(&r, 3, "conduit length")? * len / FT;
                    let z = |i: usize, node: &str| -> Result<f64, ModelError> {
                        Ok(invert_of.get(node).copied().unwrap_or(0.0) + offset(i, node)?)
                    };
                    let delta = ((z(5, &r[1])? - z(6, &r[2])?).abs() / FT).max(0.001);
                    let mut slope = if delta >= length_ft {
                        delta / length_ft
                    } else {
                        delta / (length_ft * length_ft - delta * delta).sqrt()
                    };
                    slope = slope.max(
                        opt("MIN_SLOPE")
                            .and_then(|v| v.parse::<f64>().ok())
                            .unwrap_or(0.0)
                            / 100.0,
                    );
                    (
                        super::RawFriction::HazenWilliams { c: rough },
                        Some(1.067 / rough * (d_ft / slope).powf(0.04)),
                    )
                }
            }
        };
        conduits.push(RawConduit {
            id: id.clone(),
            from: r[1].clone(),
            to: r[2].clone(),
            length: num(&r, 3, "conduit length")? * len,
            d: section.depth(),
            // An IRREGULAR conduit takes its transect's channel n, as in EPA SWMM (link.c,
            // conduit_validate), times the square root of the meander factor.
            n: match &section {
                Section::Shaped(sh) => sh.roughness(),
                _ => None,
            }
            .or(equiv_n)
            .map_or_else(|| num(&r, 4, "conduit roughness"), Ok)?,
            in_offset: offset(5, &r[1])?,
            out_offset: offset(6, &r[2])?,
            section: Some(match barrels.get(&id) {
                Some(&count) => Section::Barrels {
                    count,
                    one: Box::new(section),
                },
                None => section,
            }),
            culvert: culverts.get(&id).copied().unwrap_or(0),
            losses: losses.get(&id).map_or(Losses::NONE, |l| l.0),
            flap_gate: losses.get(&id).is_some_and(|l| l.1),
            friction,
        });
    }

    // Time series (relative or dated entries, spec 8) and external inflows.
    let mut series: HashMap<String, Vec<(f64, f64)>> = HashMap::new();
    let mut last_day: HashMap<String, Option<f64>> = HashMap::new();
    for r in rows("TIMESERIES", 3)? {
        if r[1].eq_ignore_ascii_case("FILE") {
            // EPA SWMM reads the file's entries in place of the series' lines (table.c).
            let text = read_file(&r[2]).map_err(|e| bad(format!("time series {}: {e}", r[0])))?;
            let start_dt =
                when_days(&opts).ok_or_else(|| parse("START_DATE or START_TIME".into()))?;
            let ser = inundate_hydrology::table::series_from_file(&r[0], text, start_dt)
                .map_err(parse)?;
            let pts = series.entry(r[0].clone()).or_default();
            pts.clear();
            for (x, y) in ser.x.iter().zip(&ser.y) {
                pts.push(((x - start_dt) * 86_400.0, *y));
            }
            continue;
        }
        read_series_line(
            &r,
            start,
            last_day.entry(r[0].clone()).or_default(),
            series.entry(r[0].clone()).or_default(),
        )
        .map_err(parse)?;
    }
    // EPA SWMM (table.c, table_validate) requires strictly increasing times in every series.
    for (name, pts) in &series {
        if let Some(w) = pts.windows(2).find(|w| w[1].0 <= w[0].0) {
            return Err(parse(format!(
                "time series {name}: times must increase ({} s then {} s after the start)",
                w[0].0, w[1].0
            )));
        }
    }
    let mut inflows = Vec::new();
    for r in rows("INFLOWS", 3)? {
        if !r[1].eq_ignore_ascii_case("FLOW") {
            return Err(bad(format!(
                "inflow of {} is not supported (water quality)",
                r[1]
            )));
        }
        // No series: an empty token (`""` in the file, EPA SWMM's getTokens drops the quotes).
        let ts = r.get(2).map_or("", String::as_str);
        let sfactor = opt_num(&r, 5).unwrap_or(1.0);
        let baseline = opt_num(&r, 6).unwrap_or(0.0);
        if r.len() > 7 {
            return Err(bad(format!(
                "inflow at {}: patterns are not supported yet",
                r[0]
            )));
        }
        // EPA SWMM (inflow.c, inflow_getExtInflow): Q = cf · (sfactor · ts(t) + baseline),
        // with the series zero outside its time range (table_tseriesLookup, extend FALSE)
        // and the baseline a constant of its own.
        if !ts.is_empty() {
            let pts = series
                .get(ts)
                .ok_or_else(|| bad(format!("inflow at {} names unknown time series {ts}", r[0])))?;
            inflows.push(RawInflow {
                node: r[0].clone(),
                q: None,
                series: Some(pts.iter().map(|&(t, v)| [t, sfactor * v * flow]).collect()),
                outside: Outside::Zero,
            });
        }
        if baseline != 0.0 {
            inflows.push(RawInflow {
                node: r[0].clone(),
                q: Some(baseline * flow),
                series: None,
                outside: Outside::Hold,
            });
        }
    }

    // Dry-weather inflows (EPA SWMM 5.2.4 inflow.c, inflow_readDwfInflow and
    // inflow_getDwfInflow; routing.c, addDryWeatherInflows): each node's average flow times
    // its patterns' factors for the month, the day of the week and the hour. EPA SWMM looks
    // them up at the start of each routing step, so the flow is a step function of the clock
    // hour, held over each hour.
    let dwf_rows = rows("DWF", 3)?;
    if !dwf_rows.is_empty() {
        let pats = read_dwf_patterns(&rows("PATTERNS", 2)?).map_err(parse)?;
        let start_days = when_days(&opts).ok_or_else(|| parse("START_DATE".into()))?;
        let mut seen = std::collections::HashSet::new();
        for r in &dwf_rows {
            if !r[1].eq_ignore_ascii_case("FLOW") {
                return Err(bad(format!(
                    "dry-weather inflow of {} at {} is not supported (water quality)",
                    r[1], r[0]
                )));
            }
            // A later line for the same node replaces the earlier one, as in EPA SWMM.
            if !seen.insert(r[0].clone()) {
                inflows.retain(|i: &RawInflow| !(i.node == r[0] && i.outside == Outside::Steps));
            }
            let avg = num(r, 2, "dry-weather inflow")?;
            // The patterns, by type: monthly, daily, hourly, weekend (inflow_initDwfInflow).
            let mut by_type: [Option<&[f64; 24]>; 4] = [None; 4];
            for name in r.iter().skip(3).take(4) {
                if name.is_empty() {
                    continue;
                }
                let (kind, f) = pats.get(&name.to_ascii_uppercase()).ok_or_else(|| {
                    bad(format!(
                        "dry-weather inflow at {} names unknown pattern {name}",
                        r[0]
                    ))
                })?;
                by_type[*kind] = Some(f);
            }
            let factor = |date: f64| -> f64 {
                use inundate_hydrology::datetime::{decode_time, month_of_year};
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let month = (month_of_year(date) - 1) as usize;
                // datetime_dayOfWeek − 1: 0 for Sunday (693594 days from 1 January of year 0).
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let day = ((date.floor() as i64 + 693_594) % 7) as usize;
                #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
                let hour = decode_time(date).0 as usize;
                let mut f = 1.0;
                if let Some(p) = by_type[0] {
                    f *= p[month];
                }
                if let Some(p) = by_type[1] {
                    f *= p[day];
                }
                let weekend = day == 0 || day == 6;
                match (by_type[2], by_type[3]) {
                    (_, Some(p)) if weekend => f *= p[hour],
                    (Some(p), _) => f *= p[hour],
                    _ => {}
                }
                f
            };
            // One value per clock hour the run touches, then zero at the end.
            let mut pts: Vec<[f64; 2]> = Vec::new();
            let mut h = (start_days * 24.0).floor();
            loop {
                let t = (h * 3600.0 - start_days * 86_400.0).max(0.0);
                if t >= duration_s {
                    break;
                }
                // The middle of the hour: clear of decode_time's rounding at its ends.
                let q = avg * factor((h + 0.5) / 24.0);
                // EPA SWMM's FLOW_TOL, 1e-5 ft³/s.
                let q = if (q * flow / CFS).abs() < 1e-5 {
                    0.0
                } else {
                    q
                };
                pts.push([t, q * flow]);
                h += 1.0;
            }
            pts.push([duration_s, 0.0]);
            if pts.iter().any(|p| p[1] != 0.0) {
                inflows.push(RawInflow {
                    node: r[0].clone(),
                    q: None,
                    series: Some(pts),
                    outside: Outside::Steps,
                });
            }
        }
    }

    // Orifices (spec 6.1; EPA SWMM 5.2.4 link.c, orifice_readParams and orifice_validate):
    // Name From To SIDE|BOTTOM Offset Cd [Gated [CloseTime]], with a CIRCULAR or RECT_CLOSED
    // cross-section.
    let mut orifices = Vec::new();
    for r in rows("ORIFICES", 6)? {
        let id = r[0].clone();
        let bottom = match r[3].to_ascii_uppercase().as_str() {
            "SIDE" => false,
            "BOTTOM" => true,
            t => {
                return Err(parse(format!(
                    "orifice {id}: type {t} is not SIDE or BOTTOM"
                )));
            }
        };
        let offset = if r[4] == "*" && !offsets_are_depths {
            0.0
        } else {
            let v = num(&r, 4, "orifice offset")? * len;
            if offsets_are_depths {
                v
            } else {
                v - invert_of
                    .get(&r[1])
                    .ok_or_else(|| bad(format!("orifice {id} names unknown node {}", r[1])))?
            }
        };
        let cd = num(&r, 5, "orifice discharge coefficient")?;
        if cd < 0.0 {
            return Err(parse(format!(
                "orifice {id}: negative discharge coefficient"
            )));
        }
        if r.get(6).is_some_and(|g| g.eq_ignore_ascii_case("YES")) {
            return Err(bad(format!(
                "orifice {id}: a flap gate is not supported yet"
            )));
        }
        if let Some(g) = r.get(6)
            && !g.eq_ignore_ascii_case("NO")
        {
            return Err(parse(format!(
                "orifice {id}: flap gate {g} is not YES or NO"
            )));
        }
        // The time to open or close fully under a control rule, hours (EPA SWMM's orate).
        let rate = match r.get(7) {
            None => 0.0,
            Some(t) => {
                t.parse::<f64>()
                    .ok()
                    .filter(|t| *t >= 0.0)
                    .ok_or_else(|| parse(format!("orifice {id}: bad open/close time {t}")))?
                    * 3600.0
            }
        };
        if r.len() > 8 {
            return Err(parse(format!(
                "orifice {id}: too many fields: {}",
                r.join(" ")
            )));
        }
        let section = xsec
            .get(&id)
            .cloned()
            .ok_or_else(|| bad(format!("orifice {id} has no cross-section")))?;
        if !matches!(
            section,
            Section::Circular { .. }
                | Section::Trapezoid {
                    left: 0.0,
                    right: 0.0,
                    closed: true,
                    ..
                }
        ) {
            return Err(bad(format!(
                "orifice {id}: only CIRCULAR and RECT_CLOSED openings are read (EPA SWMM's own \
limit)"
            )));
        }
        if cd == 0.0 {
            return Err(bad(format!(
                "orifice {id}: a zero discharge coefficient is not supported"
            )));
        }
        orifices.push(RawOrifice {
            id,
            from: r[1].clone(),
            to: r[2].clone(),
            // EPA SWMM (orifice_validate) sets a negative offset to zero.
            offset: offset.max(0.0),
            section,
            cd_root_2g: cd * (2.0 * options.g).sqrt(),
            cd,
            bottom,
            rate,
        });
    }

    // Weirs (spec 6.1; EPA SWMM 5.2.4 link.c, weir_readParams, weir_validate and
    // weir_getFlow): Name From To Type CrestHt Cd [Gated] [EndCon] [Cd2] [Surcharge]
    // [RoadWidth RoadSurf] [CdCurve]. EPA SWMM evaluates the weir formulas in the file's
    // units, so a coefficient converts to SI as Cd · (flow unit) / (length unit)^(5/2).
    let mut weirs = Vec::new();
    let c_si = flow / len.powf(2.5);
    for r in rows("WEIRS", 6)? {
        let id = r[0].clone();
        let kind = r[3].to_ascii_uppercase();
        let shape_needed = match kind.as_str() {
            "TRANSVERSE" | "SIDEFLOW" => "RECT_OPEN",
            "V-NOTCH" => "TRIANGULAR",
            "TRAPEZOIDAL" => "TRAPEZOIDAL",
            "ROADWAY" => "RECT_OPEN",
            t => {
                return Err(parse(format!(
                    "weir {id}: type {t} is not TRANSVERSE, SIDEFLOW, V-NOTCH, TRAPEZOIDAL or \
ROADWAY"
                )));
            }
        };
        let offset = if r[4] == "*" && !offsets_are_depths {
            0.0
        } else {
            let v = num(&r, 4, "weir crest height")? * len;
            if offsets_are_depths {
                v
            } else {
                v - invert_of
                    .get(&r[1])
                    .ok_or_else(|| bad(format!("weir {id} names unknown node {}", r[1])))?
            }
        };
        let field = |i: usize| r.get(i).filter(|t| t.as_str() != "*");
        let non_neg = |i: usize, what: &str| -> Result<f64, ModelError> {
            match field(i) {
                None => Ok(0.0),
                Some(t) => t
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| parse(format!("weir {id}: bad {what} {t}"))),
            }
        };
        let yes_no = |i: usize, what: &str| -> Result<Option<bool>, ModelError> {
            match field(i) {
                None => Ok(None),
                Some(t) if t.eq_ignore_ascii_case("YES") => Ok(Some(true)),
                Some(t) if t.eq_ignore_ascii_case("NO") => Ok(Some(false)),
                Some(t) => Err(parse(format!("weir {id}: {what} {t} is not YES or NO"))),
            }
        };
        let cd = num(&r, 5, "weir discharge coefficient")?;
        if cd < 0.0 {
            return Err(parse(format!("weir {id}: negative discharge coefficient")));
        }
        if yes_no(6, "flap gate")? == Some(true) {
            return Err(bad(format!("weir {id}: a flap gate is not supported yet")));
        }
        let end_con = non_neg(7, "number of end contractions")?;
        let cd2 = non_neg(8, "end discharge coefficient")?;
        let surcharge = yes_no(9, "surcharge")?.unwrap_or(true);
        // Fields 10 and 11 (road width and surface) apply to roadway weirs only, which EPA
        // SWMM alone reads (weir_readParams): a surface other than PAVED or GRAVEL is none.
        // With both a width and a surface, HDS-5's coefficients replace the file's.
        let road = if kind == "ROADWAY" {
            let width = non_neg(10, "road width")? * len;
            let surface = field(11).map(|t| t.to_ascii_uppercase());
            Some(match surface.as_deref() {
                Some(sf @ ("PAVED" | "GRAVEL")) if width > 0.0 => Roadway::Hds5 {
                    width,
                    gravel: sf == "GRAVEL",
                },
                _ => Roadway::Fixed,
            })
        } else {
            None
        };
        if field(12).is_some() {
            return Err(bad(format!(
                "weir {id}: a discharge coefficient curve is not supported yet"
            )));
        }
        if r.len() > 13 {
            return Err(parse(format!(
                "weir {id}: too many fields: {}",
                r.join(" ")
            )));
        }
        let section = xsec
            .get(&id)
            .cloned()
            .ok_or_else(|| bad(format!("weir {id} has no cross-section")))?;
        if xsec_shape.get(&id).map(String::as_str) != Some(shape_needed) {
            return Err(parse(format!(
                "weir {id}: a {kind} weir needs a {shape_needed} cross-section (EPA SWMM's \
rule)"
            )));
        }
        let Section::Trapezoid {
            bottom,
            left,
            right,
            depth,
            ..
        } = section
        else {
            unreachable!("RECT_OPEN, TRIANGULAR and TRAPEZOIDAL read as trapezoids");
        };
        if cd == 0.0 {
            return Err(bad(format!(
                "weir {id}: a zero discharge coefficient is not supported"
            )));
        }
        // Mean side slope, EPA SWMM's sBot (xsect.c, xsect_setParams).
        let slope = 0.5 * (left + right);
        let weir = match kind.as_str() {
            // Q = C L h^(3/2) over the road: no crown, end sections or Villemonte factor
            // (roadway.c); its section gives only the length.
            "ROADWAY" => Weir {
                crest: 0.0,
                height: depth,
                c1: cd * c_si,
                length: bottom,
                end_con: 0.0,
                side_flow: false,
                villemonte: 1.5,
                c2: 0.0,
                surcharge,
                roadway: road,
            },
            "TRANSVERSE" | "SIDEFLOW" => Weir {
                crest: 0.0,
                height: depth,
                c1: cd * c_si,
                length: bottom,
                end_con,
                side_flow: kind == "SIDEFLOW",
                villemonte: if kind == "SIDEFLOW" { 5.0 / 3.0 } else { 1.5 },
                c2: 0.0,
                surcharge,
                roadway: None,
            },
            // Q = Cd · sBot · h^(5/2), with Villemonte's exponent 5/2.
            "V-NOTCH" => Weir {
                crest: 0.0,
                height: depth,
                c1: 0.0,
                length: 0.0,
                end_con: 0.0,
                side_flow: false,
                villemonte: 2.5,
                c2: cd * slope * c_si,
                surcharge,
                roadway: None,
            },
            // Q = Cd · b · h^(3/2) + Cd2 · sBot · h^(5/2); EPA SWMM ignores end contractions.
            _ => Weir {
                crest: 0.0,
                height: depth,
                c1: cd * c_si,
                length: bottom,
                end_con: 0.0,
                side_flow: false,
                villemonte: 1.5,
                c2: cd2 * slope * c_si,
                surcharge,
                roadway: None,
            },
        };
        // Partly open (spec 6.2; weir_getFlow): a V-notch weir becomes a trapezoidal one,
        // with its own coefficient on the central section and the end coefficient on the ends.
        let opening = match kind.as_str() {
            "ROADWAY" => WeirOpening::Road,
            "TRANSVERSE" | "SIDEFLOW" => WeirOpening::Rectangle,
            "V-NOTCH" => WeirOpening::VNotch {
                slope,
                c1: cd * c_si,
                c2: cd2 * slope * c_si,
            },
            _ => WeirOpening::Trapezoid { bottom, slope },
        };
        weirs.push(RawWeir {
            id,
            from: r[1].clone(),
            to: r[2].clone(),
            // EPA SWMM (weir_validate) sets a negative offset to zero.
            offset: offset.max(0.0),
            weir,
            opening,
        });
    }

    // Outlets (spec 6.1; EPA SWMM 5.2.4 link.c, outlet_readParams, outlet_getInflow and
    // outlet_getFlow): Name From To Offset FUNCTIONAL[/DEPTH|/HEAD] C b [Gated], or
    // Name From To Offset TABULAR[/DEPTH|/HEAD] Curve [Gated]. EPA SWMM evaluates the rating
    // in the file's units: a power law's coefficient converts as C · (flow unit) /
    // (length unit)^b, and a table's points as (h · length unit, Q · flow unit).
    let mut ratings = Vec::new();
    for r in rows("OUTLETS", 6)? {
        let id = r[0].clone();
        let offset = if r[3] == "*" && !offsets_are_depths {
            0.0
        } else {
            let v = num(&r, 3, "outlet offset")? * len;
            if offsets_are_depths {
                v
            } else {
                v - invert_of
                    .get(&r[1])
                    .ok_or_else(|| bad(format!("outlet {id} names unknown node {}", r[1])))?
            }
        };
        let kind = r[4].to_ascii_uppercase();
        let (relation, qualifier) = kind.split_once('/').unwrap_or((kind.as_str(), "DEPTH"));
        let head = match qualifier {
            "DEPTH" => false,
            "HEAD" => true,
            q => {
                return Err(parse(format!(
                    "outlet {id}: rating {q} is not DEPTH or HEAD"
                )));
            }
        };
        let (curve, next) = match relation {
            "FUNCTIONAL" => {
                if r.len() < 7 {
                    return Err(parse(format!(
                        "outlet {id}: a functional rating needs C and b"
                    )));
                }
                let c = num(&r, 5, "outlet coefficient")?;
                let b = num(&r, 6, "outlet exponent")?;
                if !(c > 0.0 && (0.0..=3.0).contains(&b)) {
                    return Err(bad(format!(
                        "outlet {id}: only C > 0 and 0 ≤ b ≤ 3 are supported (C {c}, b {b})"
                    )));
                }
                (
                    RatingCurve::Power {
                        c: c * flow / len.powf(b),
                        b,
                    },
                    7,
                )
            }
            "TABULAR" => {
                let (_, pts) = curves
                    .get(&r[5])
                    .ok_or_else(|| parse(format!("outlet {id} names unknown curve {}", r[5])))?;
                if let Some(w) = pts.windows(2).find(|w| w[1].1 < w[0].1) {
                    return Err(bad(format!(
                        "outlet {id}: rating curve {} falls ({} then {}); only non-decreasing \
ratings are supported",
                        r[5], w[0].1, w[1].1
                    )));
                }
                if pts.iter().any(|p| p.1 < 0.0) || pts.last().is_none_or(|p| p.1 <= 0.0) {
                    return Err(bad(format!(
                        "outlet {id}: rating curve {} needs non-negative flows and some flow",
                        r[5]
                    )));
                }
                (
                    RatingCurve::Table(pts.iter().map(|&(h, q)| (h * len, q * flow)).collect()),
                    6,
                )
            }
            t => {
                return Err(parse(format!(
                    "outlet {id}: type {t} is not FUNCTIONAL or TABULAR"
                )));
            }
        };
        let gated = match r.get(next).map(|g| g.to_ascii_uppercase()) {
            None => false,
            Some(g) if g == "NO" => false,
            Some(g) if g == "YES" => true,
            Some(g) => {
                return Err(parse(format!(
                    "outlet {id}: flap gate {g} is not YES or NO"
                )));
            }
        };
        if r.len() > next + 1 {
            return Err(parse(format!(
                "outlet {id}: too many fields: {}",
                r.join(" ")
            )));
        }
        ratings.push(RawRating {
            id,
            from: r[1].clone(),
            to: r[2].clone(),
            // EPA SWMM (outlet_readParams, link_getOffsetHeight) sets a negative offset to
            // zero.
            offset: offset.max(0.0),
            rating: Rating {
                crest: 0.0,
                curve,
                head,
                gated,
                setting: 1.0,
            },
        });
    }

    // Pumps (spec 6.1; EPA SWMM 5.2.4 link.c, pump_readParams, pump_validate and
    // pump_getInflow): Name From To Curve [ON|OFF] [Startup] [Shutoff]. The curve's type names
    // what it is a function of: volume (PUMP1, in steps), depth (PUMP2 in steps, PUMP4
    // linear), or head rise (PUMP3, and PUMP5 at the speed its setting gives).
    let mut swmm_pumps = dummies;
    for r in rows("PUMPS", 4)? {
        let id = r[0].clone();
        if r[3] == "*" {
            return Err(bad(format!(
                "pump {id}: an ideal pump (no curve) is not supported yet"
            )));
        }
        let (kind, pts) = curves
            .get(&r[3])
            .ok_or_else(|| parse(format!("pump {id} names unknown curve {}", r[3])))?;
        let x_unit = match kind.as_str() {
            "PUMP1" => len * len * len,
            "PUMP2" | "PUMP3" | "PUMP4" | "PUMP5" => len,
            k => {
                return Err(parse(format!(
                    "pump {id}: curve {} is of type {k}, not PUMP1 to PUMP5",
                    r[3]
                )));
            }
        };
        let pts: Vec<(f64, f64)> = pts.iter().map(|&(x, q)| (x * x_unit, q * flow)).collect();
        let curve = match kind.as_str() {
            "PUMP1" => SwmmPumpCurve::VolumeSteps(pts),
            "PUMP2" => SwmmPumpCurve::DepthSteps(pts),
            "PUMP4" => SwmmPumpCurve::Depth(pts),
            _ => SwmmPumpCurve::Head(pts, kind == "PUMP5"),
        };
        let on = match r.get(4).map(|t| t.to_ascii_uppercase()) {
            None => true,
            Some(t) if t == "ON" => true,
            Some(t) if t == "OFF" => false,
            Some(t) => {
                return Err(parse(format!("pump {id}: status {t} is not ON or OFF")));
            }
        };
        let depth = |i: usize, what: &str| -> Result<f64, ModelError> {
            match r.get(i) {
                None => Ok(0.0),
                Some(t) => t
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .map(|x| x * len)
                    .ok_or_else(|| parse(format!("pump {id}: bad {what} {t}"))),
            }
        };
        let on_depth = depth(5, "startup depth")?;
        let off_depth = depth(6, "shutoff depth")?;
        // EPA SWMM (pump_validate, ERR_PUMP_LIMITS).
        if on_depth > 0.0 && on_depth <= off_depth {
            return Err(parse(format!(
                "pump {id}: startup depth must exceed shutoff depth"
            )));
        }
        if r.len() > 7 {
            return Err(parse(format!(
                "pump {id}: too many fields: {}",
                r.join(" ")
            )));
        }
        swmm_pumps.push(RawSwmmPump {
            id,
            from: r[1].clone(),
            to: r[2].clone(),
            curve,
            on,
            on_depth,
            off_depth,
        });
    }

    // A junction's full depth is at least the highest crown of its links (EPA SWMM 5.2.4,
    // link.c, link_validate): conduits at either end, side orifices and weirs at their
    // upstream end, at the crest EPA SWMM raises to the downstream invert, and outlets, whose
    // crown is their crest.
    let crown = |id: &str| -> f64 {
        let conduit_crowns = conduits.iter().filter_map(|c| {
            if c.from == id {
                Some(c.in_offset + c.section.as_ref().map_or(c.d, |s| s.depth()))
            } else if c.to == id {
                Some(c.out_offset + c.section.as_ref().map_or(c.d, |s| s.depth()))
            } else {
                None
            }
        });
        let orifice_crowns = orifices
            .iter()
            .filter(|o| o.from == id && !o.bottom)
            .map(|o| {
                let lift = match (invert_of.get(&o.from), invert_of.get(&o.to)) {
                    (Some(a), Some(b)) => b - a,
                    _ => 0.0,
                };
                o.offset.max(lift) + o.section.depth()
            });
        let weir_crowns = weirs.iter().filter(|w| w.from == id).map(|w| {
            let lift = match (invert_of.get(&w.from), invert_of.get(&w.to)) {
                (Some(a), Some(b)) => b - a,
                _ => 0.0,
            };
            w.offset.max(lift) + w.weir.height
        });
        let outlet_crowns = ratings.iter().filter(|o| o.from == id).map(|o| {
            let lift = match (invert_of.get(&o.from), invert_of.get(&o.to)) {
                (Some(a), Some(b)) => b - a,
                _ => 0.0,
            };
            o.offset.max(lift)
        });
        let dummy = dummy_crowns
            .iter()
            .filter(|(n, _)| n == id)
            .map(|(_, z)| *z);
        conduit_crowns
            .chain(dummy)
            .chain(orifice_crowns)
            .chain(weir_crowns)
            .chain(outlet_crowns)
            .fold(0.0, f64::max)
    };
    // A storage unit floods above its maximum depth: EPA SWMM (link.c, link_validate) does
    // not raise it to the link crowns unless the unit has a surcharge depth, which is not
    // read.
    // For control-rule premises (spec 6.2): EPA SWMM's full depth of each node (MAXDEPTH),
    // with a junction's and an outfall's raised to their links' crowns, and the conduits.
    let max_depths: HashMap<String, f64> = js
        .iter()
        .map(|j| (j.id.clone(), j.max_depth.max(crown(&j.id))))
        .chain(
            storages
                .iter()
                .map(|st| (st.id.clone(), st.max_depth.expect("set by read_storage"))),
        )
        .chain(outfalls.iter().map(|o| (o.id.clone(), crown(&o.id))))
        .collect();
    let conduit_facts: HashMap<String, ConduitFacts> = conduits
        .iter()
        .map(|c| {
            (
                c.id.clone(),
                ConduitFacts {
                    from: c.from.clone(),
                    to: c.to.clone(),
                    section: c.section.clone().unwrap_or(Section::Circular { d: c.d }),
                    length: c.length,
                    n: c.n,
                    in_offset: c.in_offset,
                    out_offset: c.out_offset,
                },
            )
        })
        .collect();
    // A ponded junction loses nothing to flooding (EPA SWMM's ponded water stays at the node).
    let rims: Vec<(String, f64)> = js
        .iter()
        .filter(|j| j.ponded_area <= 0.0)
        .map(|j| {
            let full = j.max_depth.max(crown(&j.id));
            (j.id.clone(), j.invert + full + j.sur_depth)
        })
        .chain(storages.iter().map(|st| {
            (
                st.id.clone(),
                st.invert + st.max_depth.expect("set by read_storage"),
            )
        }))
        .collect();
    // Hydrology (spec 8): EPA SWMM 5.2.4's runoff, computed over the whole period first, then
    // each receiving node's inflow, linear between runoff times as EPA SWMM interpolates it.
    let runoff = if has_subcatchments {
        let mut nodes: Vec<String> = js.iter().map(|j| j.id.clone()).collect();
        nodes.extend(storages.iter().map(|st| st.id.clone()));
        let n_volumes = nodes.len();
        nodes.extend(outfalls.iter().map(|o| o.id.clone()));
        // Invert elevations in the file's units, as EPA SWMM reads them, for groundwater.
        let mut user_invert: HashMap<String, f64> = HashMap::new();
        for sec in ["JUNCTIONS", "STORAGE", "OUTFALLS"] {
            for r in rows(sec, 2)? {
                user_invert.insert(r[0].clone(), r[1].parse::<f64>().unwrap_or(0.0));
            }
        }
        let inverts: Vec<f64> = nodes.iter().map(|n| user_invert[n]).collect();
        let opts_owned = opts.clone();
        let opt_fn = move |k: &str| opts_owned.get(k).cloned();
        let sections = crate::hydrology::Sections {
            gages: rows("RAINGAGES", 1)?,
            subcatchments: rows("SUBCATCHMENTS", 1)?,
            subareas: rows("SUBAREAS", 1)?,
            infiltration: rows("INFILTRATION", 1)?,
            lid_controls: rows("LID_CONTROLS", 1)?,
            lid_usage: rows("LID_USAGE", 1)?,
            timeseries: rows("TIMESERIES", 1)?,
            evaporation: rows("EVAPORATION", 1)?,
            temperature: rows("TEMPERATURE", 1)?,
            adjustments: rows("ADJUSTMENTS", 1)?,
            adjustments_reset: {
                // EPA SWMM reads the sections in file order, and reading a subcatchment's
                // [SUBCATCHMENTS] line clears its adjustment patterns (subcatch.c,
                // subcatch_readParams): an [ADJUSTMENTS] pattern line before that line has
                // no effect.
                let mut sc_line: HashMap<&str, (usize, usize)> = HashMap::new();
                for (k, (n, rs)) in sections.iter().enumerate() {
                    if n == "SUBCATCHMENTS" {
                        for (i, r) in rs.iter().enumerate() {
                            sc_line.insert(r[0].as_str(), (k, i));
                        }
                    }
                }
                let mut reset = std::collections::HashSet::new();
                let mut m = 0;
                for (k, (n, rs)) in sections.iter().enumerate() {
                    if n == "ADJUSTMENTS" {
                        for (i, r) in rs.iter().enumerate() {
                            if r.len() > 1
                                && sc_line.get(r[1].as_str()).is_some_and(|&p| p > (k, i))
                            {
                                reset.insert(m);
                            }
                            m += 1;
                        }
                    }
                }
                reset
            },
            patterns: rows("PATTERNS", 1)?,
            aquifers: rows("AQUIFERS", 1)?,
            groundwater: rows("GROUNDWATER", 1)?,
            gwf: rows("GWF", 1)?,
            snowpacks: rows("SNOWPACKS", 1)?,
            hydrographs: rows("HYDROGRAPHS", 1)?,
            rdii: rows("RDII", 1)?,
            curves: &curves,
            title: swmm_title(text),
            opt: &opt_fn,
            read_file: &read_file,
        };
        let report = crate::hydrology::run(&sections, us_units, &nodes, &inverts, report_step_s)
            .map_err(bad)?;
        for (n, pts) in &report.record.nodes {
            if *n >= n_volumes {
                // An outfall's lateral inflow leaves the system there without touching its
                // depth, which EPA SWMM sets from the boundary condition and the connecting
                // link alone (dynwave.c skips outfalls; link.c, link_setOutfallDepth). With no
                // Route To subcatchment (refused above) nothing else reads it.
                notes.push(format!(
                    "runoff to outfall {} leaves the system there, as in EPA SWMM",
                    nodes[*n]
                ));
                continue;
            }
            // cfs to the file's flow units (EPA SWMM's Qcf), then to m³/s.
            let to_si = report.units.qcf * flow;
            inflows.push(RawInflow {
                node: nodes[*n].clone(),
                q: None,
                series: Some(pts.iter().map(|&(t, q)| [t, q * to_si]).collect()),
                outside: Outside::Zero,
            });
        }
        // RDII (rdii.c): each set of node flows held over its RDII step, as EPA SWMM's routing
        // reads its interface file (routing.c, addRdiiInflows).
        let rd = &report.record.rdii;
        #[allow(clippy::cast_precision_loss)]
        let step = rd.step as f64;
        for (c, &n) in rd.nodes.iter().enumerate() {
            if n >= n_volumes {
                notes.push(format!(
                    "RDII to outfall {} leaves the system there, as in EPA SWMM",
                    nodes[n]
                ));
                continue;
            }
            let to_si = report.units.qcf * flow;
            let mut pts: Vec<[f64; 2]> = Vec::new();
            for (k, (t, q)) in rd.flows.iter().enumerate() {
                pts.push([*t, f64::from(q[c]) * to_si]);
                if rd.flows.get(k + 1).is_none_or(|next| next.0 != t + step) {
                    pts.push([t + step, 0.0]);
                }
            }
            if pts.is_empty() {
                continue;
            }
            inflows.push(RawInflow {
                node: nodes[n].clone(),
                q: None,
                series: Some(pts),
                outside: Outside::Steps,
            });
        }
        Some(report)
    } else {
        None
    };
    let raw = RawNetwork {
        units: Some("SI".into()),
        junctions: js
            .iter()
            .map(|j| RawJunction {
                id: j.id.clone(),
                invert: j.invert,
                max_depth: Some(j.max_depth),
                interior: false,
                // EPA SWMM's full depth is raised to the crowns of the junction's links.
                pond: (j.ponded_area > 0.0)
                    .then(|| (j.invert + j.max_depth.max(crown(&j.id)), j.ponded_area)),
            })
            .collect(),
        outfalls,
        conduits,
        inflows,
        storages,
        outlets: Vec::new(),
        orifices,
        weirs,
        ratings,
        swmm_pumps,
        pumps: Vec::new(),
        duration_s: Some(duration_s),
        report_step_s: Some(report_step_s),
        junction_area,
        max_segment,
    };
    let file_conduits = raw.conduits.len();
    let mut model = build_model(raw)?;
    let file_links = model.link_ids.len();
    if let Some(dx) = max_segment
        && model.net.conduits.len() > file_conduits
    {
        notes.push(format!(
            "conduits longer than {dx} m are split into equal segments (spec 3.1): {} \
conduits in the file, {} segments; --max-segment none keeps one link per conduit",
            file_conduits,
            model.net.conduits.len()
        ));
    }
    // Flooding: with ponding off, water above a junction's rim (its full depth plus surcharge
    // depth) leaves the system, as SWMM's flooding does. A clipped outflow to a level below
    // the rim, solved exactly (spec 8).
    for (id, rim) in rims {
        let i = model
            .node_ids
            .iter()
            .position(|n| *n == id)
            .expect("junction is a node");
        model.net.structures.push(Structure {
            from: End::Volume(i),
            to: End::Head(rim - 1.0),
            kind: StructureKind::Outlet {
                z_outlet: rim,
                c: FLOOD_CONDUCTANCE,
                b: 1.0,
            },
        });
    }
    // Control rules and pump switches (spec 6.2).
    #[allow(clippy::cast_possible_truncation)]
    let start_day = (start / 86_400.0).floor() as i64;
    #[allow(clippy::cast_precision_loss)]
    let start_clock = start - start_day as f64 * 86_400.0;
    // MIN_SLOPE, in percent (project.c): it changes conduits' slopes as control rules read
    // them.
    let min_slope = match opt("MIN_SLOPE") {
        None => 0.0,
        Some(v) => {
            v.parse::<f64>()
                .ok()
                .filter(|x| (0.0..100.0).contains(x))
                .ok_or_else(|| parse(format!("MIN_SLOPE {v}")))?
                / 100.0
        }
    };
    let curve_points: HashMap<String, Vec<(f64, f64)>> = curves
        .iter()
        .map(|(k, (_, pts))| (k.clone(), pts.clone()))
        .collect();
    let mut controls = Controls::parse(
        &get("CONTROLS"),
        &ControlContext {
            model: &model,
            us_units,
            start_day,
            start_clock,
            curves: &curve_points,
            series: &series,
            conduits: &conduit_facts,
            max_depths: &max_depths,
            min_slope,
            slot: opt("SURCHARGE_METHOD").is_some_and(|v| v.eq_ignore_ascii_case("SLOT")),
            g: options.g,
        },
    )
    .map_err(parse)?;
    if let Some(v) = opt("RULE_STEP") {
        controls.rule_step = clock_seconds(v)
            .or_else(|| v.parse().ok())
            .filter(|s| *s >= 0.0)
            .ok_or_else(|| parse(format!("RULE_STEP {v}")))?;
    }
    Ok(InpModel {
        model,
        us_units,
        duration_s,
        report_step_s,
        report_start_s,
        routing_step_s,
        options,
        file_links,
        swmm_normal_flow,
        swmm_damping,
        notes,
        controls,
        runoff,
        step_control: None,
        step_memory: None,
    })
}

/// Curves by name: type and `(x, y)` points.
pub(crate) type Curves = HashMap<String, (String, Vec<(f64, f64)>)>;

/// The `[TRANSECTS]` section (EPA SWMM 5.2.4 `transect.c`, `transect_readParams`), in the
/// HEC-2 layout: `NC nLeft nRight nChannel` sets the Manning's n (a zero keeps the value
/// before it, and an overbank n of zero takes the channel's); `X1 name nSta xLeftBank
/// xRightBank 0 0 meander xFactor yFactor` starts a transect, whose station distances and
/// banks are multiplied by `xFactor` (0 means 1) and whose elevations are offset by `yFactor`;
/// `GR elevation station …` adds stations. Lengths are in the file's unit `len` (m).
fn read_transects(rows: &[Vec<String>], len: f64) -> Result<HashMap<String, Shape>, String> {
    struct Open {
        name: String,
        n: (f64, f64, f64),
        banks: (f64, f64),
        meander: f64,
        xf: f64,
        yf: f64,
        pts: Vec<(f64, f64)>,
    }
    let num = |v: &str| -> Result<f64, String> {
        v.parse::<f64>()
            .map_err(|e| format!("[TRANSECTS] {v}: {e}"))
    };
    let close = |o: Open, out: &mut HashMap<String, Shape>| -> Result<(), String> {
        let shape = Shape::transect(&o.pts, o.n.0, o.n.1, o.n.2, o.banks, o.meander)
            .map_err(|e| format!("transect {}: {e}", o.name))?;
        if out.insert(o.name.clone(), shape).is_some() {
            return Err(format!("transect {} is defined twice", o.name));
        }
        Ok(())
    };
    let mut out = HashMap::new();
    let (mut nl, mut nr, mut nc) = (0.0, 0.0, 0.0);
    let mut open: Option<Open> = None;
    for r in rows {
        match r[0].to_ascii_uppercase().as_str() {
            "NC" => {
                if r.len() < 4 {
                    return Err(format!(
                        "[TRANSECTS] NC needs three values: {}",
                        r.join(" ")
                    ));
                }
                if let Some(o) = open.take() {
                    close(o, &mut out)?;
                }
                let (a, b, c) = (num(&r[1])?, num(&r[2])?, num(&r[3])?);
                if a < 0.0 || b < 0.0 || c < 0.0 {
                    return Err(format!("[TRANSECTS] negative Manning's n: {}", r.join(" ")));
                }
                // transect.c, setManning: a zero keeps the value before it.
                if a > 0.0 {
                    nl = a;
                }
                if b > 0.0 {
                    nr = b;
                }
                if c > 0.0 {
                    nc = c;
                }
            }
            "X1" => {
                if r.len() < 10 {
                    return Err(format!("[TRANSECTS] X1 needs nine values: {}", r.join(" ")));
                }
                if let Some(o) = open.take() {
                    close(o, &mut out)?;
                }
                let v: Vec<f64> = r[2..10].iter().map(|t| num(t)).collect::<Result<_, _>>()?;
                let xf = if v[6] == 0.0 { 1.0 } else { v[6] };
                open = Some(Open {
                    name: r[1].clone(),
                    n: (nl, nr, nc),
                    banks: (v[1] * xf * len, v[2] * xf * len),
                    meander: v[5],
                    xf,
                    yf: v[7],
                    pts: Vec::new(),
                });
            }
            "GR" => {
                let Some(o) = open.as_mut() else {
                    return Err("[TRANSECTS] GR line before any X1 line".into());
                };
                if r.len() % 2 == 0 {
                    return Err(format!(
                        "[TRANSECTS] GR needs elevation-station pairs: {}",
                        r.join(" ")
                    ));
                }
                for pair in r[1..].chunks(2) {
                    let (z, x) = (num(&pair[0])?, num(&pair[1])?);
                    o.pts.push((x * o.xf * len, (z + o.yf) * len));
                }
            }
            k => return Err(format!("[TRANSECTS] unknown keyword {k}")),
        }
    }
    if let Some(o) = open.take() {
        close(o, &mut out)?;
    }
    Ok(out)
}

/// `Title[0]` as EPA SWMM 5.2.4 keeps it (`input.c`, `readData` and `readTitle`): the first
/// line of `[TITLE]` that is neither blank nor a comment, as read, with its line feed turned
/// into a space, and at most 1023 bytes.
fn swmm_title(text: &str) -> String {
    let mut in_title = false;
    for line in text.split_inclusive('\n') {
        let Some(tok) = line.split([' ', '\t', '\n', '\r']).find(|t| !t.is_empty()) else {
            continue;
        };
        if tok.starts_with(';') {
            continue;
        }
        if tok.starts_with('[') {
            in_title = tok.to_ascii_uppercase().starts_with("[TITLE");
            continue;
        }
        if in_title {
            let mut t = line
                .strip_suffix('\n')
                .map_or(line.to_string(), |l| format!("{l} "));
            if t.len() > 1023 {
                let mut n = 1023;
                while !t.is_char_boundary(n) {
                    n -= 1;
                }
                t.truncate(n);
            }
            return t;
        }
    }
    String::new()
}

/// The `[CURVES]` section: each curve's type and `(x, y)` points (EPA SWMM 5.2.4 `table.c`,
/// `table_readCurve` and `table_validate`). A curve's first line names its type; every line
/// after the name holds `x y` pairs; `x` must increase strictly.
fn read_curves(rows: &[Vec<String>]) -> Result<Curves, String> {
    const TYPES: &[&str] = &[
        "STORAGE",
        "DIVERSION",
        "TIDAL",
        "RATING",
        "CONTROL",
        "SHAPE",
        "WEIR",
        "PUMP1",
        "PUMP2",
        "PUMP3",
        "PUMP4",
        "PUMP5",
    ];
    let mut curves: Curves = HashMap::new();
    for r in rows {
        let first = !curves.contains_key(&r[0]);
        let entry = curves.entry(r[0].clone()).or_default();
        let pairs = if first {
            let t = r[1].to_ascii_uppercase();
            if !TYPES.contains(&t.as_str()) {
                return Err(format!("curve {}: unknown type {}", r[0], r[1]));
            }
            entry.0 = t;
            &r[2..]
        } else {
            &r[1..]
        };
        if pairs.len() % 2 != 0 {
            return Err(format!(
                "curve {}: values must come in x y pairs: {}",
                r[0],
                r.join(" ")
            ));
        }
        for p in pairs.chunks(2) {
            let v = |s: &String| {
                s.parse::<f64>()
                    .map_err(|e| format!("curve {}: {e} in {}", r[0], r.join(" ")))
            };
            entry.1.push((v(&p[0])?, v(&p[1])?));
        }
    }
    for (name, (_, pts)) in &curves {
        if let Some(w) = pts.windows(2).find(|w| w[1].0 <= w[0].0) {
            return Err(format!(
                "curve {name}: x values must increase ({} then {})",
                w[0].0, w[1].0
            ));
        }
    }
    Ok(curves)
}

/// A `[STORAGE]` line (EPA SWMM 5.2.4 `node.c`, `storage_readParams`, public domain):
/// `Name Elev MaxDepth InitDepth Shape {Curve | p1 p2 p3} [SurDepth [Fevap [Psi Ksat IMD]]]`.
/// The shapes' dimensions become the coefficients of `A(d)` as EPA SWMM computes them, in the
/// file's units, and are then converted to SI (spec 6.1).
fn read_storage(
    r: &[String],
    curves: &Curves,
    len: f64,
    evaporating: bool,
    notes: &mut Vec<String>,
) -> Result<RawStorage, ModelError> {
    use std::f64::consts::PI;
    let id = &r[0];
    let parse = |m: String| ModelError::Parse(format!("storage {id}: {m}"));
    let bad = |m: String| ModelError::Unsupported(format!("storage {id}: {m}"));
    let num = |i: usize| -> Result<f64, ModelError> {
        let v = r
            .get(i)
            .ok_or_else(|| parse(format!("missing field {i} in {}", r.join(" "))))?;
        v.parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or_else(|| parse(format!("{v} is not a number")))
    };
    let (invert, max_depth, init_depth) = (num(1)?, num(2)?, num(3)?);
    let shape = r[4].to_ascii_uppercase();
    let (curve, next) = if shape == "TABULAR" {
        let (_, pts) = curves
            .get(&r[5])
            .ok_or_else(|| bad(format!("unknown curve {}", r[5])))?;
        let pts = pts.iter().map(|&(d, a)| (d * len, a * len * len)).collect();
        (AreaCurve::Table(pts), 6)
    } else {
        let (y0, y1, y2) = (num(5)?, num(6)?, num(7)?);
        // EPA SWMM's checks: a0 ≥ 0; dimensions > 0 and side slope ≥ 0; paraboloid height > 0.
        let dims_ok = y0 > 0.0 && y1 > 0.0 && y2 >= 0.0;
        let (a1, a2, a0, power) = match shape.as_str() {
            "FUNCTIONAL" if y2 >= 0.0 => (y0, y1, y2, true),
            "CYLINDRICAL" if dims_ok => (0.0, 0.0, PI * y0 / 2.0 * y1 / 2.0, false),
            "CONICAL" if dims_ok => {
                let (a, b, z) = (y0 / 2.0, y1 / 2.0, y2);
                (2.0 * PI * b * z, PI * b / a * z * z, PI * a * b, false)
            }
            "PARABOLIC" if dims_ok && y2 > 0.0 => (PI * y0 / 2.0 * y1 / 2.0 / y2, 0.0, 0.0, false),
            "PYRAMIDAL" if dims_ok => (2.0 * (y0 + y1) * y2, 4.0 * y2 * y2, y0 * y1, false),
            "FUNCTIONAL" | "CYLINDRICAL" | "CONICAL" | "PARABOLIC" | "PYRAMIDAL" => {
                return Err(parse(format!("invalid {shape} parameters {y0} {y1} {y2}")));
            }
            s => return Err(bad(format!("unknown shape {s}"))),
        };
        // A(d) in the file's units, d in the file's units: convert both to SI.
        let curve = if power {
            AreaCurve::Power {
                a0: a0 * len * len,
                a1: a1 * len.powf(2.0 - a2),
                a2,
            }
        } else {
            AreaCurve::Quadratic {
                a0: a0 * len * len,
                a1: a1 * len,
                a2,
            }
        };
        (curve, 8)
    };
    if let Err(e) = curve.validate() {
        return Err(bad(e));
    }
    if max_depth <= 0.0 {
        return Err(bad("a maximum depth of zero is not supported".into()));
    }
    if init_depth < 0.0 || init_depth > max_depth {
        return Err(parse(format!(
            "initial depth {init_depth} must lie between 0 and the maximum depth {max_depth}"
        )));
    }
    let sur_depth = if r.len() > next { num(next)? } else { 0.0 };
    if sur_depth != 0.0 {
        return Err(bad(
            "a surcharge depth (a closed, pressurised unit) is not supported yet".into(),
        ));
    }
    let fevap = if r.len() > next + 1 {
        num(next + 1)?
    } else {
        0.0
    };
    if fevap != 0.0 && evaporating {
        return Err(bad(format!(
            "evaporation factor {fevap}: evaporation from storage units is not routed yet"
        )));
    }
    if fevap != 0.0 {
        notes.push(format!(
            "storage {id}: evaporation factor {fevap} has no effect without evaporation"
        ));
    }
    // Exfiltration (exfil.c, exfil_readStorageParams): Ksat alone, or Psi Ksat IMD; none
    // when Ksat is 0.
    let seep = &r[(next + 2).min(r.len())..];
    let ksat = match seep.len() {
        0 => 0.0,
        1 => num(next + 2)?,
        3 => {
            num(next + 2)?;
            num(next + 4)?;
            num(next + 3)?
        }
        _ => {
            return Err(parse(format!(
                "exfiltration needs Ksat or Psi Ksat IMD: {}",
                r.join(" ")
            )));
        }
    };
    if ksat != 0.0 {
        return Err(bad("exfiltration is not supported".into()));
    }
    Ok(RawStorage {
        id: id.clone(),
        invert: invert * len,
        max_depth: Some(max_depth * len),
        init_depth: init_depth * len,
        area: 0.0,
        curve: Some(curve),
    })
}

impl InpModel {
    /// Results rows at time `t` in the file's units: node depth `h` (junctions and outfalls)
    /// and link flow `Q`.
    #[must_use]
    pub fn rows(&self, state: &State, t: f64) -> String {
        let (len, flow) = if self.us_units { (FT, CFS) } else { (1.0, 1.0) };
        let m = &self.model;
        let mut s = String::new();
        for (i, id) in m.node_ids.iter().enumerate() {
            if id.contains(SEGMENT_MARK) {
                continue;
            }
            let h = (state.eta[i] - m.node_inverts[i]).max(0.0) / len;
            let _ = writeln!(s, "{t},{id},node,{h:.9},");
        }
        for (o, head) in m.outfalls.iter().zip(m.outfall_heads()) {
            let _ = writeln!(
                s,
                "{t},{},node,{:.9},",
                o.id,
                (head - o.invert).max(0.0) / len
            );
        }
        for (j, id) in m.link_ids.iter().enumerate().take(self.file_links) {
            if id.contains(SEGMENT_MARK) {
                continue;
            }
            let _ = writeln!(s, "{t},{id},link,,{:.9}", state.q[j] / flow);
        }
        s
    }
}

/// What [`simulate_inp`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct InpSummary {
    /// Steps taken.
    pub steps: usize,
    /// Steps shortened by the Courant limit.
    pub courant_limited: usize,
    /// Steps shortened by the step-error control's estimate (spec 4.4).
    pub error_limited: usize,
    /// Steps shortened to land on a pump switch (spec 4.4).
    pub event_limited: usize,
    /// Sum of absolute step mass errors, m³.
    pub mass_error: f64,
    /// Total external inflow, m³.
    pub inflow: f64,
    /// Total outflow at outfalls and by flooding, m³.
    pub outflow: f64,
    /// Solver work over all steps.
    pub work: SolverWork,
}

/// Runs a `.inp` model over its period with steps no longer than `dt_max` (and the Courant
/// limit), landing on each report time by splitting the interval evenly, and returns the
/// results CSV with rows at every report time after the start.
///
/// # Errors
///
/// [`ModelError::Unsupported`] naming the time if a step fails.
pub fn simulate_inp(
    im: &mut InpModel,
    state: &mut State,
    dt_max: f64,
    courant: f64,
) -> Result<(String, InpSummary), ModelError> {
    simulate_inp_span(im, state, dt_max, courant, &Span::default()).map(|(csv, sum, _)| (csv, sum))
}

/// Where [`simulate_inp_span`] starts and stops.
#[derive(Debug, Clone, Default)]
pub struct Span {
    /// Simulation time to start from, s: `state` is the state at that time.
    pub start: f64,
    /// Stop after this many steps (a step-cost benchmark), if given.
    pub max_steps: Option<usize>,
    /// Stop at this simulation time, s, if given (the last step is shortened to land on it).
    pub end: Option<f64>,
    /// Stop at the first report time at or after this, returning the state there.
    pub save_at: Option<f64>,
}

/// [`simulate_inp`] over part of the period, for snapshots and step-cost benchmarks: from
/// `span.start` (with `state` the state at that time) to the end of the period, or to
/// `span.max_steps` steps, or to `span.end`, or to the first report time at or after
/// `span.save_at`, whichever comes first. Returns the report rows written, the summary, and the time it stopped at.
/// Control rules start afresh at `span.start`: rule timers (`TIMEOPEN`, `TIMECLOSED`) count
/// from there, so a run from a snapshot is a replay of the state, not of the rules' history.
///
/// # Errors
///
/// As [`simulate_inp`].
pub fn simulate_inp_span(
    im: &mut InpModel,
    state: &mut State,
    dt_max: f64,
    courant: f64,
    span: &Span,
) -> Result<(String, InpSummary, f64), ModelError> {
    let mut sum = InpSummary {
        steps: 0,
        courant_limited: 0,
        error_limited: 0,
        event_limited: 0,
        mass_error: 0.0,
        inflow: 0.0,
        outflow: 0.0,
        work: SolverWork::default(),
    };
    let mut csv = String::from("t,element_id,element_type,h,Q\n");
    let opts = im.options;
    let mut t = span.start;
    // The first report time after the start.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mut k = (span.start / im.report_step_s + 1e-9).floor() as u32 + 1;
    while t < im.duration_s - 1e-9 && span.max_steps.is_none_or(|m| sum.steps < m) {
        let next = (f64::from(k) * im.report_step_s).min(im.duration_s);
        let next = span.end.map_or(next, |e| next.min(e));
        im.model.update_outfalls(state, opts.g);
        let limit = stable_dt(&im.model.net, state, &opts, courant);
        let cap = dt_max.min(limit);
        if limit < dt_max {
            sum.courant_limited += 1;
        }
        // Step-error control (spec 4.4): the estimate's step, then a pump switch to land on.
        // Without a step behind it, a run takes the control's shortest step.
        let mut cap = cap;
        if let Some(control) = im.step_control {
            let (allowed, event) = match &im.step_memory {
                Some(m) => (
                    m.next,
                    pump_event_step(
                        &im.model.net,
                        &im.model.pump_switches,
                        state,
                        m,
                        control.min_step,
                    ),
                ),
                None => (control.min_step, f64::INFINITY),
            };
            if allowed < cap {
                cap = allowed;
                sum.error_limited += 1;
            }
            if event < cap {
                cap = event;
                sum.event_limited += 1;
            }
        }
        // Steps end at each report time, and at each rule time when RULE_STEP is set.
        let stop = im.controls.next_rule_after(t).map_or(next, |r| r.min(next));
        let left = stop - t;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let pieces = (left / cap).ceil().max(1.0) as u32;
        let dt = left / f64::from(pieces);
        let sources = im.model.sources_over(t, t + dt);
        let now = im.model.sources_over(t, t);
        im.controls.apply(&mut im.model, state, t, dt, &now);
        let start = im.step_control.is_some().then(|| state.eta.clone());
        let r = step(&im.model.net, state, &sources, dt, &opts).map_err(|e| {
            ModelError::Unsupported(format!("step from t = {t} s, dt = {dt} s failed: {e}"))
        })?;
        sum.steps += 1;
        sum.mass_error += r.mass_error.abs();
        sum.inflow += dt * sources.iter().sum::<f64>();
        sum.outflow += r.boundary_outflow;
        sum.work.add_work(&r.work);
        if let (Some(control), Some(start)) = (im.step_control, start) {
            let next = im
                .step_memory
                .as_ref()
                .map_or(next_step(&control, dt, None), |m| {
                    let mut skip = vec![false; start.len()];
                    for &i in m.limited.iter().chain(&r.limited_volumes) {
                        skip[i] = true;
                    }
                    let err = step_error(
                        &im.model.net.volumes,
                        &m.before,
                        &start,
                        &state.eta,
                        m.dt,
                        dt,
                        &skip,
                    );
                    next_step(&control, dt, err)
                });
            im.step_memory = Some(StepMemory {
                before: start,
                dt,
                limited: r.limited_volumes.clone(),
                next,
            });
        }
        t += dt;
        if t >= next - 1e-9 {
            t = next;
            im.model.update_outfalls(state, opts.g);
            if t >= im.report_start_s - 1e-6 {
                csv.push_str(&im.rows(state, t));
            }
            k += 1;
            if span.save_at.is_some_and(|s| t >= s - 1e-9)
                || span.end.is_some_and(|e| t >= e - 1e-9)
            {
                break;
            }
        }
    }
    Ok((csv, sum, t))
}

#[cfg(test)]
mod tests {
    use super::*;

    const TWO_PIPES: &str = "\
[TITLE]
two pipes
[OPTIONS]
FLOW_UNITS CFS
FLOW_ROUTING DYNWAVE
LINK_OFFSETS DEPTH
START_DATE 01/01/2002
START_TIME 00:00:00
END_DATE 01/01/2002
END_TIME 02:00:00
REPORT_STEP 00:15:00
ROUTING_STEP 0:00:20
MIN_SURFAREA 12.557
HEAD_TOLERANCE 0.005
[JUNCTIONS]
;;Name Elev MaxDepth InitDepth SurDepth Aponded
J1 100 10 0 0 0
J2 99 10 0 0 0
[OUTFALLS]
O1 98 FREE NO
[CONDUITS]
C1 J1 J2 500 0.013 0 0 0 0
C2 J2 O1 500 0.015 0 0 0 0
[XSECTIONS]
C1 CIRCULAR 2 0 0 0 1
C2 TRAPEZOIDAL 3 4 1 1 1
[INFLOWS]
J1 FLOW TS FLOW 1.0 2.0 1.0
[TIMESERIES]
TS 0 0
TS 0.5 5
TS 2.0 5
[COORDINATES]
J1 0 0
";

    /// `[LOSSES]` (spec 3.1): coefficients and a flap gate go to the conduit; a split conduit
    /// keeps the entry loss at its first segment, the exit loss at its last and shares the
    /// average loss by length; seepage and losses on other links are refused by name.
    #[test]
    fn local_losses_are_read() {
        let deck = |losses: &str| {
            TWO_PIPES.replace(
                "[XSECTIONS]",
                &format!("[LOSSES]\n;;Link Kin Kout Kavg Flap Seep\n{losses}\n[XSECTIONS]"),
            )
        };
        let m = parse_inp(&deck("C1 0.5 1.0 0.3 YES 0\nC2 0.2 0.2 0"), None).expect("parses");
        let c = &m.model.net.conduits;
        assert_eq!(
            c[0].losses,
            Losses {
                entry: 0.5,
                exit: 1.0,
                avg: 0.3
            }
        );
        assert!(c[0].flap_gate && !c[1].flap_gate);
        assert_eq!(c[1].losses.entry, 0.2);
        // Split into segments.
        let m = parse_inp(&deck("C1 0.5 1.0 0.3 YES"), Some(100.0)).expect("parses");
        let (mut entry, mut exit, mut avg, mut gates) = (Vec::new(), Vec::new(), 0.0, 0);
        for (k, id) in m.model.net.conduits.iter().zip(&m.model.link_ids) {
            if id == "C1" || id.starts_with(&format!("C1{SEGMENT_MARK}")) {
                entry.push(k.losses.entry);
                exit.push(k.losses.exit);
                avg += k.losses.avg;
                gates += usize::from(k.flap_gate);
            }
        }
        assert_eq!(entry.len(), 2);
        assert_eq!((entry[0], entry[1]), (0.5, 0.0));
        assert_eq!((exit[0], exit[1]), (0.0, 1.0));
        assert!((avg - 0.3).abs() < 1e-15);
        assert_eq!(gates, 1);
        for (bad_line, what) in [
            ("C1 0.5 1.0 0.3 NO 0.1", "seepage"),
            ("C1 -0.5 1.0 0.3", "invalid coefficient"),
            ("C1 0.5 1.0 0.3 MAYBE", "flap gate"),
            ("J1 0.5 0 0", "conduits only"),
            ("C1 0.5 1.0", "at least 4 fields"),
        ] {
            let e = parse_inp(&deck(bad_line), None)
                .expect_err(bad_line)
                .to_string();
            assert!(e.contains(what), "{bad_line}: {e}");
        }
    }

    /// Tokens as EPA SWMM's `getTokens` splits them: a double-quoted run is one token
    /// without its quotes.
    #[test]
    fn quoted_tokens_are_one_token() {
        assert_eq!(
            swmm_tokens(r#"rg1 VOLUME 0:01 1 FILE "my rain.dat" rg1 MM"#),
            [
                "rg1",
                "VOLUME",
                "0:01",
                "1",
                "FILE",
                "my rain.dat",
                "rg1",
                "MM"
            ]
        );
        assert_eq!(swmm_tokens(r#"a "" b"#), ["a", "", "b"]);
        assert_eq!(
            swmm_tokens(r#"a "open to the end"#),
            ["a", "open to the end"]
        );
        assert_eq!(swmm_tokens("  a\tb  "), ["a", "b"]);
    }

    /// Dry-weather inflow as EPA SWMM 5.2.4 computes it (inflow_getDwfInflow): the average
    /// times the monthly, daily and hourly factors, the weekend's hourly factors on Saturday
    /// and Sunday, held over each clock hour; pattern names are case-insensitive. 29 June
    /// 2012 is a Friday.
    #[test]
    fn dry_weather_inflow_follows_its_patterns() {
        let text = TWO_PIPES
            .replace("START_DATE 01/01/2002", "START_DATE 06/29/2012")
            .replace("START_TIME 00:00:00", "START_TIME 22:30:00")
            .replace("END_DATE 01/01/2002", "END_DATE 06/30/2012")
            .replace("J1 FLOW TS FLOW 1.0 2.0 1.0\n", "")
            .replace(
                "[COORDINATES]",
                "[DWF]\nJ2 FLOW 2.0 \"mon\" Day HOUR wkend\n[PATTERNS]\n\
                 MON MONTHLY 1 1 1 1 1 1.5 1 1 1 1 1 1\n\
                 day DAILY 1 1 1 1 1 2 3\n\
                 hour HOURLY 1 1 1 1 1 1 1 1 1 1 1 1\n\
                 hour 1 1 1 1 1 1 1 1 1 1 1 4\n\
                 wkend WEEKEND 5 7 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1\n\
                 [COORDINATES]",
            );
        let im = parse_inp(&text, None).unwrap();
        let q = |t0: f64, t1: f64| im.model.sources_over(t0, t1)[1] / CFS;
        // Friday 22:30-23:00: June 1.5 × Friday 2 × hourly(22) 1.
        assert!((q(0.0, 1800.0) - 2.0 * 1.5 * 2.0).abs() < 1e-12);
        // Friday 23:00-24:00: hourly(23) 4.
        assert!((q(1800.0, 5400.0) - 2.0 * 1.5 * 2.0 * 4.0).abs() < 1e-12);
        // Saturday 00:00-01:00 and 01:00-02:00: Saturday 3, weekend hours 5 and 7.
        assert!((q(5400.0, 9000.0) - 2.0 * 1.5 * 3.0 * 5.0).abs() < 1e-12);
        assert!((q(9000.0, 12600.0) - 2.0 * 1.5 * 3.0 * 7.0).abs() < 1e-12);
        // Across an hour's end, the mean of the two.
        assert!((q(4500.0, 6300.0) - 2.0 * 1.5 * (8.0 + 15.0) / 2.0).abs() < 1e-12);
        let bad = text.replace("\"mon\" Day", "nope");
        assert!(matches!(
            parse_inp(&bad, None),
            Err(ModelError::Unsupported(_))
        ));
        let quality = text.replace("J2 FLOW 2.0", "J2 TSS 2.0");
        assert!(matches!(
            parse_inp(&quality, None),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// A report start after the start drops the rows before it; one between report steps is
    /// refused.
    #[test]
    fn report_start_drops_earlier_rows() {
        let late = TWO_PIPES.replace(
            "REPORT_STEP 00:15:00",
            "REPORT_STEP 00:15:00\nREPORT_START_DATE 01/01/2002\nREPORT_START_TIME 01:00:00",
        );
        let mut im = parse_inp(&late, None).unwrap();
        assert_eq!(im.report_start_s, 3600.0);
        let mut state = im.model.initial_state();
        let (csv, _) = simulate_inp(&mut im, &mut state, 20.0, 1.0).unwrap();
        let times: std::collections::BTreeSet<String> = csv
            .lines()
            .skip(1)
            .map(|l| l.split(',').next().unwrap().to_string())
            .collect();
        assert_eq!(
            times.into_iter().collect::<Vec<_>>(),
            ["3600", "4500", "5400", "6300", "7200"]
        );
        let between = late.replace("REPORT_START_TIME 01:00:00", "REPORT_START_TIME 01:05:00");
        assert!(matches!(
            parse_inp(&between, None),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// ALLOW_PONDING YES ponds nothing without a ponded area (EPA SWMM's `canPond`), so it is
    /// read then and refused with one; IGNORE_* NO options are read.
    #[test]
    fn ponding_and_ignore_no_are_read() {
        let yes = TWO_PIPES.replace(
            "LINK_OFFSETS DEPTH",
            "LINK_OFFSETS DEPTH\nALLOW_PONDING YES\nIGNORE_ROUTING NO\nIGNORE_QUALITY NO",
        );
        let im = parse_inp(&yes, None).unwrap();
        assert!(im.notes.iter().any(|n| n.contains("ALLOW_PONDING YES")));
        // A ponded area widens the junction above its full depth (10 ft) to that area, and
        // takes away its flood outlet.
        let ponded = yes.replace("J2 99 10 0 0 0", "J2 99 10 0 0 50");
        let p = parse_inp(&ponded, None).unwrap();
        let ft = 0.3048;
        let (a, b) = (&im.model.net.volumes[1], &p.model.net.volumes[1]);
        let full = 99.0 * ft + 10.0 * ft;
        let grow = |v: &inundate_geom::VolumeFn| v.volume(full + 1.0) - v.volume(full);
        assert!((grow(b) - 50.0 * ft * ft).abs() < 1e-9, "{}", grow(b));
        assert!((grow(a) - 12.557 * ft * ft).abs() < 1e-9, "{}", grow(a));
        assert_eq!(
            p.model.net.structures.len() + 1,
            im.model.net.structures.len()
        );
        // Without ALLOW_PONDING the area is not read.
        let off = TWO_PIPES.replace("J2 99 10 0 0 0", "J2 99 10 0 0 50");
        assert_eq!(
            parse_inp(&off, None).unwrap().model.net.structures.len(),
            im.model.net.structures.len()
        );
        assert!(
            parse_inp(
                &yes.replace("ALLOW_PONDING YES", "ALLOW_PONDING MAYBE"),
                None
            )
            .is_err()
        );
        let ignore = TWO_PIPES.replace(
            "LINK_OFFSETS DEPTH",
            "LINK_OFFSETS DEPTH\nIGNORE_ROUTING YES",
        );
        assert!(matches!(
            parse_inp(&ignore, None),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// Evaporation that can be non-zero is refused with an open conduit, which loses water to
    /// it in EPA SWMM's routing, and read with closed ones only; zero evaporation is read with
    /// either.
    #[test]
    fn evaporation_needs_closed_conduits() {
        for (evap, ok) in [
            ("CONSTANT 0.0", true),
            ("MONTHLY 0 0 0 0 0 0 0 0 0 0 0 0", true),
            ("CONSTANT 0.1", false),
            ("MONTHLY 0 0 0 0 0 0 0.1 0 0 0 0 0", false),
        ] {
            let text = TWO_PIPES.replace(
                "[JUNCTIONS]",
                &format!("[EVAPORATION]\n{evap}\n[JUNCTIONS]"),
            );
            let r = parse_inp(&text, None);
            if ok {
                r.expect(evap);
            } else {
                assert!(
                    matches!(r, Err(ModelError::Unsupported(ref m)) if m.contains("C2")),
                    "{evap}"
                );
                let closed = text.replace("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 CIRCULAR 3 0 0 0 1");
                parse_inp(&closed, None).expect(evap);
            }
        }
    }

    /// A run saved at a report time and resumed from that state ends bit for bit where the
    /// uninterrupted run ends (a deck without control rules), and `max_steps` and `end` stop
    /// where they say.
    #[test]
    fn a_saved_state_resumes_exactly() {
        let run = || parse_inp(TWO_PIPES, None).expect("parses");
        let mut whole = run();
        let mut s_whole = whole.model.initial_state();
        simulate_inp(&mut whole, &mut s_whole, 20.0, 0.9).expect("runs");

        let mut first = run();
        let mut s = first.model.initial_state();
        let save = Span {
            save_at: Some(2_000.0),
            ..Span::default()
        };
        let (_, _, t) = simulate_inp_span(&mut first, &mut s, 20.0, 0.9, &save).expect("runs");
        assert!(
            (t - 2_700.0).abs() < 1e-9,
            "stops at the next report time, not {t}"
        );
        let (t, mut s) = crate::read_state(&crate::write_state(t, &s)).expect("round trip");
        let mut second = run();
        let resume = Span {
            start: t,
            ..Span::default()
        };
        simulate_inp_span(&mut second, &mut s, 20.0, 0.9, &resume).expect("runs");
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&s.eta), bits(&s_whole.eta));
        assert_eq!(bits(&s.q), bits(&s_whole.q));

        let mut third = run();
        let mut s3 = third.model.initial_state();
        let few = Span {
            max_steps: Some(7),
            ..Span::default()
        };
        let (_, sum, _) = simulate_inp_span(&mut third, &mut s3, 20.0, 0.9, &few).expect("runs");
        assert_eq!(sum.steps, 7);
        let mut fourth = run();
        let mut s4 = fourth.model.initial_state();
        let until = Span {
            end: Some(1_234.5),
            ..Span::default()
        };
        let (_, _, t4) = simulate_inp_span(&mut fourth, &mut s4, 20.0, 0.9, &until).expect("runs");
        assert!((t4 - 1_234.5).abs() < 1e-9, "ends at 1234.5 s, not {t4}");
    }

    /// Under step-error control (spec 4.4) a run saved at a report time and resumed from the
    /// snapshot, which carries the control's memory, ends bit for bit where the uninterrupted
    /// run ends.
    #[test]
    fn a_controlled_run_resumes_exactly() {
        let run = || {
            let mut im = parse_inp(TWO_PIPES, None).expect("parses");
            im.step_control = Some(crate::step_control::StepControl {
                level_tol: crate::step_control::LEVEL_TOL,
                min_step: im.routing_step_s,
            });
            im
        };
        let mut whole = run();
        let mut s_whole = whole.model.initial_state();
        simulate_inp(&mut whole, &mut s_whole, 60.0, 0.9).expect("runs");

        let mut first = run();
        let mut s = first.model.initial_state();
        let save = Span {
            save_at: Some(2_000.0),
            ..Span::default()
        };
        let (_, _, t) = simulate_inp_span(&mut first, &mut s, 60.0, 0.9, &save).expect("runs");
        let mut text = crate::write_state(t, &s);
        text.push_str(&crate::step_control::write_memory(
            first.step_memory.as_ref().expect("memory"),
        ));
        let (t, mut s) = crate::read_state(&text).expect("round trip");
        let mut second = run();
        second.step_memory = crate::step_control::read_memory(&text).expect("reads");
        let resume = Span {
            start: t,
            ..Span::default()
        };
        simulate_inp_span(&mut second, &mut s, 60.0, 0.9, &resume).expect("runs");
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&s.eta), bits(&s_whole.eta));
        assert_eq!(bits(&s.q), bits(&s_whole.q));
    }

    /// Spec 4.4: the estimate shortens steps, and a tighter tolerance takes more steps and
    /// lands closer to a 1 s run. On the two-pipe deck, a quarter of the tolerance halves the
    /// largest depth error at the report times (0.0152 to 0.0077 ft; the file's fixed 20 s
    /// steps: 360 steps, 0.0088 ft), as a first-order scheme's error, `∝ √tol`, should.
    #[test]
    fn the_control_follows_the_levels() {
        let depths = |csv: &str| -> Vec<f64> {
            csv.lines()
                .filter(|l| l.contains(",node,"))
                .map(|l| l.split(',').nth(3).expect("h").parse().expect("number"))
                .collect()
        };
        let mut fine = parse_inp(TWO_PIPES, None).expect("parses");
        let mut s_fine = fine.model.initial_state();
        let (reference, _) = simulate_inp(&mut fine, &mut s_fine, 1.0, 0.9).expect("runs");
        let reference = depths(&reference);
        let controlled = |tol: f64| {
            let mut im = parse_inp(TWO_PIPES, None).expect("parses");
            im.step_control = Some(crate::step_control::StepControl {
                level_tol: tol,
                min_step: 1.0,
            });
            let mut s = im.model.initial_state();
            simulate_inp(&mut im, &mut s, 600.0, 0.9).expect("runs")
        };
        let err = |csv: &str| {
            depths(csv)
                .iter()
                .zip(&reference)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max)
        };
        let (csv_a, sum_a) = controlled(crate::step_control::LEVEL_TOL);
        let (csv_b, sum_b) = controlled(crate::step_control::LEVEL_TOL / 4.0);
        assert!(sum_a.error_limited > 0 && sum_b.error_limited > 0);
        assert!(sum_a.steps < sum_b.steps);
        assert!(err(&csv_b) < err(&csv_a));
    }

    #[test]
    fn reads_custom_shapes_from_their_shape_curves() {
        // A CUSTOM section 3 ft high on a SHAPE curve of constant relative width 4/3 is a
        // closed 4 ft by 3 ft rectangle: the geometry of RECT_CLOSED, exactly.
        let custom = TWO_PIPES
            .replace("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 CUSTOM 3 BOX 0 0 1")
            .replace(
                "[TIMESERIES]",
                "[CURVES]\nBOX SHAPE 0 1.3333333333333333 1 1.3333333333333333\n[TIMESERIES]",
            );
        let rect = TWO_PIPES.replace("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 RECT_CLOSED 3 4 0 0 1");
        let a = parse_inp(&custom, None).expect("custom parses");
        let b = parse_inp(&rect, None).expect("rect parses");
        let (sa, sb) = (
            &a.model.net.conduits.last().expect("C2").section,
            &b.model.net.conduits.last().expect("C2").section,
        );
        assert!(matches!(sa, Section::Shaped(s) if s.kind() == ShapeKind::Custom));
        for i in 0..=30 {
            let h = sa.depth() * f64::from(i) / 30.0;
            assert!((sa.area(h) - sb.area(h)).abs() < 1e-12, "area at {h}");
            assert!(
                (sa.perimeter(h) - sb.perimeter(h)).abs() < 1e-12,
                "perimeter at {h}"
            );
            assert!(
                (sa.top_width(h) - sb.top_width(h)).abs() < 1e-12,
                "width at {h}"
            );
        }
        // The curve must exist and be a SHAPE curve.
        for (from, to) in [
            ("C2 CUSTOM 3 BOX", "C2 CUSTOM 3 NONE"),
            ("BOX SHAPE", "BOX STORAGE"),
        ] {
            assert!(parse_inp(&custom.replace(from, to), None).is_err(), "{to}");
        }
    }

    #[test]
    fn reads_units_shapes_inflows_and_offsets() {
        let mut im = parse_inp(TWO_PIPES, None).expect("parses");
        assert!(im.us_units);
        assert_eq!(im.duration_s, 7200.0);
        assert_eq!(im.report_step_s, 900.0);
        assert_eq!(im.routing_step_s, 20.0);
        assert_eq!(im.notes.len(), 1, "{:?}", im.notes);
        let m = &im.model;
        assert_eq!(m.node_ids, ["J1", "J2"]);
        assert!((m.node_inverts[0] - 100.0 * FT).abs() < 1e-12);
        let c2 = &m.net.conduits[1];
        assert!(matches!(c2.section, Section::Trapezoid { .. }));
        assert!((c2.section.depth() - 3.0 * FT).abs() < 1e-12);
        assert!((c2.length - 500.0 * FT).abs() < 1e-9);
        // Q = Sfactor · ts + baseline = 2 · 5 + 1 = 11 cfs on the plateau.
        let q = m.sources_over(3600.0, 3700.0)[0];
        assert!((q - 11.0 * CFS).abs() < 1e-12, "{q}");
        // Two flooding overflows follow the two file links.
        assert_eq!(im.file_links, 2);
        assert_eq!(m.net.structures.len(), 2);
        let mut s = im.model.initial_state();
        let (csv, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
        assert!(sum.mass_error < 1e-6, "{sum:?}");
        assert_eq!(csv.lines().filter(|l| l.contains(",node,")).count(), 8 * 3);
        assert_eq!(csv.lines().filter(|l| l.contains(",link,")).count(), 8 * 2);
        // Nothing floods with 10 ft of junction depth.
        assert!(sum.outflow > 0.0 && sum.outflow <= sum.inflow);
    }

    /// Issue #12: as in EPA SWMM (`inflow.c`, `table_tseriesLookup` with `extend` FALSE), an
    /// inflow time series gives zero outside its time range, while the baseline goes on.
    #[test]
    fn inflow_series_end_at_zero_and_the_baseline_goes_on() {
        let text = TWO_PIPES
            .replace("END_TIME 02:00:00", "END_TIME 03:00:00")
            .replace("TS 2.0 5", "TS 1.0 5");
        let im = parse_inp(&text, None).expect("parses");
        let m = &im.model;
        let q = |t0: f64, t1: f64| m.sources_over(t0, t1)[0] / CFS;
        // On the plateau: 2 · 5 + 1 = 11 cfs. After the series ends: the baseline, 1 cfs.
        assert!((q(3000.0, 3100.0) - 11.0).abs() < 1e-12);
        assert!(
            (q(5400.0, 5500.0) - 1.0).abs() < 1e-12,
            "{}",
            q(5400.0, 5500.0)
        );
        // Straddling the end: (11 · 100 + 1 · 100) / 200 = 6 cfs.
        assert!((q(3500.0, 3700.0) - 6.0).abs() < 1e-12);
        // Over the run: 2 · (½ · 5 · 1800 + 5 · 1800) + 1 · 10,800 = 37,800 cfs·s.
        let total = 10_800.0 * q(0.0, 10_800.0);
        assert!((total - 37_800.0).abs() < 1e-8, "{total}");
    }

    /// Issue #19: a short line is an error, never a panic.
    #[test]
    fn short_lines_are_errors_not_panics() {
        for (from, to) in [
            ("J2 99 10 0 0 0", "J2"),
            ("O1 98 FREE NO", "O1 98"),
            ("C1 CIRCULAR 2 0 0 0 1", "C1"),
            ("C1 CIRCULAR 2 0 0 0 1", "C1 CIRCULAR 2"),
            ("C1 J1 J2 500 0.013 0 0 0 0", "C1 J1"),
            ("J1 FLOW TS FLOW 1.0 2.0 1.0", "J1"),
            ("J1 FLOW TS FLOW 1.0 2.0 1.0", "J1 FLOW"),
        ] {
            let text = TWO_PIPES.replace(from, to);
            let r = std::panic::catch_unwind(|| parse_inp(&text, None));
            assert!(
                matches!(r, Ok(Err(ModelError::Parse(_)))),
                "{to}: {:?}",
                r.map(|x| x.map(|_| ()))
            );
        }
    }

    /// Issue #19: EPA SWMM (node.c, outfall_setOutletDepth) puts a FREE or NORMAL outfall at
    /// its invert when the conduit enters above it; only a flush conduit gets min(normal,
    /// critical) depth (or normal depth).
    #[test]
    fn outfall_below_an_offset_conduit_sits_at_its_invert() {
        for (offset, kind) in [(0.0, "FREE"), (0.5, "FREE"), (0.5, "NORMAL")] {
            let text = TWO_PIPES
                .replace(
                    "C2 J2 O1 500 0.015 0 0 0 0",
                    &format!("C2 J2 O1 500 0.015 0 {offset} 0 0"),
                )
                .replace("O1 98 FREE NO", &format!("O1 98 {kind} NO"));
            let mut im = parse_inp(&text, None).expect("parses");
            let mut s = im.model.initial_state();
            simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            let head = im.model.outfall_heads()[0];
            let invert = 98.0 * FT;
            assert!(s.q[1] > 0.1, "C2 carries flow: {:?}", s.q);
            if offset > 0.0 {
                assert_eq!(head, invert, "{kind} offset {offset}");
            } else {
                assert!(head > invert + 0.01, "flush: {head} vs {invert}");
            }
        }
    }

    #[test]
    fn split_conduits_are_hidden_and_conserve() {
        let mut im = parse_inp(TWO_PIPES, Some(30.0)).expect("parses");
        // 500 ft = 152.4 m → 6 segments each, 5 interior points each.
        assert_eq!(im.model.node_ids.len(), 2 + 10);
        let mut s = im.model.initial_state();
        let (csv, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
        assert!(sum.mass_error < 1e-6, "{sum:?}");
        assert!(!csv.contains(SEGMENT_MARK));
        assert_eq!(csv.lines().filter(|l| l.contains(",link,")).count(), 8 * 2);
    }

    /// Every EPA SWMM shape with a closed form or a table (design spec 3.3) is read, in the
    /// file's units; standard ellipse and arch sizes come from EPA SWMM's size codes.
    #[test]
    fn reads_every_closed_and_tabulated_shape() {
        for (xs, depth_ft) in [
            ("C2 TRIANGULAR 3 4 0 0 1", 3.0),
            ("C2 RECT_TRIANGULAR 3 4 1 0 1", 3.0),
            ("C2 RECT_ROUND 3 4 2.5 0 1", 3.0),
            ("C2 MODBASKETHANDLE 3 2 0 0 1", 3.0),
            ("C2 FILLED_CIRCULAR 3 0.5 0 0 1", 2.5),
            ("C2 PARABOLIC 3 4 0 0 1", 3.0),
            ("C2 POWER 3 4 2 0 1", 3.0),
            ("C2 EGG 3 0 0 0 1", 3.0),
            ("C2 HORSESHOE 3 0 0 0 1", 3.0),
            ("C2 GOTHIC 3 0 0 0 1", 3.0),
            ("C2 CATENARY 3 0 0 0 1", 3.0),
            ("C2 SEMIELLIPTICAL 3 0 0 0 1", 3.0),
            ("C2 BASKETHANDLE 3 0 0 0 1", 3.0),
            ("C2 SEMICIRCULAR 3 0 0 0 1", 3.0),
            ("C2 HORIZ_ELLIPSE 3 4.6 0 0 1", 3.0),
            ("C2 VERT_ELLIPSE 4.6 3 0 0 1", 4.6),
            ("C2 ARCH 3 4 0 0 1", 3.0),
            // Size code 5 (minor axis 27 in) by a zero width, and by the third field.
            ("C2 HORIZ_ELLIPSE 5 0 0 0 1", 27.0 / 12.0),
            ("C2 HORIZ_ELLIPSE 1 1 5 0 1", 27.0 / 12.0),
            ("C2 ARCH 1 0 0 0 1", 11.0 / 12.0),
        ] {
            let text = TWO_PIPES.replace("C2 TRAPEZOIDAL 3 4 1 1 1", xs);
            let mut im = parse_inp(&text, None).unwrap_or_else(|e| panic!("{xs}: {e:?}"));
            let c2 = im.model.net.conduits.last().expect("C2").section.clone();
            assert!(
                (c2.depth() - depth_ft * FT).abs() < 1e-12,
                "{xs}: {}",
                c2.depth()
            );
            let mut s = im.model.initial_state();
            let (_, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            assert!(sum.mass_error < 1e-6, "{xs}: {sum:?}");
        }
        // Errors are refused with the link's name, never a panic.
        for xs in [
            "C2 RECT_TRIANGULAR 3 4 4 0 1",
            "C2 FILLED_CIRCULAR 3 3 0 0 1",
            "C2 ARCH 200 0 0 0 1",
            "C2 RECT_ROUND 1 4 0 0 1",
        ] {
            let text = TWO_PIPES.replace("C2 TRAPEZOIDAL 3 4 1 1 1", xs);
            assert!(
                matches!(parse_inp(&text, None), Err(ModelError::Unsupported(m)) if m.contains("C2")),
                "{xs}"
            );
        }
        let text = TWO_PIPES.replace("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 EGG 3 x 0 0 1");
        assert!(matches!(parse_inp(&text, None), Err(ModelError::Parse(_))));
    }

    /// Storage units of every EPA SWMM 5.2.4 shape (node.c, storage_readParams), in place of
    /// junction J2: their plan area at 2 ft deep, in ft², and a mass-conserving run.
    #[test]
    fn reads_every_storage_shape() {
        use inundate_geom::VolumeFn;
        use std::f64::consts::PI;
        let deck = |st: &str| {
            TWO_PIPES.replace("J2 99 10 0 0 0\n", "").replace(
                "[OUTFALLS]",
                &format!("[STORAGE]\n{st}\n[CURVES]\nSC STORAGE 0 100\nSC 4 300\n[OUTFALLS]"),
            )
        };
        for (st, area_ft2) in [
            (
                "J2 99 10 0 FUNCTIONAL 1000 0.5 50",
                50.0 + 1000.0 * 2f64.sqrt(),
            ),
            ("J2 99 10 0 CYLINDRICAL 20 10 0", PI * 50.0),
            (
                "J2 99 10 0 CONICAL 20 10 2",
                PI * 50.0 + 2.0 * PI * 5.0 * 2.0 * 2.0 + PI * 0.5 * 4.0 * 4.0,
            ),
            ("J2 99 10 0 PARABOLIC 20 10 4", PI * 50.0 / 4.0 * 2.0),
            ("J2 99 10 0 PYRAMIDAL 20 10 2", 28.0 * 18.0),
            ("J2 99 10 0 TABULAR SC", 200.0),
            ("J2 99 10 1 TABULAR SC 0 0", 200.0),
            ("J2 99 10 0 TABULAR SC 0 0.5 0", 200.0),
            ("J2 99 10 0 TABULAR SC 0 0 1 0 0", 200.0),
        ] {
            let mut im = parse_inp(&deck(st), None).unwrap_or_else(|e| panic!("{st}: {e:?}"));
            let i = im
                .model
                .node_ids
                .iter()
                .position(|n| n == "J2")
                .expect("J2");
            let VolumeFn::Sum(parts) = &im.model.net.volumes[i] else {
                panic!("{st}: storage and conduit ends")
            };
            let a = parts[0].slope((99.0 + 2.0) * FT) / (FT * FT);
            assert!((a - area_ft2).abs() < 1e-9 * area_ft2, "{st}: {a} ft²");
            let mut s = im.model.initial_state();
            let (_, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            assert!(sum.mass_error < 1e-6, "{st}: {sum:?}");
        }
        for st in [
            "J2 99 10 0 TABULAR SC 1",
            "J2 99 10 0 TABULAR SC 0 0 0.1",
            "J2 99 10 0 TABULAR SC 0 0 1 0.1 0",
            "J2 99 10 0 TABULAR NONE",
            "J2 99 10 0 PARABOLOID 20 10 4",
            "J2 99 0 0 CYLINDRICAL 20 10 0",
            "J2 99 10 0 FUNCTIONAL 1000 -0.5 0",
        ] {
            assert!(
                matches!(parse_inp(&deck(st), None), Err(ModelError::Unsupported(m)) if m.contains("J2")),
                "{st} should be refused"
            );
        }
        for st in [
            "J2 99 10 11 CYLINDRICAL 20 10 0",
            "J2 99 10 0 PARABOLIC 20 10 0",
            "J2 99 10 0 CYLINDRICAL 0 10 0",
            "J2 99 10 0 FUNCTIONAL 1000 0.5 -1",
            "J2 99 10 0 CYLINDRICAL 20 x 0",
            "J2 99 10 0 TABULAR SC 0 0 1 0",
        ] {
            assert!(
                matches!(parse_inp(&deck(st), None), Err(ModelError::Parse(_))),
                "{st} should be a parse error"
            );
        }
        let bad_curve = deck("J2 99 10 0 TABULAR SC").replace("SC 4 300", "SC 0 300");
        assert!(
            matches!(parse_inp(&bad_curve, None), Err(ModelError::Parse(m)) if m.contains("SC"))
        );
        let bad_curve = deck("J2 99 10 0 TABULAR SC").replace("SC 4 300", "SC 4");
        assert!(matches!(
            parse_inp(&bad_curve, None),
            Err(ModelError::Parse(_))
        ));
    }

    /// Orifices (EPA SWMM 5.2.4 link.c, orifice_readParams and orifice_validate) in place of
    /// conduit C2: side and bottom, circular and rectangular, their coefficients, EPA SWMM's
    /// crest and full-depth rules, and refusals.
    #[test]
    fn reads_orifices() {
        use inundate_hydraulics::step::StructureKind;
        let deck = |line: &str, xs: &str| {
            TWO_PIPES
                .replace("C2 J2 O1 500 0.015 0 0 0 0\n", "")
                .replace("C2 TRAPEZOIDAL 3 4 1 1 1", xs)
                .replace("[XSECTIONS]", &format!("[ORIFICES]\n{line}\n[XSECTIONS]"))
        };
        let g2 = (2.0 * StepOptions::default().g).sqrt();
        for (line, xs, crest_ft, c_orif, h_crit) in [
            (
                "OR J2 O1 SIDE 0.5 0.6",
                "OR RECT_CLOSED 1 2 0 0",
                99.5,
                0.6 * 2.0 * FT * FT * g2,
                None,
            ),
            (
                "OR J2 O1 BOTTOM 0 0.6 NO 0",
                "OR CIRCULAR 2 0 0 0",
                99.0,
                0.6 * std::f64::consts::PI * FT * FT * g2,
                Some(0.6 / 0.414 * 0.5 * FT),
            ),
            // A negative offset is zero; a crest below the outfall's invert is raised to it.
            (
                "OR J2 O1 SIDE -3 0.6",
                "OR CIRCULAR 2 0 0 0",
                99.0,
                0.6 * std::f64::consts::PI * FT * FT * g2,
                None,
            ),
        ] {
            let text = deck(line, xs);
            let mut im = parse_inp(&text, None).unwrap_or_else(|e| panic!("{line}: {e:?}"));
            let st = im
                .model
                .net
                .structures
                .iter()
                .find(|s| matches!(s.kind, StructureKind::Orifice { .. }))
                .expect("orifice");
            let StructureKind::Orifice {
                crest,
                c_orif: c,
                h_crit: hc,
                ..
            } = st.kind
            else {
                unreachable!()
            };
            assert!(
                (crest - crest_ft * FT).abs() < 1e-12,
                "{line}: crest {crest}"
            );
            assert!(
                (c - c_orif).abs() < 1e-12 * c_orif,
                "{line}: {c} vs {c_orif}"
            );
            assert_eq!(
                hc.map(|h| (h * 1e12).round()),
                h_crit.map(|h: f64| (h * 1e12).round()),
                "{line}"
            );
            assert!(im.model.link_ids.iter().any(|l| l == "OR"));
            let mut s = im.model.initial_state();
            let (_, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            assert!(sum.mass_error < 1e-6, "{line}: {sum:?}");
        }
        let text = TWO_PIPES
            .replace("C2 J2 O1 500 0.015 0 0 0 0\n", "")
            .replace("C2 TRAPEZOIDAL 3 4 1 1 1", "OR RECT_CLOSED 12 2 0 0")
            .replace(
                "[XSECTIONS]",
                "[ORIFICES]\nOR J2 O1 SIDE 1 0.6\n[XSECTIONS]",
            );
        let im = parse_inp(&text, None).expect("parses");
        // J2's rim: its 10 ft maximum depth raised to the side orifice's crown, 1 + 12 ft.
        let i = im
            .model
            .node_ids
            .iter()
            .position(|n| n == "J2")
            .expect("J2");
        let rim = im
            .model
            .net
            .structures
            .iter()
            .find_map(|s| match (s.from, &s.kind) {
                (End::Volume(v), StructureKind::Outlet { z_outlet, .. }) if v == i => {
                    Some(*z_outlet)
                }
                _ => None,
            });
        assert_eq!(rim.map(|z| (z / FT * 1e9).round() / 1e9), Some(99.0 + 13.0));
        for (line, xs) in [
            ("OR J2 O1 SIDE 0.5 0.6 YES", "OR RECT_CLOSED 1 2 0 0"),
            ("OR J2 O1 SIDE 0.5 0.6", "OR RECT_OPEN 1 2 0 0"),
            ("OR J2 O1 SIDE 0.5 0", "OR RECT_CLOSED 1 2 0 0"),
        ] {
            assert!(
                matches!(parse_inp(&deck(line, xs), None), Err(ModelError::Unsupported(m)) if m.contains("OR")),
                "{line} {xs} should be refused"
            );
        }
        for (line, xs) in [
            ("OR J2 O1 TOP 0.5 0.6", "OR RECT_CLOSED 1 2 0 0"),
            ("OR J2 O1 SIDE 0.5 -1", "OR RECT_CLOSED 1 2 0 0"),
            ("OR J2 O1 SIDE 0.5 0.6 MAYBE", "OR RECT_CLOSED 1 2 0 0"),
            ("OR J2 O1 SIDE 0.5", "OR RECT_CLOSED 1 2 0 0"),
        ] {
            assert!(
                matches!(parse_inp(&deck(line, xs), None), Err(ModelError::Parse(_))),
                "{line} should be a parse error"
            );
        }
    }

    /// Weirs (EPA SWMM 5.2.4 link.c, weir_readParams, weir_validate and weir_getFlow) in
    /// place of the second conduit: the law's parameters in SI, the crest and full-depth
    /// rules, and refusals.
    #[test]
    fn reads_weirs() {
        use inundate_hydraulics::step::{StructureKind, Weir};
        let deck = |line: &str, xs: &str| {
            TWO_PIPES
                .replace("C2 J2 O1 500 0.015 0 0 0 0\n", "")
                .replace("C2 TRAPEZOIDAL 3 4 1 1 1", xs)
                .replace("[XSECTIONS]", &format!("[WEIRS]\n{line}\n[XSECTIONS]"))
        };
        // Cd in ft^(1/2)/s to SI.
        let c = FT.sqrt();
        let weir = |crest_ft: f64, height_ft: f64| Weir {
            crest: crest_ft * FT,
            height: height_ft * FT,
            c1: 0.0,
            length: 0.0,
            end_con: 0.0,
            side_flow: false,
            villemonte: 1.5,
            c2: 0.0,
            surcharge: true,
            roadway: None,
        };
        for (line, xs, want) in [
            (
                "W J2 O1 TRANSVERSE 0.5 3.33",
                "W RECT_OPEN 2 4 0 0",
                Weir {
                    c1: 3.33 * c,
                    length: 4.0 * FT,
                    ..weir(99.5, 2.0)
                },
            ),
            (
                "W J2 O1 SIDEFLOW 0.5 3.0 NO 2 * NO",
                "W RECT_OPEN 2 4 0 0",
                Weir {
                    c1: 3.0 * c,
                    length: 4.0 * FT,
                    end_con: 2.0,
                    side_flow: true,
                    villemonte: 5.0 / 3.0,
                    surcharge: false,
                    roadway: None,
                    ..weir(99.5, 2.0)
                },
            ),
            // A negative offset is zero; a crest below the outfall's invert is raised to it.
            (
                "W J2 O1 V-NOTCH -3 2.5 * 2",
                "W TRIANGULAR 2 4 0 0",
                Weir {
                    villemonte: 2.5,
                    c2: 2.5 * 1.0 * c,
                    ..weir(99.0, 2.0)
                },
            ),
            (
                "W J2 O1 TRAPEZOIDAL 0.5 3.33 NO 2 2.5 YES 0 0 *",
                "W TRAPEZOIDAL 2 4 1 3",
                Weir {
                    c1: 3.33 * c,
                    length: 4.0 * FT,
                    c2: 2.5 * 2.0 * c,
                    ..weir(99.5, 2.0)
                },
            ),
        ] {
            let text = deck(line, xs);
            let mut im = parse_inp(&text, None).unwrap_or_else(|e| panic!("{line}: {e:?}"));
            let got = im
                .model
                .net
                .structures
                .iter()
                .find_map(|s| match s.kind {
                    StructureKind::Weir(w) => Some(w),
                    _ => None,
                })
                .expect("weir");
            let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * (1.0 + b.abs());
            assert!(
                close(got.crest, want.crest)
                    && close(got.height, want.height)
                    && close(got.c1, want.c1)
                    && close(got.length, want.length)
                    && close(got.c2, want.c2)
                    && got.end_con == want.end_con
                    && got.side_flow == want.side_flow
                    && got.villemonte == want.villemonte
                    && got.surcharge == want.surcharge
                    && got.roadway == want.roadway,
                "{line}: {got:?} vs {want:?}"
            );
            assert!(im.model.link_ids.iter().any(|l| l == "W"));
            let mut s = im.model.initial_state();
            let (_, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            assert!(sum.mass_error < 1e-6, "{line}: {sum:?}");
        }
        // J2's rim: its 10 ft maximum depth raised to the weir's crown, 1 + 12 ft.
        let im = parse_inp(
            &deck("W J2 O1 TRANSVERSE 1 3.33", "W RECT_OPEN 12 4 0 0"),
            None,
        )
        .expect("parses");
        let i = im
            .model
            .node_ids
            .iter()
            .position(|n| n == "J2")
            .expect("J2");
        let rim = im
            .model
            .net
            .structures
            .iter()
            .find_map(|s| match (s.from, &s.kind) {
                (End::Volume(v), StructureKind::Outlet { z_outlet, .. }) if v == i => {
                    Some(*z_outlet)
                }
                _ => None,
            });
        assert_eq!(rim.map(|z| (z / FT * 1e9).round() / 1e9), Some(99.0 + 13.0));
        for (line, xs) in [
            ("W J2 O1 TRANSVERSE 0.5 3.33 YES", "W RECT_OPEN 2 4 0 0"),
            ("W J2 O1 TRANSVERSE 0.5 0", "W RECT_OPEN 2 4 0 0"),
            (
                "W J2 O1 TRANSVERSE 0.5 3.33 NO 0 0 YES 0 0 CD",
                "W RECT_OPEN 2 4 0 0",
            ),
        ] {
            assert!(
                matches!(parse_inp(&deck(line, xs), None), Err(ModelError::Unsupported(m)) if m.contains('W')),
                "{line} {xs} should be refused"
            );
        }
        for (line, xs) in [
            ("W J2 O1 BROAD 0.5 3.33", "W RECT_OPEN 2 4 0 0"),
            ("W J2 O1 TRANSVERSE 0.5 -1", "W RECT_OPEN 2 4 0 0"),
            ("W J2 O1 TRANSVERSE 0.5 3.33 MAYBE", "W RECT_OPEN 2 4 0 0"),
            ("W J2 O1 TRANSVERSE 0.5 3.33 NO -1", "W RECT_OPEN 2 4 0 0"),
            ("W J2 O1 TRANSVERSE 0.5", "W RECT_OPEN 2 4 0 0"),
            ("W J2 O1 TRANSVERSE 0.5 3.33", "W RECT_CLOSED 2 4 0 0"),
            ("W J2 O1 V-NOTCH 0.5 2.5", "W TRAPEZOIDAL 2 0 1 1"),
        ] {
            assert!(
                matches!(parse_inp(&deck(line, xs), None), Err(ModelError::Parse(_))),
                "{line} {xs} should be a parse error"
            );
        }
    }

    /// Outlets (EPA SWMM 5.2.4 link.c, outlet_readParams and outlet_getFlow) in place of the
    /// second conduit: the rating in SI, the crest and full-depth rules, and refusals.
    #[test]
    fn reads_outlets() {
        use inundate_hydraulics::step::{Rating, RatingCurve, StructureKind};
        let deck = |line: &str| {
            TWO_PIPES
                .replace("C2 J2 O1 500 0.015 0 0 0 0\n", "")
                .replace("C2 TRAPEZOIDAL 3 4 1 1 1\n", "")
                .replace(
                    "[XSECTIONS]",
                    &format!("[CURVES]\nRC RATING 0 0 1 2\nRC 3 5\n[OUTLETS]\n{line}\n[XSECTIONS]"),
                )
        };
        for (line, want) in [
            (
                "OUT J2 O1 0.5 FUNCTIONAL/DEPTH 2 0.5",
                Rating {
                    crest: 99.5 * FT,
                    curve: RatingCurve::Power {
                        c: 2.0 * CFS / FT.sqrt(),
                        b: 0.5,
                    },
                    head: false,
                    gated: false,
                    setting: 1.0,
                },
            ),
            (
                "OUT J2 O1 0.5 FUNCTIONAL/HEAD 2 1.5 YES",
                Rating {
                    crest: 99.5 * FT,
                    curve: RatingCurve::Power {
                        c: 2.0 * CFS / FT.powf(1.5),
                        b: 1.5,
                    },
                    head: true,
                    gated: true,
                    setting: 1.0,
                },
            ),
            // A negative offset is zero; a crest below the outfall's invert is raised to it.
            (
                "OUT J2 O1 -3 TABULAR RC NO",
                Rating {
                    crest: 99.0 * FT,
                    curve: RatingCurve::Table(vec![
                        (0.0, 0.0),
                        (FT, 2.0 * CFS),
                        (3.0 * FT, 5.0 * CFS),
                    ]),
                    head: false,
                    gated: false,
                    setting: 1.0,
                },
            ),
        ] {
            let text = deck(line);
            let mut im = parse_inp(&text, None).unwrap_or_else(|e| panic!("{line}: {e:?}"));
            let got = im
                .model
                .net
                .structures
                .iter()
                .find_map(|s| match &s.kind {
                    StructureKind::Rating(r) => Some(r.clone()),
                    _ => None,
                })
                .expect("outlet");
            let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * (1.0 + b.abs());
            let same_curve = match (&got.curve, &want.curve) {
                (RatingCurve::Power { c, b }, RatingCurve::Power { c: c2, b: b2 }) => {
                    close(*c, *c2) && b == b2
                }
                (RatingCurve::Table(t), RatingCurve::Table(t2)) => {
                    t.len() == t2.len()
                        && t.iter()
                            .zip(t2)
                            .all(|(p, q)| close(p.0, q.0) && close(p.1, q.1))
                }
                _ => false,
            };
            assert!(
                close(got.crest, want.crest)
                    && same_curve
                    && got.head == want.head
                    && got.gated == want.gated,
                "{line}: {got:?} vs {want:?}"
            );
            assert!(im.model.link_ids.iter().any(|l| l == "OUT"));
            let mut s = im.model.initial_state();
            let (_, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            assert!(sum.mass_error < 1e-6, "{line}: {sum:?}");
        }
        for line in [
            "OUT J2 O1 0.5 FUNCTIONAL 0 0.5",
            "OUT J2 O1 0.5 FUNCTIONAL 2 -1",
            "OUT J2 O1 0.5 FUNCTIONAL 2 4",
        ] {
            assert!(
                matches!(parse_inp(&deck(line), None), Err(ModelError::Unsupported(m)) if m.contains("OUT")),
                "{line} should be refused"
            );
        }
        let falling = deck("OUT J2 O1 0.5 TABULAR RC").replace("RC 3 5", "RC 3 1");
        assert!(matches!(
            parse_inp(&falling, None),
            Err(ModelError::Unsupported(m)) if m.contains("falls")
        ));
        for line in [
            "OUT J2 O1 0.5 RATED 2 0.5",
            "OUT J2 O1 0.5 FUNCTIONAL/LEVEL 2 0.5",
            "OUT J2 O1 0.5 FUNCTIONAL 2",
            "OUT J2 O1 0.5 FUNCTIONAL 2 0.5 MAYBE",
            "OUT J2 O1 0.5 FUNCTIONAL 2 0.5 NO 1",
            "OUT J2 O1 0.5 TABULAR NONE",
        ] {
            assert!(
                matches!(parse_inp(&deck(line), None), Err(ModelError::Parse(_))),
                "{line} should be a parse error"
            );
        }
    }

    /// Pumps (EPA SWMM 5.2.4 link.c, pump_readParams and pump_validate) in place of the second
    /// conduit: each curve type's law in SI, the status and switch depths, and refusals.
    #[test]
    fn reads_pumps() {
        use inundate_hydraulics::step::StructureKind;
        let deck = |line: &str, ty: &str| {
            TWO_PIPES
                .replace("C2 J2 O1 500 0.015 0 0 0 0\n", "")
                .replace("C2 TRAPEZOIDAL 3 4 1 1 1\n", "")
                .replace(
                    "[XSECTIONS]",
                    &format!(
                        "[CURVES]\nPC {ty} {}\n[PUMPS]\n{line}\n[XSECTIONS]",
                        if ty.starts_with("PUMP3") || ty.starts_with("PUMP5") {
                            "1 5 3 2"
                        } else {
                            "1 2 3 5"
                        }
                    ),
                )
        };
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * (1.0 + b.abs());
        let same = |t: &[(f64, f64)], u: &[(f64, f64)]| {
            t.len() == u.len()
                && t.iter()
                    .zip(u)
                    .all(|(p, q)| close(p.0, q.0) && close(p.1, q.1))
        };
        let r = 1e-3;
        for (line, ty) in [
            ("P J2 O1 PC", "PUMP3"),
            ("P J2 O1 PC ON", "PUMP5"),
            ("P J2 O1 PC OFF 2 1", "PUMP4"),
            ("P J2 O1 PC ON 2", "PUMP2"),
        ] {
            let text = deck(line, ty);
            let mut im = parse_inp(&text, None).unwrap_or_else(|e| panic!("{line}: {e:?}"));
            let pump = im
                .model
                .net
                .structures
                .iter()
                .position(|s| s.kind.lifts())
                .expect("pump");
            let pts = [(FT, 2.0 * CFS), (3.0 * FT, 5.0 * CFS)];
            let inlet_ok = |z: f64| close(z, 99.0 * FT);
            match (ty, &im.model.net.structures[pump].kind) {
                (
                    "PUMP3" | "PUMP5",
                    StructureKind::Pump {
                        curve,
                        inlet,
                        setting,
                        variable_speed,
                    },
                ) => {
                    let falling = [(FT, 5.0 * CFS), (3.0 * FT, 2.0 * CFS)];
                    assert!(same(curve, &falling) && inlet_ok(*inlet), "{line}");
                    assert!(
                        *setting == 1.0 && *variable_speed == (ty == "PUMP5"),
                        "{line}"
                    );
                }
                (
                    "PUMP4",
                    StructureKind::DepthPump {
                        inlet,
                        curve,
                        setting,
                    },
                ) => {
                    assert!(inlet_ok(*inlet) && *setting == 0.0, "{line}");
                    assert!(same(curve, &pts), "{line}");
                }
                ("PUMP2", StructureKind::DepthPump { curve, setting, .. }) => {
                    // One step at 1 ft, from 2 to 5 cfs over the millimetre below it.
                    let ramps = [(FT - r, 2.0 * CFS), (FT, 5.0 * CFS)];
                    assert!(*setting == 1.0, "{line}");
                    assert!(same(curve, &ramps), "{line}");
                }
                (_, k) => panic!("{line}: {k:?}"),
            }
            let switches = &im.model.pump_switches;
            match ty {
                "PUMP4" => {
                    assert_eq!(switches.len(), 1);
                    assert!(close(switches[0].on_depth, 2.0 * FT));
                    assert!(close(switches[0].off_depth, FT));
                    assert_eq!(switches[0].structure, pump);
                }
                "PUMP2" => assert!(switches.len() == 1 && switches[0].off_depth == 0.0),
                _ => assert!(switches.is_empty()),
            }
            let mut s = im.model.initial_state();
            let (_, sum) = simulate_inp(&mut im, &mut s, 20.0, 0.9).expect("runs");
            assert!(sum.mass_error < 1e-6, "{line}: {sum:?}");
        }
        for (line, ty) in [("P J2 O1 *", "PUMP3"), ("P J2 O1 PC", "PUMP1")] {
            assert!(
                matches!(parse_inp(&deck(line, ty), None), Err(ModelError::Unsupported(m)) if m.contains('P')),
                "{line} {ty} should be refused"
            );
        }
        for (line, ty) in [
            ("P J2 O1 PC", "RATING"),
            ("P J2 O1 NONE", "PUMP3"),
            ("P J2 O1 PC MAYBE", "PUMP3"),
            ("P J2 O1 PC ON 1 2", "PUMP3"),
            ("P J2 O1 PC ON -1", "PUMP3"),
            ("P J2 O1 PC ON 2 1 0", "PUMP3"),
        ] {
            assert!(
                matches!(parse_inp(&deck(line, ty), None), Err(ModelError::Parse(_))),
                "{line} {ty} should be a parse error"
            );
        }
    }

    /// Dates as EPA SWMM 5.2 reads them (`datetime.c`, `datetime_strToDate`, month-day-year).
    #[test]
    fn dates_are_read_as_epa_swmm_reads_them() {
        let d = |s: &str| date_days(s);
        assert_eq!(d("01/15/2002"), d("1-15-2002"));
        assert_eq!(d("01/15/2002"), d("JAN-15-2002"));
        assert_eq!(d("01/15/2002"), d("jan/15/2002"));
        assert_eq!(
            d("03/01/2024").zip(d("02/28/2024")).map(|(a, b)| a - b),
            Some(2)
        );
        assert_eq!(
            d("03/01/2023").zip(d("02/28/2023")).map(|(a, b)| a - b),
            Some(1)
        );
        assert_eq!(
            d("01/01/2001").zip(d("12/31/2000")).map(|(a, b)| a - b),
            Some(1)
        );
        for bad in [
            "02/29/2023",
            "13/01/2002",
            "00/10/2002",
            "04/31/2002",
            "1/2",
            "1.5",
            "0:30",
        ] {
            assert_eq!(d(bad), None, "{bad}");
        }
    }

    /// Time series lines (spec 8): entries out of order, or a time without a value, are
    /// errors, as in EPA SWMM (`table_validate`, `table_readTimeseries`).
    #[test]
    fn bad_time_series_are_errors() {
        for (from, to) in [
            ("TS 0.5 5", "TS 0 5"),
            ("TS 2.0 5", "TS 0.25 5"),
            ("TS 2.0 5", "TS 2.0 5 3.0"),
            ("TS 0 0", "TS 01/01/2002 0 0 01/01/2002"),
            ("TS 0 0", "TS 0 zero"),
            ("TS 0 0", "TS 01/01/2002 1:00 0"),
        ] {
            let text = TWO_PIPES.replace(from, to);
            assert!(
                matches!(parse_inp(&text, None), Err(ModelError::Parse(_))),
                "{to} should be a parse error"
            );
        }
        // A dated entry at the start: TS's first point is at t = 0.
        let text = TWO_PIPES.replace("TS 0 0", "TS JAN-01-2002 0:00 0");
        let im = parse_inp(&text, None).expect("parses");
        let q = im.model.sources_over(3600.0, 3700.0)[0];
        assert!((q - 11.0 * CFS).abs() < 1e-12, "{q}");
    }

    #[test]
    fn reads_normal_flow_limited_as_epa_swmm_does() {
        for (line, rule) in [
            ("HEAD_TOLERANCE 0.005", Some(NormalFlowLimit::Both)),
            ("NORMAL_FLOW_LIMITED BOTH", Some(NormalFlowLimit::Both)),
            ("NORMAL_FLOW_LIMITED slope", Some(NormalFlowLimit::Slope)),
            ("NORMAL_FLOW_LIMITED FROUDE", Some(NormalFlowLimit::Froude)),
            ("NORMAL_FLOW_LIMITED NONE", None),
        ] {
            let im = parse_inp(&TWO_PIPES.replace("HEAD_TOLERANCE 0.005", line), None).unwrap();
            assert_eq!(im.swmm_normal_flow, rule, "{line}");
            // Read for the SWMM 5 compatibility mode only: the default engine ignores it.
            assert_eq!(im.options.normal_flow_limit, None, "{line}");
        }
    }

    /// Force mains (spec 3.3): `FORCE_MAIN` is a circle with Hazen–Williams C, or under
    /// `FORCE_MAIN_EQUATION D-W` a roughness height in inches (US) or millimetres, and EPA
    /// SWMM's equivalent Manning's n below full (forcmain.c, forcemain_getEquivN).
    #[test]
    fn force_mains_are_read() {
        use inundate_hydraulics::step::Friction;
        let fm = TWO_PIPES.replace("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 FORCE_MAIN 3 120 0 0 1");
        let k = &parse_inp(&fm, None).unwrap().model.net.conduits[1];
        assert_eq!(k.friction, Friction::HazenWilliams { c: 120.0 });
        assert!(matches!(k.section, Section::Circular { .. }));
        // Slope 1 ft in 500 ft: n = 1.067 / C (d / S)^0.04.
        let s = 1.0 / (500.0_f64 * 500.0 - 1.0).sqrt();
        assert!(
            (k.n - 1.067 / 120.0 * (3.0 / s).powf(0.04)).abs() < 1e-12,
            "{}",
            k.n
        );
        let dw = fm
            .replace("C2 FORCE_MAIN 3 120", "C2 FORCE_MAIN 3 0.06")
            .replace(
                "LINK_OFFSETS DEPTH",
                "LINK_OFFSETS DEPTH\nFORCE_MAIN_EQUATION D-W",
            );
        let k = &parse_inp(&dw, None).unwrap().model.net.conduits[1];
        let Friction::DarcyWeisbach {
            roughness,
            viscosity,
        } = k.friction
        else {
            panic!("{:?}", k.friction)
        };
        assert!((roughness - 0.06 * 0.0254).abs() < 1e-15);
        assert!((viscosity - 1.1e-5 * FT * FT).abs() < 1e-20);
        assert!(
            parse_inp(
                &fm.replace("C2 FORCE_MAIN 3 120", "C2 FORCE_MAIN 3 0"),
                None
            )
            .is_err()
        );
        assert!(
            parse_inp(
                &fm.replace(
                    "LINK_OFFSETS DEPTH",
                    "LINK_OFFSETS DEPTH\nFORCE_MAIN_EQUATION X"
                ),
                None
            )
            .is_err()
        );
    }

    #[test]
    fn refuses_what_it_does_not_read() {
        for (from, to) in [
            ("[COORDINATES]", "[SUBCATCHMENTS]"),
            ("HEAD_TOLERANCE 0.005", "WIDGETS 1"),
            ("FLOW_ROUTING DYNWAVE", "FLOW_ROUTING KINWAVE"),
            ("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 STREET ST1 0 0 0 1"),
            ("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 RECT_OPEN 3 4 1 0 1"),
            ("C2 TRAPEZOIDAL 3 4 1 1 1", "C2 WIDGET 3 4 1 0 1"),
            ("O1 98 FREE NO", "O1 98 TIDAL T1 NO"),
            ("TS 0 0", "TS FILE ts.dat"),
            ("HEAD_TOLERANCE 0.005", "NORMAL_FLOW_LIMITED NO"),
        ] {
            let text = TWO_PIPES.replace(from, to);
            assert!(
                matches!(parse_inp(&text, None), Err(ModelError::Unsupported(_))),
                "{to} should be refused"
            );
        }
    }
    /// `[TRANSECTS]` as EPA SWMM reads it: a zero n keeps the value before it, an overbank n of
    /// zero takes the channel's, station distances and banks scale by `xFactor`, elevations
    /// shift by `yFactor`, and the file's feet become metres. Malformed lines are refused.
    #[test]
    fn transects_are_read_as_epa_swmm_reads_them() {
        let rows = |t: &str| -> Vec<Vec<String>> {
            t.lines()
                .map(|l| l.split_whitespace().map(String::from).collect())
                .collect()
        };
        let t = read_transects(
            &rows(
                "NC 0.05 0 0.03\n\
                 X1 A 4 0 10 0 0 0 2 1\n\
                 GR 2 0 0 0 0 5 2 5\n\
                 NC 0 0.07 0\n\
                 X1 B 3 0 10 0 0 0 0 0\n\
                 GR 2 0 0 5 2 10",
            ),
            FT,
        )
        .expect("reads");
        // A: a 10 ft wide, 2 ft deep rectangle (stations doubled), the channel n everywhere
        // between its banks (0 to 20 ft after scaling).
        let a = &t["A"];
        assert!((a.depth() - 2.0 * FT).abs() < 1e-12);
        assert!((a.area(1.0 * FT) - 10.0 * FT * FT).abs() < 1e-12);
        assert!((a.roughness().expect("n") - 0.03).abs() < 1e-15);
        // B keeps A's left n and channel n, and takes 0.07 on the right.
        let b = &t["B"];
        assert!((b.roughness().expect("n") - 0.03).abs() < 1e-15);
        for bad in [
            "GR 1 0 0 5",
            "X1 A 4 0 10 0 0 0 0 0 0\nGR 1 0 0",
            "NC 0 0 0.03\nX1 A 2 10 0 0 0 0 0 0 0\nGR 1 0 0 5 1 10",
            "NC 0 0 0.03\nX1 A 2 0 10 0 0 0 0 0 0\nGR 1 5 0 0 1 10",
            "XX 1",
        ] {
            assert!(read_transects(&rows(bad), FT).is_err(), "{bad}");
        }
    }
}

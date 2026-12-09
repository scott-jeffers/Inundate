//! Input and output for Inundate.
//!
//! Stage 1a reads the Benchmark1D2D drainage `network.json` format (junctions, outfalls,
//! circular conduits, constant inflows), runs it, and writes results in Benchmark1D2D's
//! results contract (`schemas/v1/results.schema.json`): CSV with `t, element_id, element_type,
//! h, Q`, node depth and link depth and flow. Storages, outlets and pumps are Stage 1b and are
//! refused with a clear error, never ignored.

#![forbid(unsafe_code)]

use inundate_geom::{Circular, Prismatic, VolumeFn};
use inundate_hydraulics::newton::SolveError;
use inundate_hydraulics::section::{critical_depth, normal_depth};
use inundate_hydraulics::step::{Conduit, End, Network, State, StepOptions, stable_dt, step};
use serde::Deserialize;
use std::collections::HashMap;
use std::fmt::Write as _;

/// EPA SWMM's default minimum nodal surface area, 12.566 ft² (Rossman 2017), in m². Junctions
/// in `network.json` have no plan area of their own, so this is their shaft area.
pub const JUNCTION_AREA_M2: f64 = 12.566 * 0.3048 * 0.3048;

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawNetwork {
    units: Option<String>,
    #[serde(default)]
    junctions: Vec<RawJunction>,
    #[serde(default)]
    outfalls: Vec<RawOutfall>,
    #[serde(default)]
    conduits: Vec<RawConduit>,
    #[serde(default)]
    inflows: Vec<RawInflow>,
    #[serde(default)]
    storages: Vec<serde_json::Value>,
    #[serde(default)]
    outlets: Vec<serde_json::Value>,
    #[serde(default)]
    pumps: Vec<serde_json::Value>,
    duration_s: Option<f64>,
    report_step_s: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawJunction {
    id: String,
    invert: f64,
    #[allow(dead_code)]
    max_depth: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawOutfall {
    id: String,
    invert: f64,
    #[serde(rename = "type")]
    kind: String,
    stage: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawConduit {
    id: String,
    from: String,
    to: String,
    length: f64,
    #[serde(rename = "D")]
    d: f64,
    n: f64,
    #[serde(default)]
    in_offset: f64,
    #[serde(default)]
    out_offset: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawInflow {
    node: String,
    #[serde(rename = "Q")]
    q: f64,
}

/// How an outfall sets its level.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OutfallKind {
    /// Held at a fixed stage, m.
    Fixed(f64),
    /// Normal depth of the connecting conduit at its current flow.
    Normal,
    /// The lesser of normal and critical depth of the connecting conduit at its current flow.
    Free,
}

/// An outfall and the conduit that reaches it.
#[derive(Debug, Clone, PartialEq)]
pub struct Outfall {
    /// Element id.
    pub id: String,
    /// Invert, m.
    pub invert: f64,
    /// Rule for its level.
    pub kind: OutfallKind,
    /// Index of its conduit.
    pub conduit: usize,
    /// Whether the outfall is that conduit's `to` end (otherwise its `from` end).
    pub at_to_end: bool,
}

/// A runnable model built from `network.json`.
#[derive(Debug, Clone, PartialEq)]
pub struct Model {
    /// The hydraulic network.
    pub net: Network,
    /// Junction ids, in volume order.
    pub junction_ids: Vec<String>,
    /// Junction inverts, m.
    pub junction_inverts: Vec<f64>,
    /// Conduit ids, in link order.
    pub conduit_ids: Vec<String>,
    /// Outfalls.
    pub outfalls: Vec<Outfall>,
    /// Constant point inflow per junction, m³/s.
    pub sources: Vec<f64>,
    /// Simulation length from the file, s.
    pub duration_s: Option<f64>,
}

/// Errors reading or running a model.
#[derive(Debug)]
pub enum ModelError {
    /// The JSON could not be read or does not match the format.
    Parse(String),
    /// The network uses something Stage 1a does not support, or is inconsistent.
    Unsupported(String),
    /// A time step failed.
    Solve(SolveError),
}

impl std::fmt::Display for ModelError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Parse(s) => write!(f, "cannot read network: {s}"),
            Self::Unsupported(s) => write!(f, "unsupported network: {s}"),
            Self::Solve(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for ModelError {}

/// Builds a model from Benchmark1D2D `network.json` text.
///
/// # Errors
///
/// [`ModelError::Parse`] for malformed input, [`ModelError::Unsupported`] for elements Stage 1a
/// does not model (storages, outlets, pumps) or an inconsistent network.
pub fn parse_network(json: &str) -> Result<Model, ModelError> {
    let raw: RawNetwork =
        serde_json::from_str(json).map_err(|e| ModelError::Parse(e.to_string()))?;
    if let Some(u) = &raw.units
        && !u.starts_with("SI")
    {
        return Err(ModelError::Unsupported(format!(
            "units {u:?}: only SI is read in Stage 1a"
        )));
    }
    for (name, v) in [
        ("storages", &raw.storages),
        ("outlets", &raw.outlets),
        ("pumps", &raw.pumps),
    ] {
        if !v.is_empty() {
            return Err(ModelError::Unsupported(format!("{name} are Stage 1b")));
        }
    }
    let mut node_index: HashMap<&str, usize> = HashMap::new();
    for (i, j) in raw.junctions.iter().enumerate() {
        if node_index.insert(j.id.as_str(), i).is_some() {
            return Err(ModelError::Unsupported(format!(
                "duplicate junction {}",
                j.id
            )));
        }
    }
    let outfall_index: HashMap<&str, usize> = raw
        .outfalls
        .iter()
        .enumerate()
        .map(|(i, o)| (o.id.as_str(), i))
        .collect();
    let invert_of = |name: &str| -> Option<f64> {
        node_index
            .get(name)
            .map(|&i| raw.junctions[i].invert)
            .or_else(|| outfall_index.get(name).map(|&i| raw.outfalls[i].invert))
    };

    let mut conduits = Vec::new();
    let mut outfall_link: Vec<Option<(usize, bool)>> = vec![None; raw.outfalls.len()];
    for (j, c) in raw.conduits.iter().enumerate() {
        if !(c.length > 0.0 && c.d > 0.0 && c.n > 0.0) {
            return Err(ModelError::Unsupported(format!(
                "conduit {}: need positive length, D, n",
                c.id
            )));
        }
        let end = |name: &str| -> Result<End, ModelError> {
            if let Some(&i) = node_index.get(name) {
                Ok(End::Volume(i))
            } else if let Some(&o) = outfall_index.get(name) {
                Ok(End::Head(raw.outfalls[o].invert))
            } else {
                Err(ModelError::Unsupported(format!(
                    "conduit {} names unknown node {name}",
                    c.id
                )))
            }
        };
        let (from, to) = (end(&c.from)?, end(&c.to)?);
        if matches!((from, to), (End::Head(_), End::Head(_))) {
            return Err(ModelError::Unsupported(format!(
                "conduit {} joins two outfalls",
                c.id
            )));
        }
        for (name, at_to) in [(&c.from, false), (&c.to, true)] {
            if let Some(&o) = outfall_index.get(name.as_str()) {
                if outfall_link[o].is_some() {
                    return Err(ModelError::Unsupported(format!(
                        "outfall {name} has two conduits"
                    )));
                }
                outfall_link[o] = Some((j, at_to));
            }
        }
        let z_from = invert_of(&c.from).expect("checked above") + c.in_offset;
        let z_to = invert_of(&c.to).expect("checked above") + c.out_offset;
        conduits.push(Conduit {
            from,
            to,
            d: c.d,
            length: c.length,
            n: c.n,
            z_from,
            z_to,
        });
    }

    let mut outfalls = Vec::new();
    for (o, raw_o) in raw.outfalls.iter().enumerate() {
        let kind = match (raw_o.kind.as_str(), raw_o.stage) {
            ("FIXED", Some(s)) => OutfallKind::Fixed(s),
            ("FIXED", None) => {
                return Err(ModelError::Unsupported(format!(
                    "outfall {}: FIXED needs a stage",
                    raw_o.id
                )));
            }
            ("NORMAL", _) => OutfallKind::Normal,
            ("FREE", _) => OutfallKind::Free,
            (k, _) => return Err(ModelError::Unsupported(format!("outfall type {k}"))),
        };
        let (conduit, at_to_end) = outfall_link[o].ok_or_else(|| {
            ModelError::Unsupported(format!("outfall {} has no conduit", raw_o.id))
        })?;
        outfalls.push(Outfall {
            id: raw_o.id.clone(),
            invert: raw_o.invert,
            kind,
            conduit,
            at_to_end,
        });
    }

    // Junction volumes: the shaft plus half of each attached conduit (spec 3.1).
    let volumes = raw
        .junctions
        .iter()
        .enumerate()
        .map(|(i, jn)| {
            let mut parts = vec![VolumeFn::Prismatic(Prismatic::new(
                jn.invert,
                JUNCTION_AREA_M2,
            ))];
            for k in &conduits {
                if k.from == End::Volume(i) {
                    parts.push(VolumeFn::Circular(Circular::new(
                        k.z_from,
                        k.d,
                        0.5 * k.length,
                    )));
                }
                if k.to == End::Volume(i) {
                    parts.push(VolumeFn::Circular(Circular::new(
                        k.z_to,
                        k.d,
                        0.5 * k.length,
                    )));
                }
            }
            VolumeFn::Sum(parts)
        })
        .collect();

    let mut sources = vec![0.0; raw.junctions.len()];
    for f in &raw.inflows {
        let &i = node_index.get(f.node.as_str()).ok_or_else(|| {
            ModelError::Unsupported(format!("inflow at unknown junction {}", f.node))
        })?;
        sources[i] += f.q;
    }
    let _ = raw.report_step_s;
    Ok(Model {
        net: Network { volumes, conduits },
        junction_ids: raw.junctions.iter().map(|j| j.id.clone()).collect(),
        junction_inverts: raw.junctions.iter().map(|j| j.invert).collect(),
        conduit_ids: raw.conduits.iter().map(|c| c.id.clone()).collect(),
        outfalls,
        sources,
        duration_s: raw.duration_s,
    })
}

impl Model {
    /// A dry start: every junction level at its invert, no flow.
    #[must_use]
    pub fn dry_state(&self) -> State {
        State {
            eta: self.junction_inverts.clone(),
            q: vec![0.0; self.net.conduits.len()],
        }
    }

    /// Sets each outfall's level from the current flow in its conduit (explicit, lagged by
    /// one step; exact at steady state).
    pub fn update_outfalls(&mut self, state: &State, g: f64) {
        for o in &self.outfalls {
            let k = self.net.conduits[o.conduit];
            let q_out = if o.at_to_end {
                state.q[o.conduit]
            } else {
                -state.q[o.conduit]
            };
            let slope = if o.at_to_end {
                (k.z_from - k.z_to) / k.length
            } else {
                (k.z_to - k.z_from) / k.length
            };
            let head = match o.kind {
                OutfallKind::Fixed(s) => s,
                OutfallKind::Normal => o.invert + normal_depth(k.d, k.n, slope, q_out.max(0.0)),
                OutfallKind::Free => {
                    let q = q_out.max(0.0);
                    o.invert + normal_depth(k.d, k.n, slope, q).min(critical_depth(k.d, q, g))
                }
            };
            let c = &mut self.net.conduits[o.conduit];
            if o.at_to_end {
                c.to = End::Head(head);
            } else {
                c.from = End::Head(head);
            }
        }
    }

    /// Current level of each outfall, m.
    #[must_use]
    pub fn outfall_heads(&self) -> Vec<f64> {
        self.outfalls
            .iter()
            .map(|o| {
                let c = self.net.conduits[o.conduit];
                match if o.at_to_end { c.to } else { c.from } {
                    End::Head(h) => h,
                    End::Volume(_) => unreachable!("an outfall end is a head"),
                }
            })
            .collect()
    }
}

/// What [`simulate`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct RunSummary {
    /// Simulated time, s.
    pub time: f64,
    /// Steps taken.
    pub steps: usize,
    /// Steps shortened by the Courant limit.
    pub courant_limited: usize,
    /// Sum of absolute step mass errors, m³.
    pub mass_error: f64,
    /// Largest level change in the final step, m (a steadiness indicator).
    pub last_change: f64,
}

/// Runs `model` from `state` for `duration` seconds in steps of at most `dt_max`, shortened
/// to keep the advective Courant number at most `courant`. Outfall levels are updated before
/// each step.
///
/// # Errors
///
/// [`ModelError::Solve`] if a step fails; `state` then holds the last successful step.
pub fn simulate(
    model: &mut Model,
    state: &mut State,
    duration: f64,
    dt_max: f64,
    courant: f64,
    opts: &StepOptions,
) -> Result<RunSummary, ModelError> {
    let mut sum = RunSummary {
        time: 0.0,
        steps: 0,
        courant_limited: 0,
        mass_error: 0.0,
        last_change: 0.0,
    };
    while sum.time < duration {
        model.update_outfalls(state, opts.g);
        let limit = stable_dt(&model.net, state, opts, courant);
        let mut dt = dt_max.min(duration - sum.time);
        if limit < dt {
            dt = limit;
            sum.courant_limited += 1;
        }
        let before = state.eta.clone();
        let r = step(&model.net, state, &model.sources, dt, opts).map_err(ModelError::Solve)?;
        sum.mass_error += r.mass_error.abs();
        sum.last_change = state
            .eta
            .iter()
            .zip(&before)
            .fold(0.0, |m, (a, b)| m.max((a - b).abs()));
        sum.steps += 1;
        sum.time += dt;
    }
    model.update_outfalls(state, opts.g);
    Ok(sum)
}

/// Results in Benchmark1D2D's contract as CSV: one row per junction, outfall and conduit.
/// Node `h` is depth above the node's invert; a conduit's `h` is the mean of its end depths
/// (the depth its flow area uses, spec 3.1), capped at its diameter.
#[must_use]
pub fn results_csv(model: &Model, state: &State, t: f64) -> String {
    let mut s = String::from("t,element_id,element_type,h,Q\n");
    for (i, id) in model.junction_ids.iter().enumerate() {
        let _ = writeln!(
            s,
            "{t},{id},node,{:.12},",
            state.eta[i] - model.junction_inverts[i]
        );
    }
    for (o, head) in model.outfalls.iter().zip(model.outfall_heads()) {
        let _ = writeln!(s, "{t},{},node,{:.12},", o.id, head - o.invert);
    }
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    for (j, (id, k)) in model
        .conduit_ids
        .iter()
        .zip(&model.net.conduits)
        .enumerate()
    {
        let h = 0.5 * ((level(k.from) - k.z_from).max(0.0) + (level(k.to) - k.z_to).max(0.0));
        let _ = writeln!(s, "{t},{id},link,{:.12},{:.12}", h.min(k.d), state.q[j]);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    const TINY: &str = r#"{
      "units": "SI (m, m3/s)",
      "junctions": [{"id": "J0", "invert": 1.0, "max_depth": 5.0}],
      "outfalls": [{"id": "O", "invert": 0.9, "type": "FIXED", "stage": 1.5}],
      "conduits": [{"id": "C", "from": "J0", "to": "O", "length": 50.0, "D": 0.5, "n": 0.013}],
      "inflows": [{"node": "J0", "Q": 0.05}],
      "duration_s": 600
    }"#;

    #[test]
    fn parses_and_runs() {
        let mut m = parse_network(TINY).expect("parses");
        assert_eq!(m.junction_ids, ["J0"]);
        assert_eq!(m.outfalls[0].kind, OutfallKind::Fixed(1.5));
        let mut s = m.dry_state();
        let r = simulate(&mut m, &mut s, 600.0, 5.0, 0.9, &StepOptions::default()).expect("runs");
        assert!(r.mass_error < 1e-6);
        let csv = results_csv(&m, &s, 600.0);
        assert!(csv.starts_with("t,element_id,element_type,h,Q\n600,J0,node,"));
        assert_eq!(csv.lines().count(), 4);
    }

    #[test]
    fn refuses_stage_1b_elements_and_bad_input() {
        let with_pump = TINY.replace("\"duration_s\"", "\"pumps\": [{}], \"duration_s\"");
        assert!(matches!(
            parse_network(&with_pump),
            Err(ModelError::Unsupported(_))
        ));
        let unknown = TINY.replace("\"inflows\"", "\"widgets\": 1, \"inflows\"");
        assert!(matches!(parse_network(&unknown), Err(ModelError::Parse(_))));
        let bad_node = TINY.replace("\"to\": \"O\"", "\"to\": \"X\"");
        assert!(matches!(
            parse_network(&bad_node),
            Err(ModelError::Unsupported(_))
        ));
    }
}

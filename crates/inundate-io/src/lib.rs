//! Input and output for Inundate.
//!
//! Reads the Benchmark1D2D drainage `network.json` format: junctions, prismatic storage
//! units, outfalls, circular conduits, power-law outlets, head–flow pumps and constant
//! inflows. Runs it, and writes results in Benchmark1D2D's results contract
//! (`schemas/v1/results.schema.json`): CSV with `t, element_id, element_type, h, Q`. Anything
//! else in the file is an error, never ignored.

#![forbid(unsafe_code)]

pub mod controls;
pub mod coupled;
mod fixed;
pub mod hydrology;
pub mod inp;
pub use inundate_hydrology::mathexpr;
pub mod raster;
pub mod step_control;

use inundate_geom::{AreaCurve, Prismatic, Section, StorageVolume, VolumeFn};
use inundate_hydraulics::culvert::InletControl;
use inundate_hydraulics::newton::SolveError;
use inundate_hydraulics::section::{critical_depth, normal_depth};
use inundate_hydraulics::step::{
    Conduit, End, Friction, Losses, Network, Rating, State, StepOptions, Structure, StructureKind,
    Weir, conduit_depths, stable_dt, step,
};
use serde::Deserialize;
use std::collections::HashMap;
use std::fmt::Write as _;

/// The default maximum conduit segment length of the command line, m (spec 3.1, 12.2).
/// One link per long, steep conduit, with its area at the mean end depth, oscillates at
/// steady inflow and admits a second, surcharged steady state; segments of 150 m or less
/// removed both on EXTRAN Example 1 (`docs/results/stage1b-extran.md`).
pub const DEFAULT_MAX_SEGMENT_M: f64 = 150.0;

/// EPA SWMM's default minimum nodal surface area, 12.566 ft² (Rossman 2017), in m². Junctions
/// in `network.json` have no plan area of their own, so this is their shaft area.
pub const JUNCTION_AREA_M2: f64 = 12.566 * 0.3048 * 0.3048;

#[derive(Debug, Default, Deserialize)]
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
    storages: Vec<RawStorage>,
    #[serde(default)]
    outlets: Vec<RawOutlet>,
    /// EPA SWMM orifices, from the `.inp` reader (spec 6.1).
    #[serde(skip)]
    orifices: Vec<RawOrifice>,
    /// EPA SWMM weirs, from the `.inp` reader (spec 6.1).
    #[serde(skip)]
    weirs: Vec<RawWeir>,
    /// EPA SWMM outlets, from the `.inp` reader (spec 6.1).
    #[serde(skip)]
    ratings: Vec<RawRating>,
    /// EPA SWMM pumps, from the `.inp` reader (spec 6.1).
    #[serde(skip)]
    swmm_pumps: Vec<RawSwmmPump>,
    #[serde(default)]
    pumps: Vec<RawPump>,
    duration_s: Option<f64>,
    report_step_s: Option<f64>,
    /// Junction shaft area, m² (the `.inp` reader's `MIN_SURFAREA`); `JUNCTION_AREA_M2` if
    /// absent.
    #[serde(skip)]
    junction_area: Option<f64>,
    /// Longest conduit segment, m: longer conduits are split into equal segments joined by
    /// interior volumes (spec 3.1). `None` keeps one segment per conduit.
    #[serde(skip)]
    max_segment: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawJunction {
    id: String,
    invert: f64,
    #[allow(dead_code)]
    max_depth: Option<f64>,
    /// An interior point of a split conduit: no shaft of its own.
    #[serde(skip)]
    interior: bool,
    /// EPA SWMM ponding (`ALLOW_PONDING`, spec 8), set by the `.inp` reader: above this level,
    /// m, the junction's plan area is this area, m².
    #[serde(skip)]
    pond: Option<(f64, f64)>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawOutfall {
    id: String,
    invert: f64,
    #[serde(rename = "type")]
    kind: String,
    stage: Option<f64>,
    /// A flap gate on the link into the outfall: no flow back from it.
    #[serde(default)]
    gated: bool,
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
    /// Set by the `.inp` reader for non-circular sections; `D` is then the full depth.
    #[serde(skip)]
    section: Option<Section>,
    /// EPA SWMM's culvert code (spec 6.1), set by the `.inp` reader; 0 for none.
    #[serde(skip)]
    culvert: u32,
    /// EPA SWMM's local losses (`[LOSSES]`, spec 3.1), set by the `.inp` reader.
    #[serde(skip)]
    losses: Losses,
    /// A flap gate from EPA SWMM's `[LOSSES]`: no flow from `to` to `from` (spec 6.1).
    #[serde(skip)]
    flap_gate: bool,
    /// The full conduit's friction law (spec 3.3): Manning (the default), Hazen–Williams or
    /// Darcy–Weisbach.
    #[serde(default)]
    friction: RawFriction,
}

/// A conduit's friction law in a network file (spec 3.3).
#[derive(Debug, Clone, Copy, Default, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub(crate) enum RawFriction {
    #[default]
    Manning,
    /// `{"hazen_williams": {"C": 130}}`.
    HazenWilliams {
        #[serde(rename = "C")]
        c: f64,
    },
    /// `{"darcy_weisbach": {"roughness": 0.00015, "viscosity": 1e-6}}`, m and m²/s.
    DarcyWeisbach {
        roughness: f64,
        #[serde(default = "water_viscosity")]
        viscosity: f64,
    },
}

/// Kinematic viscosity of water, m²/s: EPA SWMM 5.2.4's `VISCOS`, 1.1 × 10⁻⁵ ft²/s
/// (forcmain.c).
pub(crate) fn water_viscosity() -> f64 {
    1.1e-5 * 0.3048 * 0.3048
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawStorage {
    id: String,
    invert: f64,
    #[allow(dead_code)]
    max_depth: Option<f64>,
    #[serde(default)]
    init_depth: f64,
    area: f64,
    /// Set by the `.inp` reader for a storage unit whose area varies with depth (spec 6.1);
    /// `area` is then unused.
    #[serde(skip)]
    curve: Option<AreaCurve>,
}

/// An EPA SWMM orifice (spec 6.1), in SI.
#[derive(Debug)]
struct RawOrifice {
    id: String,
    from: String,
    to: String,
    /// Crest height above the `from` node's invert, m (≥ 0).
    offset: f64,
    /// The opening: a circle or a closed rectangle.
    section: Section,
    /// `C_d √(2g)`, m^(1/2)/s.
    cd_root_2g: f64,
    /// `C_d`.
    cd: f64,
    /// A bottom orifice (otherwise a side orifice).
    bottom: bool,
    /// Time to open or close fully under a control rule, s (0 at once).
    rate: f64,
}

/// An EPA SWMM weir (spec 6.1), in SI.
#[derive(Debug)]
struct RawWeir {
    id: String,
    from: String,
    to: String,
    /// Crest height above the `from` node's invert, m (≥ 0).
    offset: f64,
    /// The law fully open; its crest is set when the model is built.
    weir: Weir,
    /// How its law changes when partly open.
    opening: WeirOpening,
}

/// How a weir's law changes when a control rule opens it partly (spec 6.2; EPA SWMM 5.2.4
/// `link.c`, `weir_getInflow` and `weir_getFlow`): its crest rises by `(1 − s) D` at setting
/// `s` and full height `D`, its crown stays, and its crest length is the cross-section's width
/// at the new crest.
#[derive(Debug, Clone, PartialEq)]
pub enum WeirOpening {
    /// A roadway weir, whose law EPA SWMM computes before it applies a setting
    /// (`weir_getInflow`): open at any setting above zero.
    Road,
    /// Transverse and side-flow weirs: a rectangle, so the length is unchanged.
    Rectangle,
    /// A trapezoidal weir: bottom width, m, and mean side slope (run over rise).
    Trapezoid {
        /// Bottom width, m.
        bottom: f64,
        /// Mean side slope.
        slope: f64,
    },
    /// A V-notch weir, which EPA SWMM computes as a trapezoidal weir when partly open: its
    /// mean side slope, and the central and end coefficients it then uses, in SI.
    VNotch {
        /// Mean side slope.
        slope: f64,
        /// Central coefficient `C_d` converted, as a transverse weir's.
        c1: f64,
        /// End coefficient `C_d2 · slope` converted.
        c2: f64,
    },
}

/// An EPA SWMM orifice or weir whose opening a control rule sets (spec 6.2): its law at any
/// setting from 0 (closed) to 1 (fully open).
#[derive(Debug, Clone, PartialEq)]
pub enum Gate {
    /// An orifice (EPA SWMM 5.2.4 `link.c`, `orifice_setSetting` and
    /// `orifice_getWeirCoeff`): at setting `s` its opening is `s D` high, with the area of the
    /// cross-section at that depth.
    Orifice {
        /// Crest level, m.
        crest: f64,
        /// The opening.
        section: Section,
        /// `C_d √(2g)`, m^(1/2)/s.
        cd_root_2g: f64,
        /// `C_d`.
        cd: f64,
        /// A bottom orifice.
        bottom: bool,
        /// Time to move the setting by 1, s (EPA SWMM's `orate`); 0 moves it at once.
        rate: f64,
    },
    /// A weir.
    Weir {
        /// The law fully open.
        full: Weir,
        /// How it changes when partly open.
        opening: WeirOpening,
    },
}

impl Gate {
    /// The structure's law at setting `s` in `[0, 1]`; [`StructureKind::Closed`] at 0.
    #[must_use]
    pub fn kind(&self, s: f64) -> StructureKind {
        if s <= 0.0 {
            return StructureKind::Closed;
        }
        match self {
            Self::Orifice {
                crest,
                section,
                cd_root_2g,
                cd,
                bottom,
                ..
            } => {
                let h = s * section.depth();
                // Area over perimeter of the opening (orifice_getWeirCoeff): EPA SWMM takes
                // h/4 for a circle at any opening.
                let a_over_p = match *section {
                    Section::Trapezoid { bottom: w, .. } => w * h / (2.0 * (w + h)),
                    _ => h / 4.0,
                };
                StructureKind::Orifice {
                    crest: *crest,
                    height: h,
                    c_orif: cd_root_2g * section.area(h),
                    h_crit: bottom.then(|| cd / 0.414 * a_over_p),
                }
            }
            Self::Weir { full, opening } => {
                if s >= 1.0 || *opening == WeirOpening::Road {
                    return StructureKind::Weir(*full);
                }
                let rise = (1.0 - s) * full.height;
                let w = Weir {
                    crest: full.crest + rise,
                    height: s * full.height,
                    ..*full
                };
                StructureKind::Weir(match *opening {
                    WeirOpening::Road | WeirOpening::Rectangle => w,
                    WeirOpening::Trapezoid { bottom, slope } => Weir {
                        length: bottom + 2.0 * slope * rise,
                        ..w
                    },
                    WeirOpening::VNotch { slope, c1, c2 } => Weir {
                        c1,
                        length: 2.0 * slope * rise,
                        c2,
                        ..w
                    },
                })
            }
        }
    }

    /// Time to move the setting by 1, s; 0 at once (only an orifice's can be longer).
    #[must_use]
    pub fn rate(&self) -> f64 {
        match self {
            Self::Orifice { rate, .. } => *rate,
            Self::Weir { .. } => 0.0,
        }
    }
}

/// An EPA SWMM pump curve (spec 6.1), in SI: `(x, Q)` points with `x` as named.
#[derive(Debug)]
enum SwmmPumpCurve {
    /// Types 3 and 5: head rise, linear between points; whether it is variable-speed (5).
    Head(Vec<(f64, f64)>, bool),
    /// Type 4: inlet depth, linear between points.
    Depth(Vec<(f64, f64)>),
    /// Type 2: inlet depth, in steps (EPA SWMM's `table_intervalLookup`).
    DepthSteps(Vec<(f64, f64)>),
    /// Type 1: inlet volume, in steps.
    VolumeSteps(Vec<(f64, f64)>),
}

/// An EPA SWMM pump (spec 6.1), in SI.
#[derive(Debug)]
struct RawSwmmPump {
    id: String,
    from: String,
    to: String,
    curve: SwmmPumpCurve,
    /// Initial status.
    on: bool,
    /// Startup and shutoff depths of the inlet, m; 0 for none.
    on_depth: f64,
    off_depth: f64,
}

/// A pump's startup and shutoff depths (EPA SWMM 5.2.4 `link.c`, `link_setTargetSetting`),
/// applied between steps by [`controls::Controls`] (spec 6.2): an idle pump starts when its
/// inlet is deeper than `on_depth`, a running one stops when it is shallower than
/// `off_depth`; 0 disables either.
#[derive(Debug, Clone, PartialEq)]
pub struct PumpSwitch {
    /// The pump's index in the network's structures.
    pub structure: usize,
    /// The inlet volume.
    pub inlet: usize,
    /// The inlet's invert, m.
    pub invert: f64,
    /// Startup depth, m.
    pub on_depth: f64,
    /// Shutoff depth, m.
    pub off_depth: f64,
}

/// Width of the ramp that replaces each step of an EPA SWMM step curve (types 1 and 2), m
/// (spec 6.1): the flow rises linearly to the next step over the last millimetre below it.
const PUMP_STEP_RAMP: f64 = 1e-3;

/// A step curve as a continuous table: EPA SWMM's `table_intervalLookup` gives `Q_i` for
/// `x_{i−1} ≤ x < x_i` and holds the last; each step is a ramp over the `PUMP_STEP_RAMP`
/// below it. A point between two equal flows is no step, and is dropped first: the lookup is
/// unchanged, and it may lie closer than the ramp to the next.
fn steps_to_ramps(pts: &[(f64, f64)]) -> Result<Vec<(f64, f64)>, String> {
    let pts: Vec<(f64, f64)> = pts
        .iter()
        .enumerate()
        .filter(|&(i, p)| pts.get(i + 1).is_none_or(|n| n.1 != p.1))
        .map(|(_, p)| *p)
        .collect();
    if pts.len() == 1 {
        return Ok(vec![pts[0]]);
    }
    if let Some(w) = pts.windows(2).find(|w| w[1].0 - w[0].0 <= PUMP_STEP_RAMP) {
        return Err(format!(
            "steps at {} and {} are closer than {PUMP_STEP_RAMP} m",
            w[0].0, w[1].0
        ));
    }
    Ok(pts
        .windows(2)
        .flat_map(|w| [(w[0].0 - PUMP_STEP_RAMP, w[0].1), (w[0].0, w[1].1)])
        .collect())
}

/// An EPA SWMM outlet (spec 6.1), in SI.
#[derive(Debug)]
struct RawRating {
    id: String,
    from: String,
    to: String,
    /// Crest height above the `from` node's invert, m (≥ 0).
    offset: f64,
    /// The law; its crest is set when the model is built.
    rating: Rating,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawOutlet {
    id: String,
    from: String,
    to: String,
    #[serde(default)]
    offset: f64,
    #[serde(rename = "C")]
    c: f64,
    exponent: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPump {
    id: String,
    from: String,
    to: String,
    /// `[head, flow]` points.
    curve: Vec<[f64; 2]>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawInflow {
    node: String,
    /// A constant inflow, m³/s.
    #[serde(rename = "Q")]
    q: Option<f64>,
    /// Or a hydrograph: `[t, Q]` points, linear between them, held at the ends.
    series: Option<Vec<[f64; 2]>>,
    /// What the hydrograph gives outside its time range. Not read from `network.json`, whose
    /// hydrographs are held at their ends; the `.inp` reader sets zero, as EPA SWMM does.
    #[serde(skip)]
    outside: Outside,
}

/// A node's hydrograph: the node, its `(t, Q)` points, and what it gives outside them.
pub type NodeHydrograph = (usize, Vec<(f64, f64)>, Outside);

/// What a hydrograph gives outside its time range.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Outside {
    /// Its first and last values (Benchmark1D2D's `network.json`).
    #[default]
    Hold,
    /// Zero (EPA SWMM's external inflows: `table_tseriesLookup` with `extend` FALSE).
    Zero,
    /// Not linear: each value held from its time to the next point's, and zero before the
    /// first point and from the last on (EPA SWMM's RDII interface file).
    Steps,
}

/// A conduit end this far above an outfall's invert or more is offset from it, m.
const OFFSET_TOL: f64 = 1e-9;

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
    /// Index of its link (conduits first, then structures, as in [`Network`]).
    pub link: usize,
    /// Whether that link is a conduit (otherwise a structure).
    pub via_conduit: bool,
    /// Whether the outfall is that link's `to` end (otherwise its `from` end).
    pub at_to_end: bool,
}

/// A runnable model built from `network.json`.
#[derive(Debug, Clone, PartialEq)]
pub struct Model {
    /// The hydraulic network.
    pub net: Network,
    /// Node ids (junctions, then storage units), in volume order.
    pub node_ids: Vec<String>,
    /// Node inverts, m.
    pub node_inverts: Vec<f64>,
    /// Initial node depths, m.
    pub node_init_depths: Vec<f64>,
    /// Link ids (conduits, then outlets, then pumps), in link order.
    pub link_ids: Vec<String>,
    /// Outfalls.
    pub outfalls: Vec<Outfall>,
    /// Constant point inflow per node, m³/s.
    pub sources: Vec<f64>,
    /// Hydrographs: a node, its `(t, Q)` points and what it gives outside them (added to
    /// `sources`).
    pub hydrographs: Vec<NodeHydrograph>,
    /// Simulation length from the file, s.
    pub duration_s: Option<f64>,
    /// EPA SWMM pumps' startup and shutoff depths, applied between steps.
    pub pump_switches: Vec<PumpSwitch>,
    /// EPA SWMM orifices and weirs, by structure index, with their laws at any setting
    /// (spec 6.2).
    pub gates: Vec<(usize, Gate)>,
    /// Each storage unit's own volume function and full depth, m, by volume index (`None` for
    /// junctions): what EPA SWMM's `VOLUME` premise reads (spec 6.2).
    pub storage_volumes: Vec<Option<(VolumeFn, f64)>>,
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
/// [`ModelError::Parse`] for malformed input or unknown fields, [`ModelError::Unsupported`]
/// for an inconsistent network or a value outside what is modelled.
pub fn parse_network(json: &str) -> Result<Model, ModelError> {
    parse_network_with(json, None)
}

/// As [`parse_network`], splitting conduits longer than `max_segment` (m) into equal
/// segments (spec 3.1).
///
/// # Errors
///
/// As [`parse_network`].
pub fn parse_network_with(json: &str, max_segment: Option<f64>) -> Result<Model, ModelError> {
    let mut raw: RawNetwork =
        serde_json::from_str(json).map_err(|e| ModelError::Parse(e.to_string()))?;
    raw.max_segment = max_segment;
    build_model(raw)
}

/// Marks the ids of interior volumes and extra segments made by splitting conduits; result
/// writers leave them out.
pub const SEGMENT_MARK: &str = "#seg";

/// Splits every conduit longer than `dx` into equal segments (spec 3.1). Interior points are
/// junctions without a shaft, at inverts interpolated along the conduit; the middle segment
/// keeps the conduit's id, the others and the interior points are marked with
/// [`SEGMENT_MARK`].
fn split_conduits(raw: &mut RawNetwork, dx: f64) -> Result<(), ModelError> {
    let mut invert: HashMap<String, f64> = HashMap::new();
    for j in &raw.junctions {
        invert.insert(j.id.clone(), j.invert);
    }
    for o in &raw.outfalls {
        invert.insert(o.id.clone(), o.invert);
    }
    for st in &raw.storages {
        invert.insert(st.id.clone(), st.invert);
    }
    let mut out = Vec::new();
    for c in raw.conduits.drain(..) {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = (c.length / dx).ceil().max(1.0) as usize;
        if n == 1 {
            out.push(c);
            continue;
        }
        let (Some(&zf), Some(&zt)) = (invert.get(&c.from), invert.get(&c.to)) else {
            return Err(ModelError::Unsupported(format!(
                "conduit {} names an unknown node",
                c.id
            )));
        };
        let (z0, z1) = (zf + c.in_offset, zt + c.out_offset);
        #[allow(clippy::cast_precision_loss)]
        let nf = n as f64;
        let point = |k: usize| format!("{}{SEGMENT_MARK}{k}", c.id);
        for k in 1..n {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / nf;
            raw.junctions.push(RawJunction {
                id: point(k),
                invert: z0 + f * (z1 - z0),
                max_depth: None,
                interior: true,
                pond: None,
            });
        }
        for k in 0..n {
            out.push(RawConduit {
                id: if k == n / 2 {
                    c.id.clone()
                } else {
                    format!("{}{SEGMENT_MARK}{k}", c.id)
                },
                from: if k == 0 { c.from.clone() } else { point(k) },
                to: if k + 1 == n {
                    c.to.clone()
                } else {
                    point(k + 1)
                },
                length: c.length / nf,
                d: c.d,
                n: c.n,
                in_offset: if k == 0 { c.in_offset } else { 0.0 },
                out_offset: if k + 1 == n { c.out_offset } else { 0.0 },
                section: c.section.clone(),
                // Inlet control acts at the culvert's inlet: its first segment.
                culvert: if k == 0 { c.culvert } else { 0 },
                // The entry loss at the first segment, the exit loss at the last, and the
                // average loss shared by length (spec 3.1).
                losses: Losses {
                    entry: if k == 0 { c.losses.entry } else { 0.0 },
                    exit: if k + 1 == n { c.losses.exit } else { 0.0 },
                    avg: c.losses.avg / nf,
                },
                // A flap gate at the conduit's outlet end: its last segment.
                flap_gate: c.flap_gate && k + 1 == n,
                friction: c.friction,
            });
        }
    }
    raw.conduits = out;
    Ok(())
}

fn build_model(mut raw: RawNetwork) -> Result<Model, ModelError> {
    let bad = |m: String| Err(ModelError::Unsupported(m));
    if let Some(dx) = raw.max_segment {
        if dx.is_nan() || dx <= 0.0 {
            return bad(format!("segment length {dx} must be positive"));
        }
        split_conduits(&mut raw, dx)?;
    }
    if let Some(u) = &raw.units
        && !u.starts_with("SI")
    {
        return bad(format!("units {u:?}: only SI is read"));
    }

    // Nodes: junctions, then storage units, in volume order.
    let mut node_ids: Vec<String> = Vec::new();
    let mut node_inverts = Vec::new();
    let mut node_init = Vec::new();
    // Each node's own volume: a junction's shaft, or a storage unit (spec 6.1).
    let mut node_own: Vec<Option<VolumeFn>> = Vec::new();
    for j in &raw.junctions {
        node_ids.push(j.id.clone());
        node_inverts.push(j.invert);
        node_init.push(0.0);
        node_own.push((!j.interior).then(|| {
            let shaft = raw.junction_area.unwrap_or(JUNCTION_AREA_M2);
            let own = VolumeFn::Prismatic(Prismatic::new(j.invert, shaft));
            match j.pond {
                // Above its full depth a ponded junction's plan area is its ponded area (EPA
                // SWMM 5.2.4 node.c, node_getPondedArea): the conduits are full there, so the
                // shaft is widened by the difference. A ponded area below the shaft's leaves it.
                Some((level, area)) if area > shaft => VolumeFn::Sum(
                    vec![
                        own,
                        VolumeFn::Prismatic(Prismatic::new(level, area - shaft)),
                    ]
                    .into(),
                ),
                _ => own,
            }
        }));
    }
    for st in &raw.storages {
        if !(st.invert.is_finite() && st.init_depth >= 0.0) {
            return bad(format!(
                "storage {}: need a finite invert and init_depth ≥ 0",
                st.id
            ));
        }
        let own = match &st.curve {
            Some(c) => {
                if let Err(e) = c.validate() {
                    return bad(format!("storage {}: {e}", st.id));
                }
                let Some(full) = st.max_depth.filter(|&d| d.is_finite() && d > 0.0) else {
                    return bad(format!("storage {}: need a maximum depth > 0", st.id));
                };
                VolumeFn::Storage(StorageVolume::new(st.invert, c.clone(), full))
            }
            None if st.area.is_finite() && st.area > 0.0 => {
                VolumeFn::Prismatic(Prismatic::new(st.invert, st.area))
            }
            None => return bad(format!("storage {}: need area > 0", st.id)),
        };
        node_ids.push(st.id.clone());
        node_inverts.push(st.invert);
        node_init.push(st.init_depth);
        node_own.push(Some(own));
    }
    let storage_volumes: Vec<Option<(VolumeFn, f64)>> = (0..node_ids.len())
        .map(|i| {
            let st = i
                .checked_sub(raw.junctions.len())
                .map(|k| &raw.storages[k])?;
            let own = node_own[i].clone()?;
            Some((own, st.max_depth.unwrap_or(f64::INFINITY)))
        })
        .collect();
    let mut node_index: HashMap<&str, usize> = HashMap::new();
    for (i, id) in node_ids.iter().enumerate() {
        if node_index.insert(id.as_str(), i).is_some() {
            return bad(format!("duplicate node {id}"));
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
            .map(|&i| node_inverts[i])
            .or_else(|| outfall_index.get(name).map(|&o| raw.outfalls[o].invert))
    };
    let end = |name: &str, link: &str| -> Result<End, ModelError> {
        if let Some(&i) = node_index.get(name) {
            Ok(End::Volume(i))
        } else if let Some(&o) = outfall_index.get(name) {
            Ok(End::Head(raw.outfalls[o].invert))
        } else {
            Err(ModelError::Unsupported(format!(
                "{link} names unknown node {name}"
            )))
        }
    };

    // Links: conduits, then outlets, then pumps.
    let mut link_ids = Vec::new();
    let mut link_ends: Vec<(String, String)> = Vec::new();
    let mut conduits = Vec::new();
    for c in &raw.conduits {
        let section = c.section.clone().unwrap_or(Section::circular(c.d));
        if !(c.length > 0.0 && section.is_valid() && c.n > 0.0) {
            return bad(format!(
                "conduit {}: need positive length, a valid section and n",
                c.id
            ));
        }
        let (from, to) = (end(&c.from, &c.id)?, end(&c.to, &c.id)?);
        let z_from = invert_of(&c.from).expect("checked by end()") + c.in_offset;
        let z_to = invert_of(&c.to).expect("checked by end()") + c.out_offset;
        let friction = match c.friction {
            RawFriction::Manning => Friction::Manning,
            RawFriction::HazenWilliams { c: hw } if hw > 0.0 && hw.is_finite() => {
                Friction::HazenWilliams { c: hw }
            }
            RawFriction::DarcyWeisbach {
                roughness,
                viscosity,
            } if roughness >= 0.0 && roughness.is_finite() && viscosity > 0.0 => {
                Friction::DarcyWeisbach {
                    roughness,
                    viscosity,
                }
            }
            _ => return bad(format!("conduit {}: invalid friction law", c.id)),
        };
        if friction != Friction::Manning && !matches!(section, Section::Circular { .. }) {
            return bad(format!(
                "conduit {}: Hazen–Williams and Darcy–Weisbach need a circular section",
                c.id
            ));
        }
        let inlet_control = InletControl::new(c.culvert, &section, (z_from - z_to) / c.length)
            .map_err(|e| ModelError::Unsupported(format!("conduit {}: {e}", c.id)))?;
        conduits.push(Conduit {
            from,
            to,
            section,
            length: c.length,
            n: c.n,
            z_from,
            z_to,
            flap_gate: c.flap_gate,
            closed: false,
            inlet_control,
            losses: c.losses,
            friction,
        });
        link_ids.push(c.id.clone());
        link_ends.push((c.from.clone(), c.to.clone()));
    }
    let mut structures = Vec::new();
    for o in &raw.outlets {
        let z_outlet = invert_of(&o.from).ok_or_else(|| {
            ModelError::Unsupported(format!("outlet {} names unknown node {}", o.id, o.from))
        })? + o.offset;
        let st = Structure {
            from: end(&o.from, &o.id)?,
            to: end(&o.to, &o.id)?,
            kind: StructureKind::Outlet {
                z_outlet,
                c: o.c,
                b: o.exponent,
            },
        };
        st.validate()
            .map_err(|e| ModelError::Unsupported(format!("outlet {}: {e}", o.id)))?;
        structures.push(st);
        link_ids.push(o.id.clone());
        link_ends.push((o.from.clone(), o.to.clone()));
    }
    let mut gates = Vec::new();
    for o in &raw.orifices {
        let (Some(z_from), Some(z_to)) = (invert_of(&o.from), invert_of(&o.to)) else {
            return bad(format!("orifice {} names an unknown node", o.id));
        };
        // EPA SWMM (link.c, link_validate) raises a crest below the downstream invert to it.
        let crest = (z_from + o.offset).max(z_to);
        let gate = Gate::Orifice {
            crest,
            section: o.section.clone(),
            cd_root_2g: o.cd_root_2g,
            cd: o.cd,
            bottom: o.bottom,
            rate: o.rate,
        };
        let st = Structure {
            from: end(&o.from, &o.id)?,
            to: end(&o.to, &o.id)?,
            kind: gate.kind(1.0),
        };
        st.validate()
            .map_err(|e| ModelError::Unsupported(format!("orifice {}: {e}", o.id)))?;
        gates.push((structures.len(), gate));
        structures.push(st);
        link_ids.push(o.id.clone());
        link_ends.push((o.from.clone(), o.to.clone()));
    }
    for w in &raw.weirs {
        let (Some(z_from), Some(z_to)) = (invert_of(&w.from), invert_of(&w.to)) else {
            return bad(format!("weir {} names an unknown node", w.id));
        };
        // EPA SWMM (link.c, link_validate) raises a crest below the downstream invert to it.
        let crest = (z_from + w.offset).max(z_to);
        let full = Weir { crest, ..w.weir };
        let st = Structure {
            from: end(&w.from, &w.id)?,
            to: end(&w.to, &w.id)?,
            kind: StructureKind::Weir(full),
        };
        st.validate()
            .map_err(|e| ModelError::Unsupported(format!("weir {}: {e}", w.id)))?;
        gates.push((
            structures.len(),
            Gate::Weir {
                full,
                opening: w.opening.clone(),
            },
        ));
        structures.push(st);
        link_ids.push(w.id.clone());
        link_ends.push((w.from.clone(), w.to.clone()));
    }
    for o in &raw.ratings {
        let (Some(z_from), Some(z_to)) = (invert_of(&o.from), invert_of(&o.to)) else {
            return bad(format!("outlet {} names an unknown node", o.id));
        };
        // EPA SWMM (link.c, link_validate) raises a crest below the downstream invert to it.
        let crest = (z_from + o.offset).max(z_to);
        let st = Structure {
            from: end(&o.from, &o.id)?,
            to: end(&o.to, &o.id)?,
            kind: StructureKind::Rating(Rating {
                crest,
                ..o.rating.clone()
            }),
        };
        st.validate()
            .map_err(|e| ModelError::Unsupported(format!("outlet {}: {e}", o.id)))?;
        structures.push(st);
        link_ids.push(o.id.clone());
        link_ends.push((o.from.clone(), o.to.clone()));
    }
    let mut pump_switches = Vec::new();
    for p in &raw.swmm_pumps {
        let unsupported = |m: String| ModelError::Unsupported(format!("pump {}: {m}", p.id));
        let Ok(End::Volume(i)) = end(&p.from, &p.id) else {
            return Err(unsupported(format!(
                "its inlet {} is not a junction or storage unit",
                p.from
            )));
        };
        let inlet = node_inverts[i];
        let kind = match &p.curve {
            SwmmPumpCurve::Head(c, variable_speed) => StructureKind::Pump {
                curve: c.clone(),
                inlet,
                setting: if p.on { 1.0 } else { 0.0 },
                variable_speed: *variable_speed,
            },
            SwmmPumpCurve::Depth(c) => StructureKind::DepthPump {
                inlet,
                curve: c.clone(),
                setting: if p.on { 1.0 } else { 0.0 },
            },
            SwmmPumpCurve::DepthSteps(c) => StructureKind::DepthPump {
                inlet,
                curve: steps_to_ramps(c).map_err(unsupported)?,
                setting: if p.on { 1.0 } else { 0.0 },
            },
            SwmmPumpCurve::VolumeSteps(c) => {
                // EPA SWMM looks up the storage unit's own volume; its depth for each step.
                let Some(own) = node_own[i].as_ref().filter(|_| i >= raw.junctions.len()) else {
                    return Err(unsupported(
                        "a volume curve (type 1) is read only from a storage unit".into(),
                    ));
                };
                let depth_of = |v: f64| -> f64 {
                    let (mut lo, mut hi) = (0.0, 1.0);
                    while own.volume(inlet + hi) < v {
                        hi *= 2.0;
                        if hi > 1e6 {
                            return f64::INFINITY;
                        }
                    }
                    for _ in 0..200 {
                        let mid = 0.5 * (lo + hi);
                        if own.volume(inlet + mid) < v {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    0.5 * (lo + hi)
                };
                let pts: Vec<(f64, f64)> = c.iter().map(|&(v, q)| (depth_of(v), q)).collect();
                StructureKind::DepthPump {
                    inlet,
                    curve: steps_to_ramps(&pts).map_err(unsupported)?,
                    setting: if p.on { 1.0 } else { 0.0 },
                }
            }
        };
        let st = Structure {
            from: End::Volume(i),
            to: end(&p.to, &p.id)?,
            kind,
        };
        st.validate().map_err(unsupported)?;
        if p.on_depth > 0.0 || p.off_depth > 0.0 {
            pump_switches.push(PumpSwitch {
                structure: structures.len(),
                inlet: i,
                invert: inlet,
                on_depth: p.on_depth,
                off_depth: p.off_depth,
            });
        }
        structures.push(st);
        link_ids.push(p.id.clone());
        link_ends.push((p.from.clone(), p.to.clone()));
    }
    for p in &raw.pumps {
        let mut curve: Vec<(f64, f64)> = p.curve.iter().map(|&[h, q]| (h, q)).collect();
        curve.sort_by(|a, b| a.0.total_cmp(&b.0));
        let from = end(&p.from, &p.id)?;
        // A pump draws from its inlet node down to the node's invert (spec 6.1).
        let inlet = match from {
            End::Volume(_) => invert_of(&p.from).expect("checked by end()"),
            End::Head(_) => f64::NEG_INFINITY,
        };
        let st = Structure {
            from,
            to: end(&p.to, &p.id)?,
            kind: StructureKind::Pump {
                curve,
                inlet,
                setting: 1.0,
                variable_speed: false,
            },
        };
        st.validate()
            .map_err(|e| ModelError::Unsupported(format!("pump {}: {e}", p.id)))?;
        structures.push(st);
        link_ids.push(p.id.clone());
        link_ends.push((p.from.clone(), p.to.clone()));
    }
    for (k, (f, t)) in link_ends.iter().enumerate() {
        if outfall_index.contains_key(f.as_str()) && outfall_index.contains_key(t.as_str()) {
            return bad(format!("link {} joins two outfalls", link_ids[k]));
        }
    }

    // Each outfall is reached by exactly one link.
    let mut outfalls = Vec::new();
    for (o, raw_o) in raw.outfalls.iter().enumerate() {
        let kind = match (raw_o.kind.as_str(), raw_o.stage) {
            ("FIXED", Some(s)) => OutfallKind::Fixed(s),
            ("FIXED", None) => return bad(format!("outfall {}: FIXED needs a stage", raw_o.id)),
            ("NORMAL", _) => OutfallKind::Normal,
            ("FREE", _) => OutfallKind::Free,
            (k, _) => return bad(format!("outfall type {k}")),
        };
        let hits: Vec<(usize, bool)> = link_ends
            .iter()
            .enumerate()
            .filter_map(|(k, (f, t))| {
                if *t == raw_o.id {
                    Some((k, true))
                } else if *f == raw_o.id {
                    Some((k, false))
                } else {
                    None
                }
            })
            .collect();
        let [(link, at_to_end)] = hits[..] else {
            return bad(format!(
                "outfall {} must be reached by exactly one link",
                raw_o.id
            ));
        };
        let _ = o;
        if raw_o.gated {
            if link < conduits.len() && at_to_end {
                conduits[link].flap_gate = true;
            } else if link < conduits.len() {
                return bad(format!(
                    "gated outfall {} must be the downstream (to) end of its conduit",
                    raw_o.id
                ));
            }
            // A structure is already one-way.
        }
        outfalls.push(Outfall {
            id: raw_o.id.clone(),
            invert: raw_o.invert,
            kind,
            link,
            via_conduit: link < conduits.len(),
            at_to_end,
        });
    }

    // Node volumes: the shaft or storage, plus half of each attached conduit (spec 3.1).
    let volumes = (0..node_ids.len())
        .map(|i| {
            let mut parts: Vec<VolumeFn> = node_own[i].iter().cloned().collect();
            for k in &conduits {
                if k.from == End::Volume(i) {
                    parts.push(k.section.volume_fn(k.z_from, 0.5 * k.length));
                }
                if k.to == End::Volume(i) {
                    parts.push(k.section.volume_fn(k.z_to, 0.5 * k.length));
                }
            }
            if parts.len() == 1 {
                parts.pop().expect("one part")
            } else {
                VolumeFn::Sum(parts.into())
            }
        })
        .collect();

    let mut sources = vec![0.0; node_ids.len()];
    let mut hydrographs = Vec::new();
    for f in &raw.inflows {
        let &i = node_index
            .get(f.node.as_str())
            .ok_or_else(|| ModelError::Unsupported(format!("inflow at unknown node {}", f.node)))?;
        match (f.q, &f.series) {
            (Some(q), None) => sources[i] += q,
            (None, Some(pts)) => {
                let pts: Vec<(f64, f64)> = pts.iter().map(|&[t, q]| (t, q)).collect();
                let ordered = pts.windows(2).all(|w| w[1].0 > w[0].0);
                if pts.is_empty() || !ordered || pts.iter().any(|p| !p.1.is_finite()) {
                    return bad(format!(
                        "inflow at {}: series needs points with increasing times",
                        f.node
                    ));
                }
                hydrographs.push((i, pts, f.outside));
            }
            _ => {
                return bad(format!(
                    "inflow at {}: give exactly one of Q and series",
                    f.node
                ));
            }
        }
    }
    let _ = raw.report_step_s;
    Ok(Model {
        net: Network {
            volumes,
            conduits,
            structures,
            faces: Vec::new(),
        },
        node_ids,
        node_inverts,
        node_init_depths: node_init,
        link_ids,
        outfalls,
        sources,
        hydrographs,
        duration_s: raw.duration_s,
        pump_switches,
        gates,
        storage_volumes,
    })
}

/// Mean of the piecewise-linear series `pts` (held constant beyond its ends) over
/// `[t0, t1]`, exactly: the integral of the line, divided by the interval. `pts` must be
/// non-empty with strictly increasing times, as every reader checks.
#[must_use]
pub fn series_mean(pts: &[(f64, f64)], t0: f64, t1: f64) -> f64 {
    // The breakpoint times increase, so the piece holding `t` and the breakpoints
    // inside [t0, t1] are found by binary search. This gives the same piece, and so the same
    // value, as a scan from the start.
    let at = |t: f64| {
        if t <= pts[0].0 {
            return pts[0].1;
        }
        // The first k ≥ 1 with t ≤ pts[k].0: the window (k − 1, k) a scan would stop at.
        let k = 1 + pts[1..].partition_point(|p| p.0 < t);
        if k < pts.len() {
            let (a, b) = (pts[k - 1], pts[k]);
            return a.1 + (b.1 - a.1) * (t - a.0) / (b.0 - a.0);
        }
        pts[pts.len() - 1].1
    };
    if t1 <= t0 {
        return at(t0);
    }
    // Integrate between consecutive breakpoints inside [t0, t1] by the trapezoid rule,
    // which is exact for a linear piece.
    let lo = pts.partition_point(|p| p.0 <= t0);
    let hi = pts.partition_point(|p| p.0 < t1);
    // The cuts t0, the breakpoints inside, t1, in order, without collecting them: this runs
    // for every hydrograph on every step. Summed from −0.0 in the same order as
    // `Iterator::sum`, so the mean is unchanged bit for bit.
    let cuts = std::iter::once(t0)
        .chain(pts[lo..hi.max(lo)].iter().map(|p| p.0))
        .chain(std::iter::once(t1));
    let mut area = -0.0;
    let mut prev: Option<f64> = None;
    for c in cuts {
        if let Some(a) = prev {
            area += 0.5 * (at(a) + at(c)) * (c - a);
        }
        prev = Some(c);
    }
    area / (t1 - t0)
}

/// Mean over `[t0, t1]` of the piecewise-linear series `pts`, taken as zero outside its time
/// range (EPA SWMM's external inflows), exactly. With `t1 ≤ t0`, the value at `t0`.
#[must_use]
pub fn series_mean_within(pts: &[(f64, f64)], t0: f64, t1: f64) -> f64 {
    let (first, last) = (pts[0].0, pts[pts.len() - 1].0);
    if t1 <= t0 {
        return if (first..=last).contains(&t0) {
            series_mean(pts, t0, t0)
        } else {
            0.0
        };
    }
    let (a, b) = (t0.max(first), t1.min(last));
    if b <= a {
        return 0.0;
    }
    series_mean(pts, a, b) * (b - a) / (t1 - t0)
}

/// Mean over `[t0, t1]` of the step function `pts` ([`Outside::Steps`]), exactly. With
/// `t1 ≤ t0`, the value at `t0`.
#[must_use]
pub fn steps_mean(pts: &[(f64, f64)], t0: f64, t1: f64) -> f64 {
    // The step holding t: the last point at or before it, if any but the last.
    let at = |t: f64| {
        let k = pts.partition_point(|p| p.0 <= t);
        if k == 0 || k == pts.len() {
            0.0
        } else {
            pts[k - 1].1
        }
    };
    if t1 <= t0 {
        return at(t0);
    }
    let lo = pts.partition_point(|p| p.0 <= t0);
    let hi = pts.partition_point(|p| p.0 < t1);
    let cuts = std::iter::once(t0)
        .chain(pts[lo..hi.max(lo)].iter().map(|p| p.0))
        .chain(std::iter::once(t1));
    let mut area = -0.0;
    let mut prev: Option<f64> = None;
    for c in cuts {
        if let Some(a) = prev {
            area += at(a) * (c - a);
        }
        prev = Some(c);
    }
    area / (t1 - t0)
}

impl Model {
    /// The initial state: each node at its invert plus its initial depth, no flow.
    #[must_use]
    pub fn initial_state(&self) -> State {
        State {
            eta: self
                .node_inverts
                .iter()
                .zip(&self.node_init_depths)
                .map(|(z, h)| z + h)
                .collect(),
            q: vec![0.0; self.net.links()],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        }
    }

    /// Sets each outfall's level (explicit, lagged by one step; exact at steady state). A
    /// fixed outfall holds its stage. A normal or free outfall reached by a conduit uses that
    /// conduit's normal depth (or the lesser of normal and critical) at its current flow,
    /// unless the conduit enters above the outfall's invert, as in EPA SWMM; then, and when
    /// reached by a structure, it sits at its invert (spec 6.1, 8).
    pub fn update_outfalls(&mut self, state: &State, g: f64) {
        for o in &self.outfalls {
            let head = match o.kind {
                OutfallKind::Fixed(s) => s,
                _ if !o.via_conduit => o.invert,
                kind => {
                    let k = &self.net.conduits[o.link];
                    let q_out = if o.at_to_end {
                        state.q[o.link]
                    } else {
                        -state.q[o.link]
                    };
                    let slope = if o.at_to_end {
                        (k.z_from - k.z_to) / k.length
                    } else {
                        (k.z_to - k.z_from) / k.length
                    };
                    // EPA SWMM (node.c, outfall_setOutletDepth): a conduit entering above
                    // the outfall's invert discharges freely, and the outfall sits at its
                    // invert.
                    let z_end = if o.at_to_end { k.z_to } else { k.z_from };
                    if z_end > o.invert + OFFSET_TOL {
                        o.invert
                    } else {
                        let q = q_out.max(0.0);
                        let yn = normal_depth(&k.section, k.n, slope, q);
                        o.invert
                            + if kind == OutfallKind::Free {
                                yn.min(critical_depth(&k.section, q, g))
                            } else {
                                yn
                            }
                    }
                }
            };
            let nc = self.net.conduits.len();
            let ends = if o.via_conduit {
                let c = &mut self.net.conduits[o.link];
                (&mut c.from, &mut c.to)
            } else {
                let s = &mut self.net.structures[o.link - nc];
                (&mut s.from, &mut s.to)
            };
            if o.at_to_end {
                *ends.1 = End::Head(head);
            } else {
                *ends.0 = End::Head(head);
            }
        }
    }

    /// Inflow per node averaged over `[t0, t1]`, m³/s: constant inflows plus the exact mean
    /// of each hydrograph over the interval.
    #[must_use]
    pub fn sources_over(&self, t0: f64, t1: f64) -> Vec<f64> {
        let mut s = self.sources.clone();
        for (i, pts, outside) in &self.hydrographs {
            s[*i] += match outside {
                Outside::Hold => series_mean(pts, t0, t1),
                Outside::Zero => series_mean_within(pts, t0, t1),
                Outside::Steps => steps_mean(pts, t0, t1),
            };
        }
        s
    }

    /// Current level of each outfall, m.
    #[must_use]
    pub fn outfall_heads(&self) -> Vec<f64> {
        let nc = self.net.conduits.len();
        self.outfalls
            .iter()
            .map(|o| {
                let (from, to) = if o.via_conduit {
                    let c = &self.net.conduits[o.link];
                    (c.from, c.to)
                } else {
                    let s = &self.net.structures[o.link - nc];
                    (s.from, s.to)
                };
                match if o.at_to_end { to } else { from } {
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
        let sources = model.sources_over(sum.time, sum.time + dt);
        let r = step(&model.net, state, &sources, dt, opts).map_err(ModelError::Solve)?;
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

/// Results in Benchmark1D2D's contract as CSV: one row per node (junctions, storage units,
/// outfalls) and per link (conduits, outlets, pumps). Node `h` is depth above the node's
/// invert, never negative (an empty node's level lies below its bed). A conduit's `h` is the
/// depth its flow area uses (spec 3.1, [`conduit_depths`]: its end depths, the upstream one
/// lowered at an entrance, weighted toward the upstream end by the Froude number), capped at
/// its diameter; a structure has no depth.
#[must_use]
pub fn results_csv(model: &Model, state: &State, t: f64, opts: &StepOptions) -> String {
    let mut s = String::from("t,element_id,element_type,h,Q\n");
    for (i, id) in model.node_ids.iter().enumerate() {
        if id.contains(SEGMENT_MARK) {
            continue;
        }
        let _ = writeln!(
            s,
            "{t},{id},node,{:.12},",
            (state.eta[i] - model.node_inverts[i]).max(0.0)
        );
    }
    for (o, head) in model.outfalls.iter().zip(model.outfall_heads()) {
        let _ = writeln!(s, "{t},{},node,{:.12},", o.id, (head - o.invert).max(0.0));
    }
    let depths = conduit_depths(&model.net, state, opts);
    let nc = model.net.conduits.len();
    for (j, id) in model.link_ids.iter().enumerate() {
        if id.contains(SEGMENT_MARK) {
            continue;
        }
        if j < nc {
            let k = &model.net.conduits[j];
            let h = depths[j].max(0.0);
            let _ = writeln!(
                s,
                "{t},{id},link,{:.12},{:.12}",
                h.min(k.section.depth()),
                state.q[j]
            );
        } else {
            let _ = writeln!(s, "{t},{id},link,,{:.12}", state.q[j]);
        }
    }
    s
}

/// A state as text, exactly: the time, then each vector of [`State`] by name, one value per
/// line as the hexadecimal bits of the `f64`. [`read_state`] reads it back bit for bit, so a
/// snapshot replays the same steps on any machine.
#[must_use]
pub fn write_state(t: f64, state: &State) -> String {
    let mut s = format!("inundate-state 1\nt {:016x}\n", t.to_bits());
    for (name, v) in [
        ("eta", &state.eta),
        ("q", &state.q),
        ("face_area", &state.face_area),
        ("conduit_area", &state.conduit_area),
    ] {
        let _ = writeln!(s, "{name} {}", v.len());
        for x in v {
            let _ = writeln!(s, "{:016x}", x.to_bits());
        }
    }
    s
}

/// Reads what [`write_state`] wrote: the time and the state.
///
/// # Errors
///
/// A message naming the first line that is not as `write_state` writes it.
pub fn read_state(text: &str) -> Result<(f64, State), String> {
    let mut lines = text.lines();
    if lines.next() != Some("inundate-state 1") {
        return Err("not an inundate state file (version 1)".into());
    }
    let bits = |l: Option<&str>| -> Result<f64, String> {
        let l = l.ok_or("state file ends early")?;
        u64::from_str_radix(l.trim(), 16)
            .map(f64::from_bits)
            .map_err(|e| format!("state value {l}: {e}"))
    };
    let t = bits(lines.next().and_then(|l| l.strip_prefix("t ")))?;
    let mut vecs: Vec<Vec<f64>> = Vec::new();
    for name in ["eta", "q", "face_area", "conduit_area"] {
        let head = lines.next().ok_or("state file ends early")?;
        let n: usize = head
            .strip_prefix(name)
            .and_then(|r| r.trim().parse().ok())
            .ok_or_else(|| format!("expected `{name} <count>`, found `{head}`"))?;
        vecs.push(
            (0..n)
                .map(|_| bits(lines.next()))
                .collect::<Result<_, _>>()?,
        );
    }
    let conduit_area = vecs.pop().unwrap_or_default();
    let face_area = vecs.pop().unwrap_or_default();
    let q = vecs.pop().unwrap_or_default();
    let eta = vecs.pop().unwrap_or_default();
    Ok((
        t,
        State {
            eta,
            q,
            face_area,
            conduit_area,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A point between two equal flows of a step curve is no step: dropping it leaves EPA
    /// SWMM's interval lookup unchanged, and lets a curve with such a point 0.1 mm from a
    /// step be read (Benchmark1D2D B-RTC-001's `U435_C_Pplu`).
    #[test]
    fn step_curves_drop_points_between_equal_flows() {
        let pts = [(0.0, 0.0), (1.4329, 0.0), (1.433, 0.284), (10.0, 0.284)];
        let r = steps_to_ramps(&pts).expect("reads");
        assert_eq!(r, vec![(1.4329 - PUMP_STEP_RAMP, 0.0), (1.4329, 0.284)]);
        assert!(steps_to_ramps(&[(0.0, 0.0), (1.4329, 0.1), (1.433, 0.284)]).is_err());
    }

    /// A step function's mean: each value over its step, zero outside.
    #[test]
    fn steps_mean_holds_each_value() {
        let pts = [(10.0, 2.0), (20.0, 0.0), (30.0, 4.0), (40.0, 0.0)];
        assert_eq!(steps_mean(&pts, 0.0, 10.0), 0.0);
        assert_eq!(steps_mean(&pts, 10.0, 20.0), 2.0);
        assert_eq!(steps_mean(&pts, 15.0, 35.0), (5.0 * 2.0 + 5.0 * 4.0) / 20.0);
        assert_eq!(steps_mean(&pts, 40.0, 50.0), 0.0);
        assert_eq!(steps_mean(&pts, 30.0, 30.0), 4.0);
        assert_eq!(steps_mean(&pts, 45.0, 45.0), 0.0);
        assert_eq!(
            steps_mean(&pts, 5.0, 45.0),
            (10.0 * 2.0 + 10.0 * 4.0) / 40.0
        );
    }

    /// `series_mean` by binary search gives, bit for bit, what the scan from the start gave,
    /// inside, at and beyond the breakpoints.
    #[test]
    fn series_mean_matches_the_scan() {
        fn scan(pts: &[(f64, f64)], t0: f64, t1: f64) -> f64 {
            let at = |t: f64| {
                if t <= pts[0].0 {
                    return pts[0].1;
                }
                for w in pts.windows(2) {
                    if t <= w[1].0 {
                        return w[0].1 + (w[1].1 - w[0].1) * (t - w[0].0) / (w[1].0 - w[0].0);
                    }
                }
                pts[pts.len() - 1].1
            };
            if t1 <= t0 {
                return at(t0);
            }
            let mut cuts: Vec<f64> = vec![t0];
            cuts.extend(pts.iter().map(|p| p.0).filter(|&t| t > t0 && t < t1));
            cuts.push(t1);
            let area: f64 = cuts
                .windows(2)
                .map(|w| 0.5 * (at(w[0]) + at(w[1])) * (w[1] - w[0]))
                .sum();
            area / (t1 - t0)
        }
        let pts = [
            (0.0, 0.3),
            (60.0, 1.7),
            (120.0, 0.0),
            (180.0, 2.5),
            (600.0, 0.1),
        ];
        let one = [(30.0, 4.0)];
        let times = [
            -5.0, 0.0, 0.7, 59.9, 60.0, 61.3, 120.0, 179.0, 180.0, 599.0, 600.0, 700.0,
        ];
        for p in [&pts[..], &one[..]] {
            for &a in &times {
                for &b in &times {
                    assert_eq!(
                        series_mean(p, a, b).to_bits(),
                        scan(p, a, b).to_bits(),
                        "{a} {b}"
                    );
                }
            }
        }
    }

    /// A state written by `write_state` reads back bit for bit, signed zeros, subnormals and
    /// infinities included, and a damaged file is refused.
    #[test]
    fn state_files_round_trip_exactly() {
        let state = State {
            eta: vec![1.0, -0.0, f64::MIN_POSITIVE / 2.0, 1e300],
            q: vec![0.1 + 0.2, f64::INFINITY],
            face_area: Vec::new(),
            conduit_area: vec![3.5],
        };
        let t = 23_400.000_000_1;
        let (t2, back) = read_state(&write_state(t, &state)).expect("reads back");
        assert_eq!(t.to_bits(), t2.to_bits());
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&back.eta), bits(&state.eta));
        assert_eq!(bits(&back.q), bits(&state.q));
        assert!(back.face_area.is_empty());
        assert_eq!(bits(&back.conduit_area), bits(&state.conduit_area));
        let text = write_state(t, &state);
        assert!(read_state(&text[..text.len() - 20]).is_err());
        assert!(read_state("something else").is_err());
    }

    /// An orifice's and a weir's law at a setting (spec 6.2): fully open as read, partly open
    /// as EPA SWMM's `orifice_setSetting` and `weir_getFlow` give it, closed at 0.
    #[test]
    fn gates_follow_their_setting() {
        let orifice = Gate::Orifice {
            crest: 1.0,
            section: Section::Circular { d: 2.0 },
            cd_root_2g: 0.6 * (2.0 * 9.81_f64).sqrt(),
            cd: 0.6,
            bottom: true,
            rate: 0.0,
        };
        let StructureKind::Orifice {
            height,
            c_orif,
            h_crit,
            ..
        } = orifice.kind(1.0)
        else {
            panic!("an orifice")
        };
        assert_eq!(height, 2.0);
        let full = 0.6 * std::f64::consts::PI * (2.0 * 9.81_f64).sqrt();
        assert!((c_orif - full).abs() < 1e-12);
        assert!((h_crit.expect("bottom") - 0.6 / 0.414 * 0.5).abs() < 1e-12);
        // Half open: half the circle's area, and EPA SWMM's h/4 for A/P.
        let StructureKind::Orifice {
            height,
            c_orif,
            h_crit,
            ..
        } = orifice.kind(0.5)
        else {
            panic!("an orifice")
        };
        assert_eq!(height, 1.0);
        assert!((c_orif - 0.5 * full).abs() < 1e-12);
        assert!((h_crit.expect("bottom") - 0.6 / 0.414 * 0.25).abs() < 1e-12);
        assert_eq!(orifice.kind(0.0), StructureKind::Closed);

        let v = Weir {
            crest: 10.0,
            height: 3.0,
            c1: 0.0,
            length: 0.0,
            end_con: 0.0,
            side_flow: false,
            villemonte: 2.5,
            c2: 1.2,
            surcharge: true,
            roadway: None,
        };
        let vnotch = Gate::Weir {
            full: v,
            opening: WeirOpening::VNotch {
                slope: 0.5,
                c1: 1.8,
                c2: 0.9,
            },
        };
        assert_eq!(vnotch.kind(1.0), StructureKind::Weir(v));
        // A third open: the crest rises by 2 m, where the notch is 2 m wide.
        let StructureKind::Weir(w) = vnotch.kind(1.0 / 3.0) else {
            panic!("a weir")
        };
        assert!((w.crest - 12.0).abs() < 1e-12 && (w.height - 1.0).abs() < 1e-12);
        assert!((w.length - 2.0).abs() < 1e-12);
        assert_eq!((w.c1, w.c2, w.villemonte), (1.8, 0.9, 2.5));
        let trapezoid = Gate::Weir {
            full: Weir {
                c1: 1.8,
                length: 2.0,
                villemonte: 1.5,
                ..v
            },
            opening: WeirOpening::Trapezoid {
                bottom: 2.0,
                slope: 0.5,
            },
        };
        let StructureKind::Weir(w) = trapezoid.kind(1.0 / 3.0) else {
            panic!("a weir")
        };
        assert!((w.length - 4.0).abs() < 1e-12);
        assert_eq!(trapezoid.kind(0.0), StructureKind::Closed);
    }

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
        assert_eq!(m.node_ids, ["J0"]);
        assert_eq!(m.outfalls[0].kind, OutfallKind::Fixed(1.5));
        let mut s = m.initial_state();
        let r = simulate(&mut m, &mut s, 600.0, 5.0, 0.9, &StepOptions::default()).expect("runs");
        assert!(r.mass_error < 1e-6);
        let csv = results_csv(&m, &s, 600.0, &StepOptions::default());
        assert!(csv.starts_with("t,element_id,element_type,h,Q\n600,J0,node,"));
        assert_eq!(csv.lines().count(), 4);
    }

    #[test]
    fn refuses_bad_input() {
        // A pump whose flow rises with head is refused; an incomplete pump does not parse.
        let rising = TINY.replace(
            "\"duration_s\"",
            "\"pumps\": [{\"id\": \"P\", \"from\": \"J0\", \"to\": \"J0\", \
             \"curve\": [[1.0, 0.1], [2.0, 0.2]]}], \"duration_s\"",
        );
        assert!(matches!(
            parse_network(&rising),
            Err(ModelError::Unsupported(_))
        ));
        let incomplete = TINY.replace("\"duration_s\"", "\"pumps\": [{}], \"duration_s\"");
        assert!(matches!(
            parse_network(&incomplete),
            Err(ModelError::Parse(_))
        ));
        // A second link into the same outfall is refused.
        let two_into_outfall = TINY.replace(
            "\"inflows\"",
            "\"outlets\": [{\"id\": \"W\", \"from\": \"J0\", \"to\": \"O\", \"C\": 1.0, \
             \"exponent\": 0.5}], \"inflows\"",
        );
        assert!(matches!(
            parse_network(&two_into_outfall),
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

//! Coupled 1D–2D models (spec 7): Benchmark1D2D `coupling.json`.
//!
//! The drainage network (`network`, the `network.json` format) and a Cartesian surface
//! (`surface`) are assembled into one [`Network`]: network nodes first, then surface cells,
//! then each manhole's exchange with the cell that holds it, then the surface's open-boundary
//! outflows. One Newton solve per step covers both, so the exchange is implicit and the
//! coupling cannot make or lose water (spec 7). Anything in the file that is not read is an
//! error, never ignored.

use super::{ModelError, RawNetwork, build_model};
use crate::inp::Span;
use inundate_hydraulics::explicit::{ExplicitOptions, ExplicitReport, ExplicitSurface};
use inundate_hydraulics::step::{
    End, Network, SolverWork, State, StepOptions, Structure, StructureKind, stable_dt, step,
};
use inundate_mesh::{Grid, build_with_n};
use serde::Deserialize;
use std::fmt::Write as _;

use crate::fixed::push_fixed12;

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawCoupling {
    surface: RawSurface,
    /// The unit-width discharge that sets the case's normal depth. Informational: the open
    /// boundary uses the Manning rating of the outflow, which settles at that depth by itself.
    #[allow(dead_code)]
    normal_depth_q: Option<f64>,
    #[serde(default)]
    manholes: Vec<RawManhole>,
    /// Spread each manhole's exchange over the cells under its opening, a disc of its area at
    /// its point, each cell taking the share of the disc it holds (spec 7). Off by default:
    /// each manhole exchanges with the one cell that holds its point.
    #[serde(default)]
    inlet_footprint: bool,
    /// The drainage network; absent for a surface-only model.
    network: Option<RawNetwork>,
    /// The drainage network from an EPA SWMM file instead, relative to the coupling file
    /// (spec 7, surfaces from terrain).
    network_inp: Option<String>,
    /// Outflow points: each drains the cell holding it as sheet flow (spec 7).
    #[serde(default)]
    outflows: Vec<RawOutflow>,
    /// Rain on the surface (spec 7): each gage's intensity, spread over the cells by a grid of
    /// weights.
    #[serde(default)]
    rain: Vec<RawRain>,
    /// Outfalls of `network_inp` that discharge onto the surface (spec 7): the outfall's link
    /// ends in the cell holding the point instead of at a boundary level.
    #[serde(default)]
    surface_outfalls: Vec<RawSurfaceOutfall>,
    duration_s: f64,
    output_interval_s: f64,
    /// Gravitational acceleration, m/s² (default: standard gravity).
    g: Option<f64>,
}

/// A rain gage over the surface (spec 7).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawRain {
    /// `[t (s), intensity (m/s)]`: each intensity held from its time to the next; none before
    /// the first time or from the last (whose value is not used).
    series: Vec<[f64; 2]>,
    /// An ESRI ASCII grid, aligned with the cells, of the share of each cell's plan area the
    /// gage's rain falls on (0 to 1).
    weights: String,
}

/// An outfall that discharges onto the surface (spec 7).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSurfaceOutfall {
    id: String,
    x: f64,
    y: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSurface {
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    cell_size: f64,
    /// Subgrid pixels per cell side (default 1).
    sub: Option<usize>,
    manning_n: RawManning,
    bed: RawBed,
    boundaries: RawBoundaries,
    #[allow(dead_code)]
    open_boundary: Option<bool>,
    /// Initial water level over the whole surface, m (dry if absent).
    initial_level: Option<f64>,
    /// Initial depth above every cell's bed, m (instead of a level).
    initial_depth: Option<f64>,
    /// Initial level varying along x: `[x, level]` points, linear between, held beyond (a
    /// dam break is two points a hair apart).
    initial_level_x: Option<Vec<[f64; 2]>>,
    /// Initial unit discharge `[q_x, q_y]` on every face, m²/s.
    initial_unit_discharge: Option<[f64; 2]>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, tag = "type", rename_all = "snake_case")]
enum RawBed {
    /// Level everywhere.
    Flat { z: f64 },
    /// A plane through `z0` at `(x0, y0)`, falling by `slope_x` in +x and `slope_y` in +y.
    Plane {
        z0: f64,
        #[serde(default)]
        slope_x: f64,
        #[serde(default)]
        slope_y: f64,
    },
    /// A cone rising from `z_apex` at `apex` by `slope` per metre of distance.
    Cone {
        apex: [f64; 2],
        z_apex: f64,
        slope: f64,
    },
    /// A bed that varies along x only: `[x, z]` points, linear between them, held beyond.
    ProfileX { points: Vec<[f64; 2]> },
    /// An ESRI ASCII grid, in metres, whose pixels are the subgrid's (spec 7).
    AsciiGrid { path: String },
}

/// Manning's n: one value, or an ESRI ASCII grid of one value per cell (spec 7).
#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum RawManning {
    Value(f64),
    Grid { ascii_grid: String },
}

/// An outflow point (spec 7): sheet flow `Q = w h^(5/3) √S / n` out of the cell holding it.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawOutflow {
    x: f64,
    y: f64,
    width: f64,
    slope: f64,
}

/// A bed level function built from [`RawBed`].
enum Bed {
    Flat(f64),
    Plane {
        z0: f64,
        sx: f64,
        sy: f64,
        x0: f64,
        y0: f64,
    },
    Cone {
        z: f64,
        ax: f64,
        ay: f64,
        s: f64,
    },
    ProfileX(Vec<(f64, f64)>),
    Raster(super::raster::AsciiGrid),
}

impl Bed {
    fn at(&self, x: f64, y: f64) -> f64 {
        match self {
            Self::Flat(z) => *z,
            Self::Plane { z0, sx, sy, x0, y0 } => z0 - sx * (x - x0) - sy * (y - y0),
            Self::Cone { z, ax, ay, s } => z + s * (x - ax).hypot(y - ay),
            Self::ProfileX(p) => {
                if x <= p[0].0 {
                    return p[0].1;
                }
                for w in p.windows(2) {
                    if x <= w[1].0 {
                        return w[0].1 + (w[1].1 - w[0].1) * (x - w[0].0) / (w[1].0 - w[0].0);
                    }
                }
                p[p.len() - 1].1
            }
            Self::Raster(g) => g.at(x, y).unwrap_or(f64::NAN),
        }
    }
}

/// An edge condition: a name (`wall`, `normal_depth`) or a typed object.
#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum RawBoundary {
    Name(String),
    Spec(RawBoundarySpec),
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawBoundarySpec {
    /// `unit_inflow` (needs `q`), `level` (needs `level`, or `series` for a level that
    /// varies in time), `depth` (needs `depth`), `free` (a transmissive edge: the level
    /// beyond is the edge cell's own), `supercritical_inflow` (needs `q` and `depth`) or
    /// `inflow` (needs `series`, optionally `span`).
    #[serde(rename = "type")]
    kind: String,
    /// Total inflow hydrograph `[t (s), Q (m³/s)]` (`inflow`), or the level held at the edge
    /// `[t (s), level (m)]` (`level`); linear between points, held beyond.
    series: Option<Vec<[f64; 2]>>,
    /// The stretch of the edge the inflow enters through, `[from, to]` along the edge (m);
    /// the whole edge if absent. Cells whose centres lie inside share the inflow equally.
    span: Option<[f64; 2]>,
    /// Unit discharge into the domain, m²/s.
    q: Option<f64>,
    /// Water level held at the edge, m.
    level: Option<f64>,
    /// Depth held at the edge, above the bed there, m.
    depth: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawBoundaries {
    left: RawBoundary,
    right: RawBoundary,
    top: RawBoundary,
    bottom: RawBoundary,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawManhole {
    id: String,
    x: f64,
    y: f64,
    crest: f64,
    perimeter: f64,
    area: f64,
    /// Weir coefficient; absent or null for the orifice alone (spec 7).
    #[serde(default)]
    cw: Option<f64>,
    co: f64,
    /// Capture curve `[head over the rim (m), flow (m³/s)]` from `[0, 0]`: the inlet's flow
    /// into the manhole in place of the weir (spec 7); absent for the weir or orifice law.
    #[serde(default)]
    capture: Option<Vec<[f64; 2]>>,
    /// Radius (m) of the disc of cells the capture curve's links spread over, centred on the
    /// manhole, in place of its opening (spec 7); needs `capture`.
    #[serde(default)]
    capture_radius: Option<f64>,
}

/// An edge inflow into one cell: the cell, its share of the hydrograph, and the hydrograph
/// `(t, Q)` points.
pub type CellHydrograph = (usize, f64, Vec<(f64, f64)>);

/// Rain on the surface from one gage: each cell it falls on with that area (m²), and its
/// intensity `(t, m/s)` as a step function.
pub type CellRain = (Vec<(usize, f64)>, Vec<(f64, f64)>);

/// A coupled model: a drainage [`super::Model`] whose network also holds the surface.
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledModel {
    /// The drainage model; its `net` holds the nodes, then the surface cells.
    pub model: super::Model,
    /// Number of drainage nodes (the first volumes).
    pub nodes: usize,
    /// The surface grid.
    pub grid: Grid,
    /// Bed level of each cell, m.
    pub cell_bed: Vec<f64>,
    /// Each manhole: its id and the indices of its exchange links, one per cell it exchanges
    /// with (one cell unless its opening is spread over several, spec 7).
    pub exchanges: Vec<(String, Vec<usize>)>,
    /// Link indices of the open-boundary outflows: outflow points, then normal-depth edges.
    pub boundary_links: Vec<usize>,
    /// Point inflow per volume, m³/s (nodes, then cells).
    pub sources: Vec<f64>,
    /// Edge inflow hydrographs: a cell, its share of the hydrograph, and the hydrograph
    /// `(t, Q)`.
    pub cell_hydrographs: Vec<CellHydrograph>,
    /// Rain on the surface: for each gage, the cells it falls on with the area it falls on
    /// (m²), and its intensity `(t, m/s)` as a step function.
    pub rain: Vec<CellRain>,
    /// Level and depth boundaries and free edges (spec 7): each a face to a fixed head, set
    /// before every step.
    pub edge_levels: Vec<EdgeLevel>,
    /// Control rules and pump switches of a network read from an EPA SWMM file (spec 6.2).
    pub controls: Option<super::controls::Controls>,
    /// Initial water level on the surface, m (dry if `None`).
    pub initial_level: Option<f64>,
    /// Initial depth above each cell's bed, m.
    pub initial_depth: Option<f64>,
    /// Initial level of each cell, m (from a profile along x).
    pub initial_cell_level: Option<Vec<f64>>,
    /// Initial flow on each surface face (mesh faces, then boundary faces), m³/s.
    pub initial_face_q: Vec<f64>,
    /// Gravitational acceleration, m/s².
    pub g: f64,
    /// Simulation length, s.
    pub duration_s: f64,
    /// Output interval, s.
    pub output_interval_s: f64,
    /// Advance the surface explicitly with local time steps instead of in the implicit step
    /// (spec 4.5, `docs/design/explicit-surface.md`). `None` (the default): the implicit,
    /// monolithic coupling of spec 7.
    pub explicit_surface: Option<ExplicitOptions>,
}

/// Builds a coupled model from Benchmark1D2D `coupling.json` text.
///
/// # Errors
///
/// [`ModelError::Parse`] for malformed input or unknown fields, [`ModelError::Unsupported`]
/// for anything outside what is modelled.
#[allow(clippy::too_many_lines)]
pub fn parse_coupling(json: &str) -> Result<CoupledModel, ModelError> {
    parse_coupling_in(json, std::path::Path::new("."))
}

/// As [`parse_coupling`], with the files it names relative to `base`.
///
/// # Errors
///
/// As [`parse_coupling`], and [`ModelError::Parse`] for a file that cannot be read.
#[allow(clippy::too_many_lines)]
pub fn parse_coupling_in(json: &str, base: &std::path::Path) -> Result<CoupledModel, ModelError> {
    let raw: RawCoupling =
        serde_json::from_str(json).map_err(|e| ModelError::Parse(e.to_string()))?;
    let bad = |m: String| Err(ModelError::Unsupported(m));
    let read = |path: &str| {
        std::fs::read_to_string(base.join(path))
            .map_err(|e| ModelError::Parse(format!("{path}: {e}")))
    };
    let mut controls = None;
    let mut model = match &raw.network_inp {
        None => build_model(raw.network.unwrap_or_default())?,
        Some(path) => {
            if raw.network.is_some() {
                return bad("give network or network_inp, not both".into());
            }
            let full = base.join(path);
            let im = super::inp::parse_inp_in(
                &read(path)?,
                Some(super::DEFAULT_MAX_SEGMENT_M),
                full.parent(),
            )?;
            if !im.controls.is_empty() {
                controls = Some(im.controls);
            }
            im.model
        }
    };
    let nodes = model.node_ids.len();
    let sf = &raw.surface;
    let dx = sf.cell_size;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (nx, ny) = (
        ((sf.x1 - sf.x0) / dx).round() as usize,
        ((sf.y1 - sf.y0) / dx).round() as usize,
    );
    #[allow(clippy::cast_precision_loss)]
    let fits = (sf.x0 + nx as f64 * dx - sf.x1).abs() < 1e-9 * dx
        && (sf.y0 + ny as f64 * dx - sf.y1).abs() < 1e-9 * dx;
    let sub = sf.sub.unwrap_or(1);
    let n_ok = match sf.manning_n {
        RawManning::Value(n) => n >= 0.0,
        RawManning::Grid { .. } => true,
    };
    if !(dx > 0.0 && nx > 1 && ny >= 1 && fits && n_ok && sub >= 1) {
        return bad(
            "surface: need a positive cell size that divides the extent, ≥ 2 cells \
                    along x, and Manning's n ≥ 0"
                .into(),
        );
    }
    let (x0, y0) = (sf.x0, sf.y0);
    // Slopes towards each edge, for a normal-depth boundary (zero unless a plane).
    let (slope_x, slope_y) = match sf.bed {
        RawBed::Plane {
            slope_x, slope_y, ..
        } => (slope_x, slope_y),
        _ => (0.0, 0.0),
    };
    let bed_fn = match &sf.bed {
        RawBed::Flat { z } => Bed::Flat(*z),
        RawBed::Plane {
            z0,
            slope_x,
            slope_y,
        } => Bed::Plane {
            z0: *z0,
            sx: *slope_x,
            sy: *slope_y,
            x0,
            y0,
        },
        RawBed::Cone {
            apex,
            z_apex,
            slope,
        } => Bed::Cone {
            z: *z_apex,
            ax: apex[0],
            ay: apex[1],
            s: *slope,
        },
        RawBed::ProfileX { points } => {
            let p: Vec<(f64, f64)> = points.iter().map(|&[x, z]| (x, z)).collect();
            if p.is_empty()
                || !p.windows(2).all(|w| w[1].0 > w[0].0)
                || p.iter().any(|q| !q.1.is_finite())
            {
                return bad("bed profile_x needs finite points with increasing x".into());
            }
            Bed::ProfileX(p)
        }
        RawBed::AsciiGrid { path } => {
            let g = super::raster::AsciiGrid::parse(&read(path)?)?;
            #[allow(clippy::cast_precision_loss)]
            let pixel = dx / sub as f64;
            let aligned = |a: f64| {
                let k = a / pixel;
                (k - k.round()).abs() < 1e-6
            };
            if (g.cellsize - pixel).abs() > 1e-9 * pixel
                || !aligned(sf.x0 - g.x0)
                || !aligned(sf.y0 - g.y0)
            {
                return bad(format!(
                    "bed grid {path}: its pixels ({} m) must be the subgrid's ({pixel} m: the \
                     cell size over sub) and align with the cells",
                    g.cellsize
                ));
            }
            Bed::Raster(g)
        }
    };
    let bed = |x: f64, y: f64| bed_fn.at(x, y);
    let grid = Grid {
        x0,
        y0,
        dx,
        nx,
        ny,
        sub,
    };
    if let Bed::Raster(_) = bed_fn {
        // Every pixel needs a bed: the grid must cover the surface, with data throughout.
        #[allow(clippy::cast_precision_loss)]
        let s = dx / sub as f64;
        #[allow(clippy::cast_precision_loss)]
        for q in 0..ny * sub {
            for p in 0..nx * sub {
                let (x, y) = (x0 + (p as f64 + 0.5) * s, y0 + (q as f64 + 0.5) * s);
                if !bed(x, y).is_finite() {
                    return bad(format!("bed grid: no data at ({x}, {y})"));
                }
            }
        }
    }
    // Manning's n per cell.
    let n_grid = match &sf.manning_n {
        RawManning::Value(_) => None,
        RawManning::Grid { ascii_grid } => {
            let g = super::raster::AsciiGrid::parse(&read(ascii_grid)?)?;
            let mut v = vec![0.0; nx * ny];
            for j in 0..ny {
                for i in 0..nx {
                    let (x, y) = grid.centre(i, j);
                    match g.at(x, y) {
                        Some(n)
                            if n > 0.0 && n.is_finite() && (g.cellsize - dx).abs() <= 1e-9 * dx =>
                        {
                            v[grid.cell(i, j)] = n;
                        }
                        _ => {
                            return bad(format!(
                                "Manning's n grid {ascii_grid}: needs a positive value per cell, \
                                 with pixels the size of the cells, at ({x}, {y})"
                            ));
                        }
                    }
                }
            }
            Some(v)
        }
    };
    let n_of = |i: usize, j: usize| match (&n_grid, &sf.manning_n) {
        (Some(v), _) => v[grid.cell(i, j)],
        (None, RawManning::Value(n)) => *n,
        (None, RawManning::Grid { .. }) => unreachable!("read above"),
    };
    let surface = build_with_n(&grid, bed, n_of);
    let cell_bed: Vec<f64> = surface.volumes.iter().map(|v| v.bottom()).collect();

    // Combine: nodes, then cells. Surface faces join cells, offset by the node count.
    let off = |e: End| match e {
        End::Volume(i) => End::Volume(i + nodes),
        h @ End::Head(_) => h,
    };
    let net: &mut Network = &mut model.net;
    net.volumes.extend(surface.volumes);
    let nf0 = net.faces.len();
    net.faces.extend(surface.faces.into_iter().map(|mut f| {
        f.from = off(f.from);
        f.to = off(f.to);
        f.prev = f.prev.map(|p| p + nf0);
        f.next = f.next.map(|q| q + nf0);
        f
    }));

    let g = raw.g.unwrap_or(StepOptions::default().g);
    if !(g.is_finite() && g > 0.0) {
        return bad(format!("g = {g} must be positive"));
    }
    // Manholes: two-way exchange from the node of the same id to the cell holding (x, y).
    let root2g = (2.0 * g).sqrt();
    let mut exchanges = Vec::new();
    for m in &raw.manholes {
        let Some(node) = model.node_ids.iter().position(|id| *id == m.id) else {
            return bad(format!("manhole {} is not a network node", m.id));
        };
        let inside = m.x >= sf.x0 && m.x < sf.x1 && m.y >= sf.y0 && m.y < sf.y1;
        if !(inside
            && m.perimeter > 0.0
            && m.area > 0.0
            && m.cw.is_none_or(|c| c > 0.0 && c.is_finite())
            && m.co > 0.0)
        {
            return bad(format!(
                "manhole {}: need a point on the surface and positive perimeter, area, cw, co",
                m.id
            ));
        }
        // The cells it exchanges with and each one's share of its opening: the cell holding
        // its point, or with `inlet_footprint` the cells under its opening (spec 7).
        if let Some(r) = m.capture_radius
            && (m.capture.is_none() || !(r.is_finite() && r > 0.0))
        {
            return Err(ModelError::Unsupported(format!(
                "manhole {}: capture_radius needs a capture curve and a positive radius",
                m.id
            )));
        }
        let shares = if let Some(r) = m.capture_radius {
            footprint_shares(
                m.x,
                m.y,
                std::f64::consts::PI * r * r,
                sf.x0,
                sf.y0,
                dx,
                grid.nx,
                grid.ny,
            )
        } else if raw.inlet_footprint {
            footprint_shares(m.x, m.y, m.area, sf.x0, sf.y0, dx, grid.nx, grid.ny)
        } else {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let (i, j) = (
                ((m.x - sf.x0) / dx).floor() as usize,
                ((m.y - sf.y0) / dx).floor() as usize,
            );
            vec![((i, j), 1.0)]
        };
        let mut links = Vec::new();
        for ((i, j), share) in shares {
            // Water enters the manhole only if there is water on the surface: the crest is
            // never below the cell's bed (spec 7).
            let cell = grid.cell(i, j);
            let st = Structure {
                from: End::Volume(node),
                to: End::Volume(nodes + cell),
                kind: StructureKind::Exchange {
                    crest: m.crest.max(cell_bed[cell]),
                    // Without a weir coefficient the orifice alone sets the flow (spec 7).
                    weir: m
                        .cw
                        .map_or(f64::INFINITY, |c| c * share * m.perimeter * root2g),
                    orifice: m.co * share * m.area * root2g,
                    // A cell's share of the opening takes that share of the capture.
                    capture: m
                        .capture
                        .as_ref()
                        .map(|c| c.iter().map(|&[h, q]| (h, q * share)).collect()),
                },
            };
            st.validate()
                .map_err(|e| ModelError::Unsupported(format!("manhole {}: {e}", m.id)))?;
            links.push(net.conduits.len() + net.structures.len());
            net.structures.push(st);
        }
        exchanges.push((m.id.clone(), links));
        // A junction read from an EPA SWMM file loses water above its rim by a flooding
        // overflow (spec 8). Joined to the surface, its water goes there instead.
        for f in &mut net.structures {
            if let (End::Volume(v), End::Head(h), StructureKind::Outlet { z_outlet, c, .. }) =
                (f.from, f.to, &f.kind)
                && v == node
                && *c == super::inp::FLOOD_CONDUCTANCE
                && h == z_outlet - 1.0
            {
                f.kind = StructureKind::Closed;
            }
        }
    }

    // Outfalls onto the surface (spec 7): the outfall's link ends in the cell holding the
    // point, so the cell's level is its tailwater and water can flow back.
    for o in &raw.surface_outfalls {
        let Some(k) = model.outfalls.iter().position(|of| of.id == o.id) else {
            return bad(format!(
                "surface outfall {} is not an outfall of the network",
                o.id
            ));
        };
        let inside = o.x >= sf.x0 && o.x < sf.x1 && o.y >= sf.y0 && o.y < sf.y1;
        if !inside {
            return bad(format!(
                "surface outfall {}: needs a point on the surface",
                o.id
            ));
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let cell = grid.cell(
            ((o.x - sf.x0) / dx).floor() as usize,
            ((o.y - sf.y0) / dx).floor() as usize,
        );
        let of = model.outfalls.remove(k);
        let nc = net.conduits.len();
        let end = if of.via_conduit {
            let c = &mut net.conduits[of.link];
            if of.at_to_end { &mut c.to } else { &mut c.from }
        } else {
            let st = &mut net.structures[of.link - nc];
            if of.at_to_end {
                &mut st.to
            } else {
                &mut st.from
            }
        };
        *end = End::Volume(nodes + cell);
    }

    // Outflow points (spec 7): sheet flow out of the cell holding each point,
    // Q = w h^(5/3) √S / n over the cell's lowest pixel, an outlet clipped and solved exactly.
    let mut outflow_links = Vec::new();
    for (k, o) in raw.outflows.iter().enumerate() {
        let inside = o.x >= sf.x0 && o.x < sf.x1 && o.y >= sf.y0 && o.y < sf.y1;
        if !(inside && o.width > 0.0 && o.slope > 0.0 && o.width.is_finite() && o.slope.is_finite())
        {
            return bad(format!(
                "outflow {k}: needs a point on the surface, a positive width and a positive slope"
            ));
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let (i, j) = (
            ((o.x - sf.x0) / dx).floor() as usize,
            ((o.y - sf.y0) / dx).floor() as usize,
        );
        let cell = grid.cell(i, j);
        let z = cell_bed[cell];
        let st = Structure {
            from: End::Volume(nodes + cell),
            to: End::Head(z - 1.0),
            kind: StructureKind::Outlet {
                z_outlet: z,
                c: o.width * o.slope.sqrt() / n_of(i, j),
                b: 5.0 / 3.0,
            },
        };
        st.validate()
            .map_err(|e| ModelError::Unsupported(format!("outflow {k}: {e}")))?;
        outflow_links.push(net.conduits.len() + net.structures.len());
        net.structures.push(st);
    }

    // Boundaries: walls need nothing (no face). A normal-depth edge drains each edge cell by
    // the Manning rating of uniform sheet flow, Q = dx h^(5/3) √S / n, with S the bed slope
    // across that edge and h the cell's depth (spec 7).
    let mut boundary_links = outflow_links;
    let mut edge_inflow: Vec<(usize, f64)> = Vec::new();
    let mut boundary_face_along_x: Vec<bool> = Vec::new();
    let mut cell_hydrographs: Vec<CellHydrograph> = Vec::new();
    let mut edge_levels: Vec<EdgeLevel> = Vec::new();
    let nxf = (nx - 1) * ny;
    let xf = |i: usize, j: usize| nf0 + j * (nx - 1) + i;
    let yf = |i: usize, j: usize| nf0 + nxf + j * nx + i;
    let sides = [
        ("left", &sf.boundaries.left, -slope_x),
        ("right", &sf.boundaries.right, slope_x),
        ("bottom", &sf.boundaries.bottom, -slope_y),
        ("top", &sf.boundaries.top, slope_y),
    ];
    let (x1, y1) = (sf.x1, sf.y1);
    for (side, spec, slope) in sides {
        if ny == 1
            && matches!(side, "bottom" | "top")
            && !matches!(spec, RawBoundary::Name(n) if n == "wall")
        {
            return bad(format!(
                "{side} boundary: a strip one cell wide needs walls along its sides"
            ));
        }
        // Edge cells, with the edge point beside each cell's centre.
        let edge: Vec<(usize, f64, f64)> = match side {
            "left" => (0..ny)
                .map(|j| (grid.cell(0, j), x0, grid.centre(0, j).1))
                .collect(),
            "right" => (0..ny)
                .map(|j| (grid.cell(nx - 1, j), x1, grid.centre(nx - 1, j).1))
                .collect(),
            "bottom" => (0..nx)
                .map(|i| (grid.cell(i, 0), grid.centre(i, 0).0, y0))
                .collect(),
            _ => (0..nx)
                .map(|i| (grid.cell(i, ny - 1), grid.centre(i, ny - 1).0, y1))
                .collect(),
        };
        let (kind, q, mut level, depth) = match spec {
            RawBoundary::Name(n) => (n.as_str(), None, None, None),
            RawBoundary::Spec(b) => (b.kind.as_str(), b.q, b.level, b.depth),
        };
        // A level that varies in time: the faces start at its value at time 0 and follow it.
        let mut level_pts: Option<Vec<(f64, f64)>> = None;
        if let RawBoundary::Spec(b) = spec
            && b.kind == "level"
            && let Some(pts) = &b.series
        {
            if b.level.is_some() || b.depth.is_some() || b.q.is_some() || b.span.is_some() {
                return bad(format!("{side} boundary: a level series takes only series"));
            }
            let pts: Vec<(f64, f64)> = pts.iter().map(|&[t, h]| (t, h)).collect();
            if pts.is_empty()
                || !pts.windows(2).all(|w| w[1].0 > w[0].0)
                || pts.iter().any(|p| !p.0.is_finite() || !p.1.is_finite())
            {
                return bad(format!(
                    "{side} boundary: level series needs finite points with increasing times"
                ));
            }
            level = Some(level_at(&pts, 0.0));
            level_pts = Some(pts);
        }
        if let RawBoundary::Spec(b) = spec
            && b.kind == "inflow"
        {
            let Some(pts) = &b.series else {
                return bad(format!("{side} boundary: inflow needs a series"));
            };
            if b.q.is_some() || b.level.is_some() || b.depth.is_some() {
                return bad(format!(
                    "{side} boundary: inflow takes only series and span"
                ));
            }
            let pts: Vec<(f64, f64)> = pts.iter().map(|&[t, q]| (t, q)).collect();
            if pts.is_empty()
                || !pts.windows(2).all(|w| w[1].0 > w[0].0)
                || pts.iter().any(|p| !p.1.is_finite())
            {
                return bad(format!(
                    "{side} boundary: inflow series needs points with increasing times"
                ));
            }
            let (lo, hi) = b.span.map_or((f64::NEG_INFINITY, f64::INFINITY), |[a, c]| {
                (a.min(c), a.max(c))
            });
            let cells: Vec<usize> = edge
                .iter()
                .map(|&(c, _, _)| c)
                .filter(|&c| {
                    let (x, y) = grid.centre(c % nx, c / nx);
                    let a = if matches!(side, "left" | "right") {
                        y
                    } else {
                        x
                    };
                    a > lo && a < hi
                })
                .collect();
            if cells.is_empty() {
                return bad(format!("{side} boundary: inflow span holds no cell centre"));
            }
            #[allow(clippy::cast_precision_loss)]
            let share = 1.0 / cells.len() as f64;
            for c in cells {
                cell_hydrographs.push((c, share, pts.clone()));
            }
            continue;
        }
        match (kind, q, level, depth) {
            ("wall", None, None, None) => {}
            ("normal_depth", None, None, None) => {
                if slope <= 0.0 {
                    return bad(format!(
                        "{side} boundary: normal depth needs the bed to fall towards it"
                    ));
                }
                for &(c, _, _) in &edge {
                    let z = cell_bed[c];
                    let st = Structure {
                        from: End::Volume(nodes + c),
                        to: End::Head(z - 1.0),
                        kind: StructureKind::Outlet {
                            z_outlet: z,
                            c: dx * slope.sqrt() / n_of(c % nx, c / nx),
                            b: 5.0 / 3.0,
                        },
                    };
                    st.validate()
                        .map_err(|e| ModelError::Unsupported(format!("{side} boundary: {e}")))?;
                    boundary_links.push(net.conduits.len() + net.structures.len());
                    net.structures.push(st);
                }
            }
            ("unit_inflow", Some(q), None, None)
            | ("supercritical_inflow", Some(q), None, Some(_)) => {
                if !q.is_finite() {
                    return bad(format!("{side} boundary: unit inflow must be finite"));
                }
                // Supercritical inflow sets its depth too: it enters at its own speed `q / h`,
                // not at the face's area (spec 3.2).
                let speed = match depth {
                    Some(h) if h > 0.0 && h.is_finite() => Some(q / h),
                    Some(_) => return bad(format!("{side} boundary: depth must be positive")),
                    None => None,
                };
                // Sources on the edge cells: q per metre of edge (spec 7). The interior face
                // behind each edge cell sees the inflow as the flow beyond it, so the water
                // enters with its momentum (spec 4.3).
                edge_inflow.extend(edge.iter().map(|&(c, _, _)| (c, q * dx)));
                for k in 0..edge.len() {
                    let (f, s, sign) = match side {
                        "left" => (xf(0, k), 0, 1.0),
                        "right" => (xf(nx - 2, k), 1, -1.0),
                        "bottom" => (yf(k, 0), 0, 1.0),
                        _ => (yf(k, ny - 2), 1, -1.0),
                    };
                    net.faces[f].beyond[s] = Some(sign * q * dx);
                    net.faces[f].beyond_speed[s] = speed.map(|u| sign * u);
                }
            }
            ("level" | "depth" | "free", None, l, d)
                if if kind == "free" {
                    l.is_none() && d.is_none()
                } else {
                    l.is_some() != d.is_some()
                } =>
            {
                // A free edge starts at the bed; its level follows the edge cell's own.
                let free = kind == "free";
                // A face from the edge cell to the held level, half a cell long, across the
                // cell's own bed; advection continues from the interior face behind it.
                for (k, &(c, ex, ey)) in edge.iter().enumerate() {
                    let head = l.unwrap_or_else(|| bed(ex, ey) + d.unwrap_or(0.0));
                    if !head.is_finite() {
                        return bad(format!("{side} boundary: level must be finite"));
                    }
                    let section = inundate_geom::Pixels::new(&[(cell_bed[c], dx)]);
                    let cell = End::Volume(nodes + c);
                    let (from, to, prev, next) = match side {
                        "left" => (End::Head(head), cell, None, Some(xf(0, k))),
                        "right" => (cell, End::Head(head), Some(xf(nx - 2, k)), None),
                        "bottom" => (End::Head(head), cell, None, Some(yf(k, 0))),
                        _ => (cell, End::Head(head), Some(yf(k, ny - 2)), None),
                    };
                    boundary_face_along_x.push(matches!(side, "left" | "right"));
                    // The interior face behind the edge cell now continues into this one.
                    let b = net.faces.len();
                    edge_levels.push(EdgeLevel {
                        face: b,
                        cell: nodes + c,
                        bed: cell_bed[c],
                        width: dx,
                        behind: prev.or(next),
                        held: match &level_pts {
                            Some(pts) => Held::Series(pts.clone()),
                            None if free => Held::Free,
                            None => Held::Level(head),
                        },
                    });
                    match side {
                        "left" => net.faces[xf(0, k)].prev = Some(b),
                        "right" => net.faces[xf(nx - 2, k)].next = Some(b),
                        "bottom" => net.faces[yf(k, 0)].prev = Some(b),
                        _ => net.faces[yf(k, ny - 2)].next = Some(b),
                    }
                    net.faces.push(inundate_hydraulics::step::Face {
                        from,
                        to,
                        length: 0.5 * dx,
                        n: n_of(c % nx, c / nx),
                        section,
                        prev,
                        next,
                        beyond: [None, None],
                        beyond_speed: [None, None],
                        // No cross terms on a face to a fixed head (spec 4.3).
                        side: [None, None],
                        corner: [[None, None], [None, None]],
                    });
                }
            }
            _ => return bad(format!("{side} boundary {spec:?}")),
        }
    }
    if !(raw.duration_s > 0.0 && raw.output_interval_s > 0.0) {
        return bad("need positive duration_s and output_interval_s".into());
    }
    let mut sources = model.sources.clone();
    sources.resize(net.volumes.len(), 0.0);
    for (c, q) in edge_inflow {
        sources[nodes + c] += q;
    }
    // Rain (spec 7): a source on each cell, the intensity times the area it falls on.
    let mut rain = Vec::new();
    for (k, r) in raw.rain.iter().enumerate() {
        let pts: Vec<(f64, f64)> = r.series.iter().map(|&[t, i]| (t, i)).collect();
        if pts.is_empty()
            || !pts.windows(2).all(|w| w[1].0 > w[0].0)
            || pts
                .iter()
                .any(|p| !(p.0.is_finite() && p.1.is_finite() && p.1 >= 0.0))
        {
            return bad(format!(
                "rain {k}: needs a series with increasing times and intensities ≥ 0"
            ));
        }
        let w = super::raster::AsciiGrid::parse(&read(&r.weights)?)?;
        if (w.cellsize - dx).abs() > 1e-9 * dx {
            return bad(format!(
                "rain {k}: weights {} need pixels the size of the cells",
                r.weights
            ));
        }
        let mut cells = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let (x, y) = grid.centre(i, j);
                match w.at(x, y) {
                    Some(v) if (0.0..=1.0).contains(&v) => {
                        if v > 0.0 {
                            cells.push((grid.cell(i, j), v * dx * dx));
                        }
                    }
                    _ => {
                        return bad(format!(
                            "rain {k}: weights {} need a value from 0 to 1 per cell, at ({x}, {y})",
                            r.weights
                        ));
                    }
                }
            }
        }
        rain.push((cells, pts));
    }
    let given = [
        sf.initial_level.is_some(),
        sf.initial_depth.is_some(),
        sf.initial_level_x.is_some(),
    ];
    if given.iter().filter(|&&g| g).count() > 1 {
        return bad("give at most one of initial_level, initial_depth and initial_level_x".into());
    }
    // A level profile along x becomes a level per cell.
    let initial_cell_level: Option<Vec<f64>> = match &sf.initial_level_x {
        None => None,
        Some(points) => {
            let p: Vec<(f64, f64)> = points.iter().map(|&[x, l]| (x, l)).collect();
            if p.is_empty()
                || !p.windows(2).all(|w| w[1].0 > w[0].0)
                || p.iter().any(|q| !q.1.is_finite())
            {
                return bad("initial_level_x needs finite points with increasing x".into());
            }
            let prof = Bed::ProfileX(p);
            Some(
                (0..grid.cells())
                    .map(|c| {
                        let (x, y) = grid.centre(c % nx, c / nx);
                        prof.at(x, y)
                    })
                    .collect(),
            )
        }
    };
    if [sf.initial_level, sf.initial_depth]
        .iter()
        .flatten()
        .any(|v| !v.is_finite())
        || sf.initial_depth.is_some_and(|d| d < 0.0)
    {
        return bad("surface initial level or depth must be finite (depth ≥ 0)".into());
    }
    // Initial face flows: the unit discharge times the face width, oriented with each face
    // (every face, mesh or boundary, runs in +x or +y).
    let mut initial_face_q = vec![0.0; net.faces.len() - nf0];
    if let Some([qx, qy]) = sf.initial_unit_discharge {
        for (k, q) in initial_face_q.iter_mut().enumerate() {
            let along_x = if k < nxf + nx * (ny - 1) {
                k < nxf
            } else {
                boundary_face_along_x[k - nxf - nx * (ny - 1)]
            };
            *q = if along_x { qx * dx } else { qy * dx };
        }
    }
    let initial_level = sf.initial_level;
    let initial_depth = sf.initial_depth;
    Ok(CoupledModel {
        cell_hydrographs,
        rain,
        edge_levels,
        controls,
        initial_level,
        initial_depth,
        initial_cell_level,
        initial_face_q,
        g,
        model,
        nodes,
        grid,
        cell_bed,
        exchanges,
        boundary_links,
        sources,
        duration_s: raw.duration_s,
        output_interval_s: raw.output_interval_s,
        explicit_surface: None,
    })
}

/// What [`simulate_coupled`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledSummary {
    /// Steps taken.
    pub steps: usize,
    /// Steps shortened by the Courant limit.
    pub courant_limited: usize,
    /// Sum of absolute step mass errors, m³.
    pub mass_error: f64,
    /// Cumulative inflow (sources and boundary inflow), m³.
    pub inflow: f64,
    /// Cumulative outflow through boundaries, m³.
    pub outflow: f64,
    /// Solver work over all steps.
    pub work: SolverWork,
    /// The explicit surface's base steps, face updates, and updates over their stable step
    /// (spec 4.5), if it ran.
    pub surface_work: (usize, usize, usize),
}

impl CoupledModel {
    /// Everything dry and still: nodes at their invert plus initial depth, cells at their bed.
    #[must_use]
    pub fn initial_state(&self) -> State {
        let mut s = self.model.initial_state();
        s.eta
            .extend(self.cell_bed.iter().enumerate().map(|(c, &z)| {
                match (
                    self.initial_level,
                    self.initial_depth,
                    &self.initial_cell_level,
                ) {
                    (Some(l), _, _) => l.max(z),
                    (None, Some(d), _) => z + d,
                    (None, None, Some(levels)) => levels[c].max(z),
                    (None, None, None) => z,
                }
            }));
        s.q = vec![0.0; self.model.net.links()];
        let nf0 = s.q.len() - self.initial_face_q.len();
        s.q[nf0..].copy_from_slice(&self.initial_face_q);
        s
    }

    /// Water stored in the network nodes and on the surface, m³.
    #[must_use]
    pub fn stored(&self, state: &State) -> (f64, f64) {
        let v = |i: usize| self.model.net.volumes[i].volume(state.eta[i]);
        let network = (0..self.nodes).map(v).sum();
        let surface = (self.nodes..self.model.net.volumes.len()).map(v).sum();
        (network, surface)
    }

    /// Result rows of a strip one cell wide at time `t`: per cell, depth, velocity, discharge
    /// per metre of width (the mean of the flows across its two ends, counting an edge
    /// inflow or a held-level face at the domain's ends) and bed.
    #[must_use]
    pub fn strip_rows(&self, state: &State, t: f64) -> String {
        let net = &self.model.net;
        let (nx, dx) = (self.grid.nx, self.grid.dx);
        let nl0 = net.conduits.len() + net.structures.len();
        // Flow across the west end of each cell (index i) and across the east end (i + 1).
        let mut ends = vec![0.0_f64; nx + 1];
        for (k, f) in net.faces.iter().enumerate() {
            let q = state.q[nl0 + k];
            match (f.from, f.to) {
                (End::Volume(a), End::Volume(_)) => ends[a - self.nodes + 1] = q,
                (End::Head(_), End::Volume(b)) => ends[b - self.nodes] = q,
                (End::Volume(a), End::Head(_)) => ends[a - self.nodes + 1] = q,
                (End::Head(_), End::Head(_)) => {}
            }
        }
        // Edge inflows are sources on the end cells: into the first from the west, into the
        // last from the east.
        ends[0] += self.sources[self.nodes];
        if nx > 1 {
            ends[nx] -= self.sources[self.nodes + nx - 1];
        }
        let mut s = String::new();
        for i in 0..nx {
            let (x, _) = self.grid.centre(i, 0);
            let z = self.cell_bed[i];
            let h = (state.eta[self.nodes + i] - z).max(0.0);
            let unit = 0.5 * (ends[i] + ends[i + 1]) / dx;
            let u = if h > 0.0 { unit / h } else { 0.0 };
            let _ = writeln!(s, "{t},{x},{h:.12},{u:.12},{unit:.12},{z:.12}");
        }
        s
    }

    /// Result rows at time `t` in Benchmark1D2D's contract: one per cell (`x, y, h, u, v, p,
    /// z`), per network node (`h`), per link (`Q`), per exchange (`Q`, positive onto the
    /// surface), and the four volume accounts (`V`).
    #[must_use]
    pub fn rows(&self, state: &State, t: f64, sum: &CoupledSummary) -> String {
        self.labelled_rows(state, t, sum, &self.cell_labels())
    }

    /// The fixed text of each cell's result row, by cell: what comes before its depth
    /// (`c{c},cell,{x},{y},`) and after its velocities (`,0,{z},,`). Formatting these once
    /// instead of at every output time saves most of the float formatting of a fast run.
    fn cell_labels(&self) -> Vec<(String, String)> {
        let mut labels = vec![(String::new(), String::new()); self.grid.cells()];
        for jj in 0..self.grid.ny {
            for ii in 0..self.grid.nx {
                let c = self.grid.cell(ii, jj);
                let (x, y) = self.grid.centre(ii, jj);
                let z = self.cell_bed[c];
                labels[c] = (format!("c{c},cell,{x},{y},"), format!(",0,{z:.12},,"));
            }
        }
        labels
    }

    /// [`Self::rows`], with the cells' fixed text from [`Self::cell_labels`].
    fn labelled_rows(
        &self,
        state: &State,
        t: f64,
        sum: &CoupledSummary,
        labels: &[(String, String)],
    ) -> String {
        let mut s = String::with_capacity(96 * labels.len());
        let t_text = t.to_string();
        let net = &self.model.net;
        // Cell velocities: the mean of the face velocities on each axis (Bates face areas).
        let nl0 = net.conduits.len() + net.structures.len();
        let n_cells = self.grid.cells();
        let mut acc = vec![[0.0_f64; 4]; n_cells];
        let nxf = (self.grid.nx - 1) * self.grid.ny;
        for (k, f) in net.faces.iter().enumerate() {
            let (End::Volume(a), End::Volume(b)) = (f.from, f.to) else {
                continue;
            };
            let level = state.eta[a].max(state.eta[b]);
            let area = f.section.volume(level);
            let vel = if area > 0.0 {
                state.q[nl0 + k] / area
            } else {
                0.0
            };
            let axis = usize::from(k >= nxf) * 2;
            for c in [a - self.nodes, b - self.nodes] {
                acc[c][axis] += vel;
                acc[c][axis + 1] += 1.0;
            }
        }
        for jj in 0..self.grid.ny {
            for ii in 0..self.grid.nx {
                let c = self.grid.cell(ii, jj);
                let z = self.cell_bed[c];
                let h = (state.eta[self.nodes + c] - z).max(0.0);
                let [us, un, vs, vn] = acc[c];
                let (u, v) = if h > 0.0 {
                    (us / un.max(1.0), vs / vn.max(1.0))
                } else {
                    (0.0, 0.0)
                };
                let (head, tail) = &labels[c];
                // `{t},{head}{h:.12},{u:.12},{v:.12}{tail}`, without the formatting machinery.
                s.push_str(&t_text);
                s.push(',');
                s.push_str(head);
                push_fixed12(&mut s, h);
                s.push(',');
                push_fixed12(&mut s, u);
                s.push(',');
                push_fixed12(&mut s, v);
                s.push_str(tail);
                s.push('\n');
            }
        }
        for (i, id) in self.model.node_ids.iter().enumerate() {
            let h = (state.eta[i] - self.model.node_inverts[i]).max(0.0);
            let _ = write!(s, "{t_text},{id},node,,,");
            push_fixed12(&mut s, h);
            s.push_str(",,,,,,\n");
        }
        for (j, id) in self.model.link_ids.iter().enumerate() {
            let _ = write!(s, "{t_text},{id},link,,,,,,,,");
            push_fixed12(&mut s, state.q[j]);
            s.push_str(",\n");
        }
        for (id, links) in &self.exchanges {
            let q: f64 = links.iter().map(|&j| state.q[j]).sum();
            let _ = writeln!(s, "{t_text},{id},exchange,,,,,,,,{q:.12},");
        }
        let (network, surface) = self.stored(state);
        for (name, v) in [
            ("surface", surface),
            ("network", network),
            ("inflow", sum.inflow),
            ("outflow", sum.outflow),
        ] {
            let _ = writeln!(s, "{t_text},{name},account,,,,,,,,,{v:.12}");
        }
        s
    }
}

/// Header of a strip model's results (one cell wide: Benchmark1D2D's 1D contract). `Q` is
/// the discharge per metre of width, m²/s.
pub const STRIP_HEADER: &str = "t,x,h,u,Q,z\n";

/// Header of a surface-only model's results (Benchmark1D2D's 2D contract).
pub const SURFACE_HEADER: &str = "t,x,y,h,u,v,p,z\n";

/// Header of the rows [`CoupledModel::rows`] writes.
pub const COUPLED_HEADER: &str = "t,element_id,element_type,x,y,h,u,v,p,z,Q,V\n";

/// Runs the coupled model for its duration, in steps of at most `dt_max` shortened to keep
/// the advective Courant number at most `courant`, landing on each output time by splitting
/// the rest of the interval evenly, and
/// returns the results CSV (rows at t = 0 and every output interval).
///
/// Inflow and outflow are the volumes the solver moved across the system's boundary (sources
/// and fixed heads), so the accounts check the step's own conservation, not a restatement of
/// it.
///
/// # Errors
///
/// [`ModelError::Solve`] if a step fails.
pub fn simulate_coupled(
    cm: &mut CoupledModel,
    state: &mut State,
    dt_max: f64,
    courant: f64,
    opts: &StepOptions,
) -> Result<(String, CoupledSummary), ModelError> {
    simulate_coupled_span(cm, state, dt_max, courant, opts, &Span::default())
        .map(|(csv, sum, _)| (csv, sum))
}

/// A face from an edge cell to a level beyond the edge (spec 7).
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeLevel {
    /// The face, by index in the network's faces.
    pub face: usize,
    /// The edge cell's volume.
    pub cell: usize,
    /// The edge cell's bed, m.
    pub bed: f64,
    /// The face's width, m.
    pub width: f64,
    /// The interior face behind the edge cell, by index in the network's faces, if any.
    pub behind: Option<usize>,
    /// What the edge holds.
    pub held: Held,
}

/// What an edge face holds beyond the edge.
#[derive(Debug, Clone, PartialEq)]
pub enum Held {
    /// A fixed level, m.
    Level(f64),
    /// A level `(t, m)` varying in time, linear between points, held beyond.
    Series(Vec<(f64, f64)>),
    /// Nothing: the level beyond is the edge cell's own (a transmissive edge).
    Free,
}

/// The level of a series `(t, m)` at time `t`: linear between points, held beyond.
fn level_at(pts: &[(f64, f64)], t: f64) -> f64 {
    let k = pts.partition_point(|p| p.0 <= t);
    if k == 0 {
        return pts[0].1;
    }
    if k == pts.len() {
        return pts[k - 1].1;
    }
    let ((t0, h0), (t1, h1)) = (pts[k - 1], pts[k]);
    h0 + (h1 - h0) * (t - t0) / (t1 - t0)
}

/// Sets each edge level (spec 7) for the step that ends at time `t`, on the model's faces
/// (the implicit surface and the network step read them) and on the explicit surface.
///
/// A held level applies only while it can hold back the water leaving across it: at least
/// the sequent depth `h₂ = h/2 (√(1 + 8 Fr²) − 1)` of the flow arriving at the edge, in the
/// edge cell or through the face behind it. Below that a jump cannot stand at the edge, and
/// supercritical water that leaves takes no condition from beyond it (SWASHES's transcritical
/// bump), so the level beyond is then the edge cell's own, as at a free edge. Subcritical
/// outflow has a sequent depth below its own and keeps the held level.
fn set_level_heads(
    cm: &mut CoupledModel,
    split: Option<&mut Split>,
    state: &State,
    g: f64,
    t: f64,
) {
    let mut split = split;
    let net = &mut cm.model.net;
    let nf0 = net.conduits.len() + net.structures.len();
    let flow = |k: usize| state.q.get(nf0 + k).copied().unwrap_or(0.0);
    // The sequent depth of unit flow `qw` at depth `h`.
    let sequent = |h: f64, qw: f64| {
        if h > 0.0 {
            0.5 * h * ((1.0 + 8.0 * qw * qw / (g * h * h * h)).sqrt() - 1.0)
        } else {
            0.0
        }
    };
    for e in &cm.edge_levels {
        let own = state.eta[e.cell];
        let f = &net.faces[e.face];
        let outward = if matches!(f.to, End::Head(_)) {
            1.0
        } else {
            -1.0
        };
        let out = outward * flow(e.face);
        let mut need = sequent(own - e.bed, out.max(0.0) / e.width);
        // The level beyond a free edge: the bed continued to the edge at its slope behind
        // the edge cell, and the edge cell's depth on it, or the arriving water's depth where
        // that is less, so that a jump cannot sit in the edge cell.
        let mut depth = own - e.bed;
        let mut edge_bed = e.bed;
        if let Some(b) = e.behind {
            let fb = &net.faces[b];
            let other = match (fb.from, fb.to) {
                (End::Volume(i), _) if i != e.cell => Some(i),
                (_, End::Volume(i)) if i != e.cell => Some(i),
                _ => None,
            };
            if let Some(i) = other {
                let h = state.eta[i] - net.volumes[i].bottom();
                need = need.max(sequent(h, (outward * flow(b)).max(0.0) / e.width));
                depth = depth.min(h);
                edge_bed = e.bed - 0.5 * (net.volumes[i].bottom() - e.bed);
            }
        }
        let free = edge_bed + depth.max(0.0);
        let wanted = |l: f64| {
            if out > 0.0 && l - e.bed < need {
                free
            } else {
                l
            }
        };
        let head = match &e.held {
            Held::Free => free,
            Held::Level(l) => wanted(*l),
            Held::Series(pts) => wanted(level_at(pts, t)),
        };
        let f = &mut net.faces[e.face];
        let x = match (&mut f.from, &mut f.to) {
            (End::Head(x), _) | (_, End::Head(x)) => x,
            _ => continue,
        };
        if x.to_bits() == head.to_bits() {
            continue;
        }
        *x = head;
        if let Some(sp) = split.as_deref_mut() {
            sp.set_head(e.face, head);
        }
    }
}

/// [`simulate_coupled`] over part of the duration, for snapshots and step-cost benchmarks, as
/// [`crate::inp::simulate_inp_span`] does for a `.inp` model: from `span.start` (with `state`
/// the state at that time) to the end of the duration, or to `span.max_steps` steps, or to
/// `span.end`, or to the first output time at or after `span.save_at`, whichever comes first.
/// Returns the rows written (at `t = 0` only when starting there, then at each output time),
/// the summary, and the time it stopped at.
///
/// A run's steps depend only on the state and the time, so a run resumed from a state saved
/// at an output time takes the same steps, bit for bit, as one that did not stop there. The
/// summary's accounts (inflow, outflow, mass error, work) count from `span.start`.
///
/// # Errors
///
/// As [`simulate_coupled`].
pub fn simulate_coupled_span(
    cm: &mut CoupledModel,
    state: &mut State,
    dt_max: f64,
    courant: f64,
    opts: &StepOptions,
    span: &Span,
) -> Result<(String, CoupledSummary, f64), ModelError> {
    let mut sum = CoupledSummary {
        steps: 0,
        courant_limited: 0,
        mass_error: 0.0,
        inflow: 0.0,
        outflow: 0.0,
        work: SolverWork::default(),
        surface_work: (0, 0, 0),
    };
    let opts = &StepOptions { g: cm.g, ..*opts };
    let mut split = match cm.explicit_surface {
        Some(e) => Some(
            Split::new(&cm.model.net, cm.nodes, e, e.island_area)
                .map_err(ModelError::Unsupported)?,
        ),
        None => None,
    };
    let surface_only = cm.nodes == 0 && cm.exchanges.is_empty();
    let strip = surface_only && cm.grid.ny == 1;
    let mut csv = String::from(if strip {
        STRIP_HEADER
    } else if surface_only {
        SURFACE_HEADER
    } else {
        COUPLED_HEADER
    });
    let labels = cm.cell_labels();
    if !surface_only && span.start == 0.0 {
        csv.push_str(&cm.labelled_rows(state, 0.0, &sum, &labels));
    }
    let mut t = span.start;
    let threads = opts.newton.threads.max(1);
    let mut pending: Vec<(State, f64, CoupledSummary)> = Vec::new();
    // The first output time after the start.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mut k_out = (span.start / cm.output_interval_s + 1e-9).floor() as u32 + 1;
    while t < cm.duration_s - 1e-9 && span.max_steps.is_none_or(|m| sum.steps < m) {
        let next_out = (f64::from(k_out) * cm.output_interval_s).min(cm.duration_s);
        let next_out = span.end.map_or(next_out, |e| next_out.min(e));
        cm.model.update_outfalls(state, opts.g);
        // Split what is left of the output interval into equal steps no longer than the
        // limits, rather than ending it with a short step: a step much shorter than its
        // neighbours samples the near-field of a point source at a different phase.
        let limit = match &mut split {
            Some(sp) => sp.stable_dt(&cm.model.net, state, opts, courant),
            None => stable_dt(&cm.model.net, state, opts, courant),
        };
        let cap = dt_max.min(limit);
        if limit < dt_max {
            sum.courant_limited += 1;
        }
        // Steps end at each output time, and at each rule time when RULE_STEP is set.
        let stop = cm
            .controls
            .as_ref()
            .and_then(|c| c.next_rule_after(t))
            .map_or(next_out, |r| r.min(next_out));
        let left = stop - t;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let pieces = (left / cap).ceil().max(1.0) as u32;
        let dt = left / f64::from(pieces);
        // The level boundaries at the end of the step, which the implicit step solves for.
        set_level_heads(cm, split.as_mut(), state, opts.g, t + dt);
        let mut sources = cm.model.sources_over(t, t + dt);
        if let Some(c) = cm.controls.as_mut() {
            let now = cm.model.sources_over(t, t);
            c.apply(&mut cm.model, state, t, dt, &now);
        }
        sources.resize(cm.sources.len(), 0.0);
        for (s, &c) in sources.iter_mut().zip(&cm.sources).skip(cm.nodes) {
            *s += c;
        }
        for (c, share, pts) in &cm.cell_hydrographs {
            sources[cm.nodes + c] += share * super::series_mean(pts, t, t + dt);
        }
        for (cells, pts) in &cm.rain {
            let i = super::steps_mean(pts, t, t + dt);
            if i != 0.0 {
                for &(c, a) in cells {
                    sources[cm.nodes + c] += a * i;
                }
            }
        }
        let r = match &mut split {
            Some(sp) => sp
                .step(&cm.model.net, state, &sources, dt, opts)
                .map(|(r, e)| {
                    sum.surface_work.0 += e.base_steps;
                    sum.surface_work.1 += e.face_updates;
                    sum.surface_work.2 += e.over_limit;
                    r
                }),
            None => step(&cm.model.net, state, &sources, dt, opts).map_err(|e| e.to_string()),
        }
        .map_err(|e| {
            ModelError::Unsupported(format!("step from t = {t} s, dt = {dt} s failed: {e}"))
        })?;
        sum.steps += 1;
        sum.mass_error += r.mass_error.abs();
        sum.inflow += dt * sources.iter().sum::<f64>() + r.boundary_inflow + r.boundary_outflow;
        sum.outflow += r.boundary_outflow;
        sum.work.add_work(&r.work);
        t += dt;
        if t >= next_out - 1e-9 {
            t = next_out;
            pending.push((state.clone(), t, sum.clone()));
            if pending.len() >= 4 * threads {
                write_outputs(cm, &labels, &mut pending, &mut csv, threads);
            }
            k_out += 1;
            if span.save_at.is_some_and(|s| t >= s - 1e-9)
                || span.end.is_some_and(|e| t >= e - 1e-9)
            {
                break;
            }
        }
    }
    write_outputs(cm, &labels, &mut pending, &mut csv, threads);
    Ok((csv, sum, t))
}

/// The output rows of each pending output time, appended to `csv` in order. Formatting them
/// is a large share of a fast run, so with threads they are formatted a few at a time, split
/// among the threads; the text is the same either way.
fn write_outputs(
    cm: &CoupledModel,
    labels: &[(String, String)],
    pending: &mut Vec<(State, f64, CoupledSummary)>,
    csv: &mut String,
    threads: usize,
) {
    let one = |(state, t, sum): &(State, f64, CoupledSummary)| -> String {
        let surface_only = cm.nodes == 0 && cm.exchanges.is_empty();
        if surface_only && cm.grid.ny == 1 {
            return cm.strip_rows(state, *t);
        }
        let rows = cm.labelled_rows(state, *t, sum, labels);
        if !surface_only {
            return rows;
        }
        // Cells only, without the element columns.
        let mut out = String::new();
        for line in rows.lines().filter(|l| l.split(',').nth(2) == Some("cell")) {
            let f: Vec<&str> = line.split(',').collect();
            let _ = writeln!(out, "{},{}", f[0], f[3..10].join(","));
        }
        out
    };
    if threads <= 1 || pending.len() <= 1 {
        for p in pending.iter() {
            csv.push_str(&one(p));
        }
    } else {
        let per = pending.len().div_ceil(threads);
        let parts: Vec<Vec<String>> = std::thread::scope(|s| {
            let handles: Vec<_> = pending
                .chunks(per)
                .map(|c| s.spawn(move || c.iter().map(one).collect::<Vec<_>>()))
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("an output thread"))
                .collect()
        });
        for p in parts.iter().flatten() {
            csv.push_str(p);
        }
    }
    pending.clear();
}

/// Samples per side of the square that bounds a manhole's opening, for its cells' shares.
const FOOTPRINT_SAMPLES: usize = 64;

/// The cells under a manhole's opening, a disc of area `area` centred at `(x, y)`, and the
/// share of the disc each holds (spec 7): the disc's bounding square is sampled at
/// `FOOTPRINT_SAMPLES²` points, and each cell takes the fraction of the samples in the disc
/// that fall in it. Samples outside the surface are left out, so the shares sum to 1. A disc
/// inside one cell gives that cell alone, with share exactly 1.
#[allow(clippy::too_many_arguments)]
fn footprint_shares(
    x: f64,
    y: f64,
    area: f64,
    x0: f64,
    y0: f64,
    dx: f64,
    nx: usize,
    ny: usize,
) -> Vec<((usize, usize), f64)> {
    let r = (area / std::f64::consts::PI).sqrt();
    let mut count: std::collections::BTreeMap<(usize, usize), usize> = Default::default();
    let mut total = 0usize;
    #[allow(clippy::cast_precision_loss)]
    let n = FOOTPRINT_SAMPLES as f64;
    for a in 0..FOOTPRINT_SAMPLES {
        for b in 0..FOOTPRINT_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let (u, v) = (
                (a as f64 + 0.5) / n * 2.0 - 1.0,
                (b as f64 + 0.5) / n * 2.0 - 1.0,
            );
            if u * u + v * v > 1.0 {
                continue;
            }
            let (px, py) = (x + u * r, y + v * r);
            let (fi, fj) = ((px - x0) / dx, (py - y0) / dx);
            #[allow(clippy::cast_precision_loss)]
            if fi < 0.0 || fj < 0.0 || fi >= nx as f64 || fj >= ny as f64 {
                continue;
            }
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let key = (fi.floor() as usize, fj.floor() as usize);
            *count.entry(key).or_default() += 1;
            total += 1;
        }
    }
    if count.len() <= 1 || total == 0 {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let key = (
            ((x - x0) / dx).floor() as usize,
            ((y - y0) / dx).floor() as usize,
        );
        return vec![(key, 1.0)];
    }
    #[allow(clippy::cast_precision_loss)]
    count
        .into_iter()
        .map(|(k, c)| (k, c as f64 / total as f64))
        .collect()
}

/// Largest group of the explicit surface's network step that the direct solver takes whatever
/// its density (spec 5.1, 4.5).
const NETWORK_STEP_DIRECT_ROWS: usize = 2000;

/// Least number of rings of face neighbours in an island (spec 4.5): one ring (the cell and
/// its four neighbours) did not bring manhole depths on the small 1D/2D models nearer the
/// implicit surface's (`docs/design/explicit-surface.md`).
const MIN_ISLAND_RINGS: usize = 2;

/// A coupled step split in two (spec 4.5, `docs/design/explicit-surface.md`): the
/// explicit surface, with the island faces left as the network step sets them and the
/// network step's cells held at their levels; then the network's implicit step over the same
/// interval, with the surface cells its links touch, and an island of cells around each cell a
/// network node exchanges with, as volumes joined by their faces, which takes the water the
/// surface step brought those cells as a source.
struct Split {
    surface: ExplicitSurface,
    opts: ExplicitOptions,
    /// Number of network nodes (the first volumes).
    nodes: usize,
    /// The surface cells in the network step, as volume indices, in increasing order.
    cells: Vec<usize>,
    /// The faces in the network step (both ends among `cells` or a fixed head), as face
    /// indices.
    faces: Vec<usize>,
    /// For each of those faces, its neighbours along its axis (`prev`, `next`) that lie
    /// outside the islands: their flows are the known flows beyond it (spec 3.2, `beyond`).
    outer: Vec<[Option<usize>; 2]>,
    /// The network step's volumes and faces; its conduits and structures are copied from the
    /// model's before each step, as controls change their settings.
    sub: Network,
    /// Per surface cell, the network step's own rate of change of its water in the last
    /// step (its exchange with the network and its islands' inner faces), m³/s: the held
    /// cells' extra source in the next surface step (design Section 3). Empty at first.
    held_src: Vec<f64>,
}

impl Split {
    /// Moves the fixed head of face `k` to `h`, m, on the explicit surface and, if the face
    /// is in the network step, on its copy there.
    fn set_head(&mut self, k: usize, h: f64) {
        self.surface.set_head(k, h);
        if let Ok(i) = self.faces.binary_search(&k) {
            let f = &mut self.sub.faces[i];
            match (&mut f.from, &mut f.to) {
                (End::Head(x), _) | (_, End::Head(x)) => *x = h,
                _ => {}
            }
        }
    }

    /// `island_area`: each island grows by whole rings of face neighbours, at least
    /// [`MIN_ISLAND_RINGS`], until its plan area reaches this, m².
    fn new(
        net: &Network,
        nodes: usize,
        opts: ExplicitOptions,
        island_area: f64,
    ) -> Result<Self, String> {
        let ncell = net.volumes.len() - nodes;
        let cell_of = |e: End| match e {
            End::Volume(i) if i >= nodes => Some(i - nodes),
            _ => None,
        };
        let node_of = |e: End| matches!(e, End::Volume(i) if i < nodes);
        // Face neighbours of each cell.
        let mut nbr: Vec<Vec<usize>> = vec![Vec::new(); ncell];
        for f in &net.faces {
            if let (Some(a), Some(b)) = (cell_of(f.from), cell_of(f.to)) {
                nbr[a].push(b);
                nbr[b].push(a);
            }
        }
        let area = |c: usize| net.volumes[nodes + c].full_area();
        let mut member = vec![false; ncell];
        let ends = net
            .conduits
            .iter()
            .map(|c| (c.from, c.to))
            .chain(net.structures.iter().map(|s| (s.from, s.to)));
        for (from, to) in ends {
            for (e, other) in [(from, to), (to, from)] {
                let Some(c) = cell_of(e) else { continue };
                member[c] = true;
                if !node_of(other) {
                    continue;
                }
                // An island around a cell that exchanges with a node.
                let (mut ring, mut seen, mut total) = (vec![c], vec![c], area(c));
                let mut rings = 0;
                while (rings < MIN_ISLAND_RINGS || total < island_area) && !ring.is_empty() {
                    rings += 1;
                    let mut next = Vec::new();
                    for &r in &ring {
                        for &n in &nbr[r] {
                            if !seen.contains(&n) {
                                seen.push(n);
                                next.push(n);
                                total += area(n);
                            }
                        }
                    }
                    ring = next;
                }
                for n in seen {
                    member[n] = true;
                }
            }
        }
        let cells: Vec<usize> = (0..ncell)
            .filter(|&c| member[c])
            .map(|c| c + nodes)
            .collect();
        let local = |e: End| match e {
            End::Volume(i) if i >= nodes => cells.binary_search(&i).ok().map(|k| nodes + k),
            End::Volume(_) => None,
            End::Head(_) => Some(usize::MAX),
        };
        let faces: Vec<usize> = (0..net.faces.len())
            .filter(|&k| {
                let f = &net.faces[k];
                let (a, b) = (local(f.from), local(f.to));
                a.is_some() && b.is_some() && (a, b) != (Some(usize::MAX), Some(usize::MAX))
            })
            .collect();
        let mut frozen = vec![false; net.faces.len()];
        for &k in &faces {
            frozen[k] = true;
        }
        // The network step's cells are held in the surface step: their levels are the
        // network step's to set.
        let mut held = vec![false; ncell];
        for &i in &cells {
            held[i - nodes] = true;
        }
        let surface = ExplicitSurface::new(net, nodes, &frozen)?.with_held(&held);
        let map_face = |k: Option<usize>| k.and_then(|k| faces.binary_search(&k).ok());
        let outside = |k: Option<usize>| k.filter(|k| faces.binary_search(k).is_err());
        let outer = faces
            .iter()
            .map(|&k| [outside(net.faces[k].prev), outside(net.faces[k].next)])
            .collect();
        let map_end = |e: End| match e {
            End::Volume(i) if i >= nodes => {
                End::Volume(nodes + cells.binary_search(&i).expect("an island cell"))
            }
            e => e,
        };
        let sub = Network {
            volumes: net.volumes[..nodes]
                .iter()
                .chain(cells.iter().map(|&i| &net.volumes[i]))
                .cloned()
                .collect(),
            conduits: Vec::new(),
            structures: Vec::new(),
            // Advection along a face reaches the faces beyond the island through their known
            // flows (`beyond`, set before each step); the cross terms see none there.
            faces: faces
                .iter()
                .map(|&k| {
                    let mut f = net.faces[k].clone();
                    (f.from, f.to) = (map_end(f.from), map_end(f.to));
                    f.prev = map_face(f.prev);
                    f.next = map_face(f.next);
                    f.side = f.side.map(map_face);
                    f.corner = f.corner.map(|c| c.map(map_face));
                    f
                })
                .collect(),
        };
        Ok(Self {
            surface,
            opts,
            nodes,
            cells,
            faces,
            outer,
            sub,
            held_src: Vec::new(),
        })
    }

    /// Copies the model's conduits and structures into the network step, with their ends
    /// among its volumes.
    fn refresh(&mut self, net: &Network) {
        let (nodes, cells) = (self.nodes, &self.cells);
        let map = |e: End| match e {
            End::Volume(i) if i >= nodes => End::Volume(
                nodes
                    + cells
                        .binary_search(&i)
                        .expect("every link end is a network-step cell"),
            ),
            e => e,
        };
        self.sub.conduits.clone_from(&net.conduits);
        for c in &mut self.sub.conduits {
            (c.from, c.to) = (map(c.from), map(c.to));
        }
        self.sub.structures.clone_from(&net.structures);
        for s in &mut self.sub.structures {
            (s.from, s.to) = (map(s.from), map(s.to));
        }
    }

    fn sub_state(&self, state: &State) -> State {
        let links = self.sub.conduits.len() + self.sub.structures.len();
        let nl0 = links;
        State {
            eta: state.eta[..self.nodes]
                .iter()
                .chain(self.cells.iter().map(|&i| &state.eta[i]))
                .copied()
                .collect(),
            q: state.q[..links]
                .iter()
                .chain(self.faces.iter().map(|&k| &state.q[nl0 + k]))
                .copied()
                .collect(),
            face_area: Vec::new(),
            conduit_area: state.conduit_area.clone(),
        }
    }

    /// The network step's Courant limit: the surface outside the islands sets none (its
    /// local steps keep it stable within any sync step).
    fn stable_dt(&mut self, net: &Network, state: &State, opts: &StepOptions, courant: f64) -> f64 {
        self.refresh(net);
        stable_dt(&self.sub, &self.sub_state(state), opts, courant)
    }

    fn step(
        &mut self,
        net: &Network,
        state: &mut State,
        sources: &[f64],
        dt: f64,
        opts: &StepOptions,
    ) -> Result<(inundate_hydraulics::step::StepReport, ExplicitReport), String> {
        // The surface step first, with the network step's cells held: they move within it, with
        // the network step's own rate from the last step as an extra source, and go back to
        // their levels at its end; the water their faces and sources brought them over the
        // step is then the network step's source, so the network step leaves them, and the
        // report, consistent (design Section 3).
        let mut held_net = vec![0.0; self.surface.cells()];
        let e = self.surface.advance(
            &mut state.eta,
            &mut state.q,
            &sources[self.nodes..],
            dt,
            opts.g,
            &ExplicitOptions {
                threads: opts.newton.threads,
                ..self.opts
            },
            &mut held_net,
            &self.held_src,
        );
        self.refresh(net);
        let links = self.sub.conduits.len() + self.sub.structures.len();
        for (f, out) in self.sub.faces.iter_mut().zip(&self.outer) {
            f.beyond = out.map(|k| k.map(|k| state.q[links + k]));
        }
        let mut s = self.sub_state(state);
        let before: Vec<f64> = self.cells.iter().map(|&i| state.eta[i]).collect();
        let sub_sources: Vec<f64> = sources[..self.nodes]
            .iter()
            .copied()
            .chain(self.cells.iter().map(|&i| held_net[i - self.nodes] / dt))
            .collect();
        // The network step is small (the network and its islands): threads only cost it
        // (`docs/results/explicit-surface.md`).
        let mut one = *opts;
        one.newton.threads = 1;
        // Its groups are small (a network and its islands, up to a few hundred rows): the
        // direct solver takes them all, the islands' 2D rows too (spec 5.1).
        one.newton.cg.direct_rows = NETWORK_STEP_DIRECT_ROWS;
        let mut r = step(&self.sub, &mut s, &sub_sources, dt, &one).map_err(|e| e.to_string())?;
        state.eta[..self.nodes].copy_from_slice(&s.eta[..self.nodes]);
        for (k, &i) in self.cells.iter().enumerate() {
            state.eta[i] = s.eta[self.nodes + k];
        }
        state.q[..links].copy_from_slice(&s.q[..links]);
        for (k, &f) in self.faces.iter().enumerate() {
            state.q[links + f] = s.q[links + k];
        }
        state.conduit_area = s.conduit_area;
        self.held_src.resize(self.surface.cells(), 0.0);
        for (k, &i) in self.cells.iter().enumerate() {
            let c = i - self.nodes;
            let gained =
                self.surface.cell_volume(c, state.eta[i]) - self.surface.cell_volume(c, before[k]);
            self.held_src[c] = (gained - held_net[c]) / dt;
        }
        r.boundary_inflow += e.boundary_inflow - e.boundary_outflow;
        r.boundary_outflow += e.boundary_outflow;
        r.mass_error += e.unmet_sinks;
        r.limited_links += e.limited;
        Ok((r, e))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const YARD: &str = r#"{
      "surface": {"x0": 0.0, "x1": 6.0, "y0": 0.0, "y1": 4.0, "cell_size": 1.0,
                  "manning_n": 0.02, "bed": {"type": "flat", "z": 0.0}, "initial_level": 0.2,
                  "boundaries": {"left": "wall", "right": "wall", "top": "wall", "bottom": "wall"}},
      "manholes": [{"id": "M1", "x": 3.0, "y": 2.0, "crest": 0.05, "perimeter": 1.884956,
                    "area": 0.282743, "cw": 0.5, "co": 0.6}],
      "network": {"junctions": [{"id": "M1", "invert": -2.0, "max_depth": 2.05}],
                  "outfalls": [{"id": "O1", "invert": -3.0, "type": "FREE"}],
                  "conduits": [{"id": "P1", "from": "M1", "to": "O1", "length": 100.0,
                                "D": 0.3, "n": 0.013}]},
      "duration_s": 900, "output_interval_s": 60
    }"#;

    fn accounts(csv: &str, t: &str) -> [f64; 4] {
        let mut a = [f64::NAN; 4];
        for line in csv.lines().filter(|l| l.starts_with(&format!("{t},"))) {
            let f: Vec<&str> = line.split(',').collect();
            if f[2] == "account" {
                let k = ["surface", "network", "inflow", "outflow"]
                    .iter()
                    .position(|n| *n == f[1])
                    .expect("known account");
                a[k] = f[11].parse().expect("number");
            }
        }
        a
    }

    #[test]
    fn yard_drains_to_the_crest_and_balances() {
        let mut cm = parse_coupling(YARD).expect("parses");
        assert_eq!(cm.nodes, 1);
        assert_eq!(cm.exchanges.len(), 1);
        let mut s = cm.initial_state();
        let (csv, sum) =
            simulate_coupled(&mut cm, &mut s, 10.0, 0.9, &StepOptions::default()).expect("runs");
        assert!(sum.mass_error < 1e-9, "{sum:?}");
        let [s0, n0, i0, o0] = accounts(&csv, "0");
        let [s1, n1, i1, o1] = accounts(&csv, "900");
        assert!((s0 - 24.0 * 0.2).abs() < 1e-12 && n0 == 0.0 && i0 == 0.0 && o0 == 0.0);
        let imbalance = (s1 + n1) - (s0 + n0) - (i1 - i0) + (o1 - o0);
        assert!(imbalance.abs() < 1e-9, "imbalance {imbalance}");
        // Nothing below the crest leaves; the level ends a little above it (a weir tail).
        let level = s1 / 24.0;
        assert!((0.05 - 1e-9..0.06).contains(&level), "level {level}");
        // The exchange runs from the surface into the network (negative).
        let q: f64 = csv
            .lines()
            .find(|l| l.starts_with("60,M1,exchange,"))
            .and_then(|l| l.split(',').nth(10))
            .and_then(|v| v.parse().ok())
            .expect("exchange row");
        assert!(q < 0.0, "exchange {q}");
    }

    /// With `inlet_footprint` the yard's manhole, whose 0.3 m opening is centred on a corner of
    /// four 1 m cells, exchanges with all four, a quarter each (spec 7). It drains the flat
    /// yard to the same level as the one link, balanced; the four links draw the water from
    /// four cells, so the flows on the way differ.
    #[test]
    fn a_manhole_opening_spread_over_four_cells() {
        let shares = footprint_shares(3.0, 2.0, 0.282_743, 0.0, 0.0, 1.0, 6, 4);
        assert_eq!(shares.len(), 4, "{shares:?}");
        for (_, s) in &shares {
            assert!((s - 0.25).abs() < 1e-12, "{shares:?}");
        }
        // Inside one cell: that cell, with share exactly 1.
        assert_eq!(
            footprint_shares(2.5, 1.5, 0.282_743, 0.0, 0.0, 1.0, 6, 4),
            vec![((2, 1), 1.0)]
        );
        let spread = YARD.replace(
            "\"duration_s\": 900",
            "\"duration_s\": 900, \"inlet_footprint\": true",
        );
        let run = |text: &str| {
            let mut cm = parse_coupling(text).expect("parses");
            let mut s = cm.initial_state();
            let (csv, sum) = simulate_coupled(&mut cm, &mut s, 10.0, 0.9, &StepOptions::default())
                .expect("runs");
            assert!(sum.mass_error < 1e-9, "{sum:?}");
            let q: f64 = csv
                .lines()
                .find(|l| l.starts_with("60,M1,exchange,"))
                .and_then(|l| l.split(',').nth(10))
                .and_then(|v| v.parse().ok())
                .expect("exchange row");
            (cm.exchanges[0].1.len(), q, accounts(&csv, "900"))
        };
        let (one, q1, [s1, ..]) = run(YARD);
        let (four, q4, [s4, n4, i4, o4]) = run(&spread);
        assert_eq!((one, four), (1, 4));
        let imbalance = (s4 + n4) - 24.0 * 0.2 - i4 + o4;
        assert!(imbalance.abs() < 1e-9, "imbalance {imbalance}");
        assert!(q4 < 0.0 && q1 < 0.0, "exchange {q4} and {q1}");
        assert!((s4 - s1).abs() < 1e-3 * s1, "surface {s4} against {s1}");
    }

    #[test]
    fn a_capture_curve_sets_the_intake_and_is_spread_with_the_footprint() {
        // A curve far below the weir and orifice: the intake follows it, and with the opening
        // spread over four cells each link takes a quarter of it, so the total is the same.
        let curve = r#""co": 0.6, "capture": [[0, 0], [0.5, 0.002]]"#;
        let one = YARD.replace(r#""co": 0.6"#, curve);
        let four = one.replace(
            "\"duration_s\": 900",
            "\"duration_s\": 900, \"inlet_footprint\": true",
        );
        let intake = |text: &str| {
            let mut cm = parse_coupling(text).expect("parses");
            let mut s = cm.initial_state();
            let (csv, sum) = simulate_coupled(&mut cm, &mut s, 10.0, 0.9, &StepOptions::default())
                .expect("runs");
            assert!(sum.mass_error < 1e-9, "{sum:?}");
            let q: f64 = csv
                .lines()
                .find(|l| l.starts_with("60,M1,exchange,"))
                .and_then(|l| l.split(',').nth(10))
                .and_then(|v| v.parse().ok())
                .expect("exchange row");
            (q, accounts(&csv, "60")[0])
        };
        let (q1, s1) = intake(&one);
        let (q4, s4) = intake(&four);
        let (q0, _) = intake(YARD);
        assert!(q1 < 0.0 && q4 < 0.0, "{q1} {q4}");
        // Into the manhole at no more than the curve's flow at the surface's head.
        assert!(-q1 <= 0.002 * (0.2 - 0.05) / 0.5 + 1e-12, "{q1}");
        assert!(
            q0 < q1,
            "the curve takes less than the weir and orifice: {q0} {q1}"
        );
        assert!(
            (q4 - q1).abs() < 1e-6 && (s4 - s1).abs() < 1e-6 * s1,
            "{q1} {q4} {s1} {s4}"
        );
        // Spread over a disc of 1.2 m radius: the cells under it share the same curve.
        let ring = one.replace(
            r#"[0.5, 0.002]]"#,
            r#"[0.5, 0.002]], "capture_radius": 1.2"#,
        );
        let cm = parse_coupling(&ring).expect("parses");
        assert!(cm.exchanges[0].1.len() >= 4, "{:?}", cm.exchanges);
        let (qr, _) = intake(&ring);
        assert!((qr - q1).abs() < 1e-6, "{qr} {q1}");
        let no_curve = YARD.replace(r#""co": 0.6"#, r#""co": 0.6, "capture_radius": 1.2"#);
        assert!(matches!(
            parse_coupling(&no_curve),
            Err(ModelError::Unsupported(_))
        ));
        let bad = YARD.replace(
            r#""co": 0.6"#,
            r#""co": 0.6, "capture": [[0.1, 0], [0.5, 1]]"#,
        );
        assert!(matches!(
            parse_coupling(&bad),
            Err(ModelError::Unsupported(_))
        ));
    }

    #[test]
    fn refuses_what_it_does_not_model() {
        let unknown = YARD.replace("\"duration_s\": 900", "\"duration_s\": 900, \"rain\": 1");
        assert!(matches!(
            parse_coupling(&unknown),
            Err(ModelError::Parse(_))
        ));
        let not_a_node = YARD.replace("\"id\": \"M1\", \"x\"", "\"id\": \"M9\", \"x\"");
        assert!(matches!(
            parse_coupling(&not_a_node),
            Err(ModelError::Unsupported(_))
        ));
        let uphill = YARD.replace("\"right\": \"wall\"", "\"right\": \"normal_depth\"");
        assert!(matches!(
            parse_coupling(&uphill),
            Err(ModelError::Unsupported(_))
        ));
    }
    #[test]
    fn a_run_resumed_from_a_saved_state_takes_the_same_steps() {
        let opts = StepOptions::default();
        let mut cm = parse_coupling(YARD).expect("parses");
        let mut whole = cm.initial_state();
        let (csv, sum) = simulate_coupled(&mut cm, &mut whole, 10.0, 0.9, &opts).expect("runs");
        // Every solve after a step's first has one counted cause.
        assert_eq!(
            sum.work.solves,
            sum.steps + sum.work.resolves(),
            "{:?}",
            sum.work
        );

        let mut cm = parse_coupling(YARD).expect("parses");
        let mut part = cm.initial_state();
        let save = Span {
            save_at: Some(290.0),
            ..Span::default()
        };
        let (_, first, t) =
            simulate_coupled_span(&mut cm, &mut part, 10.0, 0.9, &opts, &save).expect("runs");
        assert!(
            (t - 300.0).abs() < 1e-12,
            "stopped at the next output time, {t}"
        );
        let (t, mut part) = crate::read_state(&crate::write_state(t, &part)).expect("reads");
        let resume = Span {
            start: t,
            ..Span::default()
        };
        let mut cm = parse_coupling(YARD).expect("parses");
        let (rest_csv, rest, end) =
            simulate_coupled_span(&mut cm, &mut part, 10.0, 0.9, &opts, &resume).expect("runs");
        assert!((end - 900.0).abs() < 1e-12);
        assert_eq!(first.steps + rest.steps, sum.steps);
        let mut work = first.work;
        work.add_work(&rest.work);
        assert_eq!(work, sum.work);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&part.eta), bits(&whole.eta));
        assert_eq!(bits(&part.q), bits(&whole.q));
        assert_eq!(bits(&part.face_area), bits(&whole.face_area));
        // The rows after the save are the same, except the accounts, which count from it.
        let after = |c: &str| -> Vec<String> {
            c.lines()
                .filter(|l| {
                    l.split(',').next().and_then(|t| t.parse::<f64>().ok()) > Some(300.0)
                        && !l.contains(",account,")
                })
                .map(str::to_string)
                .collect()
        };
        assert!(!after(&csv).is_empty());
        assert_eq!(after(&rest_csv), after(&csv));
    }
}

#[cfg(test)]
mod surface_tests {
    use super::*;

    /// A sloping channel fed at its head and held at normal depth at its foot settles to
    /// uniform flow: every cell at normal depth, every face carrying the inflow.
    #[test]
    fn channel_settles_to_normal_depth() {
        let (q, n, s) = (0.2_f64, 0.03_f64, 0.001_f64);
        let hn = (n * q / s.sqrt()).powf(0.6);
        let json = format!(
            r#"{{
          "surface": {{"x0": 0.0, "x1": 200.0, "y0": 0.0, "y1": 20.0, "cell_size": 10.0,
                      "manning_n": {n}, "bed": {{"type": "plane", "z0": 1.0, "slope_x": {s}}},
                      "boundaries": {{"left": {{"type": "unit_inflow", "q": {q}}},
                                     "right": {{"type": "depth", "depth": {hn}}},
                                     "top": "wall", "bottom": "wall"}},
                      "initial_depth": {hn}, "initial_unit_discharge": [{q}, 0.0]}},
          "duration_s": 3000, "output_interval_s": 3000
        }}"#
        );
        let mut cm = parse_coupling(&json).expect("parses");
        assert_eq!(cm.nodes, 0);
        let mut st = cm.initial_state();
        let (csv, sum) =
            simulate_coupled(&mut cm, &mut st, 1.0, 0.9, &StepOptions::default()).expect("runs");
        assert!(sum.mass_error < 1e-8, "{sum:?}");
        assert!(csv.starts_with(SURFACE_HEADER));
        for (c, &z) in cm.cell_bed.iter().enumerate() {
            let h = st.eta[c] - z;
            assert!((h - hn).abs() < 1e-6 * hn, "cell {c}: {h} vs {hn}");
        }
        // Mesh x-faces carry q per metre of width.
        let nxf = (cm.grid.nx - 1) * cm.grid.ny;
        let nl0 = cm.model.net.conduits.len() + cm.model.net.structures.len();
        for k in 0..nxf {
            assert!(
                (st.q[nl0 + k] - q * 10.0).abs() < 1e-6,
                "face {k}: {}",
                st.q[nl0 + k]
            );
        }
    }

    /// Supercritical uniform flow leaves across a free edge, or across a held depth below its
    /// sequent depth, undisturbed (spec 7); a held depth above the sequent depth backs it up.
    #[test]
    fn supercritical_outflow_takes_no_low_held_depth() {
        let (q, n, s) = (0.5_f64, 0.03_f64, 0.05_f64);
        let hn = (n * q / s.sqrt()).powf(0.6);
        let fr2 = q * q / (9.81 * hn.powi(3));
        let sequent = 0.5 * hn * ((1.0 + 8.0 * fr2).sqrt() - 1.0);
        assert!(fr2 > 1.0 && sequent > 0.4, "{fr2} {sequent}");
        let run = |right: &str, explicit: bool| {
            let json = format!(
                r#"{{
              "surface": {{"x0": 0.0, "x1": 100.0, "y0": 0.0, "y1": 5.0, "cell_size": 5.0,
                          "manning_n": {n}, "bed": {{"type": "plane", "z0": 6.0, "slope_x": {s}}},
                          "boundaries": {{"left": {{"type": "unit_inflow", "q": {q}}},
                                         "right": {right}, "top": "wall", "bottom": "wall"}},
                          "initial_depth": {hn}, "initial_unit_discharge": [{q}, 0.0]}},
              "duration_s": 600, "output_interval_s": 600
            }}"#
            );
            let mut cm = parse_coupling(&json).expect("parses");
            if explicit {
                cm.explicit_surface = Some(ExplicitOptions::default());
            }
            let mut st = cm.initial_state();
            simulate_coupled(&mut cm, &mut st, 1.0, 0.9, &StepOptions::default()).expect("runs");
            let last = cm.cell_bed.len() - 1;
            st.eta[last] - cm.cell_bed[last]
        };
        for explicit in [false, true] {
            for right in [r#""free""#, r#"{"type": "depth", "depth": 0.3}"#] {
                let h = run(right, explicit);
                assert!(
                    (h - hn).abs() < 0.02 * hn,
                    "explicit {explicit}, {right}: {h} vs {hn}"
                );
            }
            let h = run(r#"{"type": "depth", "depth": 0.6}"#, explicit);
            assert!(
                h > 1.5 * hn,
                "explicit {explicit}: held 0.6 m, edge cell {h} m"
            );
        }
    }

    /// Supercritical inflow sets both depth and discharge: started dry, a frictionless flat
    /// strip fills to uniform flow at the inflow's depth, leaving across a free edge.
    #[test]
    fn supercritical_inflow_sets_depth_and_discharge() {
        let (h1, q1) = (0.2_f64, 0.7_f64);
        let json = format!(
            r#"{{
          "surface": {{"x0": 0.0, "x1": 50.0, "y0": 0.0, "y1": 1.0, "cell_size": 1.0,
                      "manning_n": 0.0, "bed": {{"type": "flat", "z": 0.0}},
                      "boundaries": {{"left": {{"type": "supercritical_inflow", "q": {q1},
                                               "depth": {h1}}},
                                     "right": "free", "top": "wall", "bottom": "wall"}}}},
          "duration_s": 120, "output_interval_s": 120
        }}"#
        );
        for explicit in [false, true] {
            let mut cm = parse_coupling(&json).expect("parses");
            if explicit {
                cm.explicit_surface = Some(ExplicitOptions::default());
            }
            let mut st = cm.initial_state();
            simulate_coupled(&mut cm, &mut st, 0.5, 0.9, &StepOptions::default()).expect("runs");
            for (c, &z) in cm.cell_bed.iter().enumerate() {
                let h = st.eta[c] - z;
                assert!(
                    (h - h1).abs() < 0.01 * h1,
                    "explicit {explicit}, cell {c}: {h}"
                );
            }
        }
    }

    /// A standing jump started half a cell off its place (Bélanger, Fr 2.5). With the flow area
    /// at the higher level, the explicit surface with four tiers drains the cell ahead of the
    /// jump to a spurious steady state; with the upwind depth (spec 4.3) no cell ahead of the
    /// jump falls below the inflow depth, on either surface, and the flow stays steady.
    #[test]
    fn upwind_face_depth_keeps_the_cell_ahead_of_a_jump() {
        let (h1, fr) = (0.2_f64, 2.5_f64);
        let q1 = fr * (9.81 * h1).sqrt() * h1;
        let h2 = 0.5 * h1 * ((1.0 + 8.0 * fr * fr).sqrt() - 1.0);
        let json = format!(
            r#"{{
          "surface": {{"x0": 0.0, "x1": 100.0, "y0": 0.0, "y1": 0.5, "cell_size": 0.5,
                      "manning_n": 0.0, "bed": {{"type": "flat", "z": 0.0}},
                      "boundaries": {{"left": {{"type": "supercritical_inflow", "q": {q1},
                                               "depth": {h1}}},
                                     "right": {{"type": "depth", "depth": {h2}}},
                                     "top": "wall", "bottom": "wall"}},
                      "initial_level_x": [[0.0, {h1}], [50.25, {h1}], [50.250000001, {h2}],
                                          [100.0, {h2}]],
                      "initial_unit_discharge": [{q1}, 0.0]}},
          "duration_s": 200, "output_interval_s": 10
        }}"#
        );
        let lowest = |upwind: bool, explicit: bool| {
            let mut cm = parse_coupling(&json).expect("parses");
            if explicit {
                cm.explicit_surface = Some(ExplicitOptions {
                    upwind_depth: upwind,
                    ..ExplicitOptions::default()
                });
            }
            let opts = StepOptions {
                upwind_face_depth: upwind,
                ..StepOptions::default()
            };
            let mut st = cm.initial_state();
            simulate_coupled(&mut cm, &mut st, 1.0, 0.9, &opts).expect("runs");
            (0..cm.cell_bed.len())
                .map(|c| st.eta[c] - cm.cell_bed[c])
                .fold(f64::INFINITY, f64::min)
        };
        assert!(
            lowest(false, true) < 0.15,
            "the spurious state this test guards against"
        );
        for explicit in [false, true] {
            let h = lowest(true, explicit);
            assert!(h > 0.99 * h1, "explicit {explicit}: lowest depth {h}");
        }
    }

    #[test]
    fn refuses_bad_boundaries() {
        let base = r#"{"surface": {"x0": 0.0, "x1": 20.0, "y0": 0.0, "y1": 20.0, "cell_size": 10.0,
            "manning_n": 0.03, "bed": {"type": "flat", "z": 0.0},
            "boundaries": {"left": LEFT, "right": "wall", "top": "wall", "bottom": "wall"}},
            "duration_s": 10, "output_interval_s": 10}"#;
        for left in [
            r#"{"type": "level"}"#,
            r#"{"type": "level", "level": 1.0, "depth": 1.0}"#,
            r#"{"type": "unit_inflow"}"#,
            r#""moat""#,
            r#"{"type": "depth", "depth": 1.0, "speed": 2.0}"#,
            r#"{"type": "free", "depth": 1.0}"#,
            r#"{"type": "supercritical_inflow", "q": 1.0}"#,
            r#"{"type": "supercritical_inflow", "depth": 1.0}"#,
        ] {
            let json = base.replace("LEFT", left);
            assert!(parse_coupling(&json).is_err(), "{left} should be refused");
        }
        assert!(
            parse_coupling(&base.replace("LEFT", r#"{"type": "level", "level": 1.0}"#)).is_ok()
        );
    }
}

#[cfg(test)]
mod strip_tests {
    use super::*;

    /// A strip one cell wide: a dam break conserves its water exactly, starts from the level
    /// profile, and writes the 1D contract.
    #[test]
    fn dam_break_strip_conserves_and_writes_1d_rows() {
        let json = r#"{
          "surface": {"x0": 0.0, "x1": 200.0, "y0": 0.0, "y1": 5.0, "cell_size": 5.0,
                      "manning_n": 0.0, "bed": {"type": "flat", "z": 0.0},
                      "boundaries": {"left": "wall", "right": "wall", "top": "wall",
                                     "bottom": "wall"},
                      "initial_level_x": [[0.0, 1.0], [100.0, 1.0], [100.000001, -1.0],
                                          [200.0, -1.0]]},
          "duration_s": 20, "output_interval_s": 10
        }"#;
        let mut cm = parse_coupling(json).expect("parses");
        let mut st = cm.initial_state();
        let v0: f64 = cm.stored(&st).1;
        assert!((v0 - 100.0 * 5.0).abs() < 1e-9, "{v0}");
        let (csv, sum) =
            simulate_coupled(&mut cm, &mut st, 1.0, 0.9, &StepOptions::default()).expect("runs");
        assert!(sum.mass_error < 1e-9, "{sum:?}");
        assert!((cm.stored(&st).1 - v0).abs() < 1e-9);
        assert!(csv.starts_with(STRIP_HEADER));
        assert_eq!(csv.lines().count(), 1 + 2 * 40);
        // Water has moved past the dam.
        assert!(st.eta[25] > 0.0, "{}", st.eta[25]);
    }

    #[test]
    fn strip_sides_must_be_walls() {
        let json = r#"{
          "surface": {"x0": 0.0, "x1": 20.0, "y0": 0.0, "y1": 5.0, "cell_size": 5.0,
                      "manning_n": 0.0, "bed": {"type": "flat", "z": 0.0},
                      "boundaries": {"left": "wall", "right": "wall", "top": {"type": "level",
                                     "level": 1.0}, "bottom": "wall"}},
          "duration_s": 1, "output_interval_s": 1
        }"#;
        assert!(parse_coupling(json).is_err());
    }
}

#[cfg(test)]
mod hydrograph_tests {
    use super::*;

    /// A hydrograph entering through part of an edge: the stored volume is its exact
    /// integral, and only the cells in the span receive it.
    #[test]
    fn edge_hydrograph_volume_is_exact() {
        let json = r#"{
          "surface": {"x0": 0.0, "x1": 100.0, "y0": 0.0, "y1": 100.0, "cell_size": 10.0,
                      "manning_n": 0.05, "bed": {"type": "flat", "z": 0.0},
                      "boundaries": {"left": {"type": "inflow", "span": [40.0, 60.0],
                                              "series": [[0, 0], [60, 2], [120, 2], [180, 0]]},
                                     "right": "wall", "top": "wall", "bottom": "wall"}},
          "duration_s": 300, "output_interval_s": 300
        }"#;
        let mut cm = parse_coupling(json).expect("parses");
        assert_eq!(cm.cell_hydrographs.len(), 2);
        assert!(
            cm.cell_hydrographs
                .iter()
                .all(|(c, share, _)| *share == 0.5 && c % 10 == 0)
        );
        let mut st = cm.initial_state();
        let (_, sum) =
            simulate_coupled(&mut cm, &mut st, 1.0, 0.9, &StepOptions::default()).expect("runs");
        // 60 s ramp to 2, 60 s at 2, 60 s ramp down: 60 + 120 + 60 = 240 m³.
        assert!((sum.inflow - 240.0).abs() < 1e-9, "{}", sum.inflow);
        assert!((cm.stored(&st).1 - 240.0).abs() < 1e-8);
    }
}

#[cfg(test)]
mod terrain_tests {
    use super::*;

    /// A fresh directory for one test's files.
    fn dir(name: &str) -> std::path::PathBuf {
        let d =
            std::env::temp_dir().join(format!("inundate-terrain-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).expect("temp dir");
        d
    }

    /// An ESRI ASCII grid of `f(x, y)` at pixel centres, rows from the north.
    fn ascii(
        nc: usize,
        nr: usize,
        x0: f64,
        y0: f64,
        s: f64,
        f: impl Fn(f64, f64) -> f64,
    ) -> String {
        let mut t = format!(
            "ncols {nc}\nnrows {nr}\nxllcorner {x0}\nyllcorner {y0}\ncellsize {s}\nNODATA_value -9999\n"
        );
        for r in (0..nr).rev() {
            #[allow(clippy::cast_precision_loss)]
            let row: Vec<String> = (0..nc)
                .map(|c| {
                    format!(
                        "{:e}",
                        f(x0 + (c as f64 + 0.5) * s, y0 + (r as f64 + 0.5) * s)
                    )
                })
                .collect();
            let _ = writeln!(t, "{}", row.join(" "));
        }
        t
    }

    /// A tilted yard with a manhole, its bed given by a formula or read from a grid.
    fn yard(bed: &str, n: &str, extra: &str) -> String {
        format!(
            r#"{{
          "surface": {{"x0": 0.0, "x1": 6.0, "y0": 0.0, "y1": 4.0, "cell_size": 1.0, "sub": 2,
                      "manning_n": {n}, "bed": {bed}, "initial_level": 0.2,
                      "boundaries": {{"left": "wall", "right": "wall", "top": "wall",
                                      "bottom": "wall"}}}},
          "manholes": [{{"id": "M1", "x": 3.0, "y": 2.0, "crest": 0.05, "perimeter": 1.884956,
                        "area": 0.282743, "cw": 0.5, "co": 0.6}}],
          {extra}
          "duration_s": 600, "output_interval_s": 60
        }}"#
        )
    }

    const NETWORK: &str = r#""network": {"junctions": [{"id": "M1", "invert": -2.0, "max_depth": 2.05}],
                  "outfalls": [{"id": "O1", "invert": -3.0, "type": "FREE"}],
                  "conduits": [{"id": "P1", "from": "M1", "to": "O1", "length": 100.0,
                                "D": 0.3, "n": 0.013}]},"#;

    const PLANE: &str = r#"{"type": "plane", "z0": 0.1, "slope_x": 0.01, "slope_y": -0.005}"#;
    fn plane(x: f64, y: f64) -> f64 {
        0.1 - 0.01 * x + 0.005 * y
    }

    fn run(cm: &mut CoupledModel) -> (String, CoupledSummary) {
        let mut s = cm.initial_state();
        simulate_coupled(cm, &mut s, 5.0, 0.9, &StepOptions::default()).expect("runs")
    }

    /// A bed read from a grid of the formula's pixel values, and a Manning's n grid of one
    /// value, build the same model as the formula and the value: the same run to round-off.
    #[test]
    fn grids_reproduce_the_formulas() {
        let d = dir("same");
        std::fs::write(d.join("bed.asc"), ascii(12, 8, 0.0, 0.0, 0.5, plane)).expect("write");
        std::fs::write(d.join("n.asc"), ascii(6, 4, 0.0, 0.0, 1.0, |_, _| 0.03)).expect("write");
        let mut a = parse_coupling(&yard(PLANE, "0.03", NETWORK)).expect("parses");
        let grids = yard(
            r#"{"type": "ascii_grid", "path": "bed.asc"}"#,
            r#"{"ascii_grid": "n.asc"}"#,
            NETWORK,
        );
        let mut b = parse_coupling_in(&grids, &d).expect("parses");
        for (x, y) in a.cell_bed.iter().zip(&b.cell_bed) {
            assert!((x - y).abs() < 1e-12, "{x} {y}");
        }
        let ((_, sa), (_, sb)) = (run(&mut a), run(&mut b));
        assert_eq!(sa.steps, sb.steps);
        assert!((sa.outflow - sb.outflow).abs() < 1e-9 * sa.outflow.abs().max(1.0));
        let (va, vb) = (a.stored(&a.initial_state()), b.stored(&b.initial_state()));
        assert!((va.1 - vb.1).abs() < 1e-9 && va.0 == vb.0);
        assert!(sa.mass_error < 1e-9 && sb.mass_error < 1e-9);
    }

    /// Grids that do not fit the surface are refused rather than resampled.
    #[test]
    fn refuses_grids_that_do_not_fit() {
        let d = dir("refuse");
        let bed = r#"{"type": "ascii_grid", "path": "bed.asc"}"#;
        let cases = [
            ascii(12, 8, 0.0, 0.0, 1.0 / 3.0, plane), // pixels not the subgrid's
            ascii(13, 9, 0.25, 0.25, 0.5, plane),     // not aligned with the cells
            ascii(12, 8, 0.0, 0.0, 0.5, |x, y| {
                if x > 5.0 && y < 1.0 { -9999.0 } else { 0.0 }
            }),
            ascii(11, 8, 0.0, 0.0, 0.5, plane), // does not cover the surface
        ];
        for (k, c) in cases.iter().enumerate() {
            std::fs::write(d.join("bed.asc"), c).expect("write");
            let r = parse_coupling_in(&yard(bed, "0.03", NETWORK), &d);
            assert!(
                matches!(r, Err(ModelError::Unsupported(_))),
                "case {k}: {:?}",
                r.err()
            );
        }
        std::fs::write(d.join("n.asc"), ascii(12, 8, 0.0, 0.0, 0.5, |_, _| 0.03)).expect("write");
        let r = parse_coupling_in(&yard(PLANE, r#"{"ascii_grid": "n.asc"}"#, NETWORK), &d);
        assert!(
            matches!(r, Err(ModelError::Unsupported(_))),
            "{:?}",
            r.err()
        );
        let r = parse_coupling_in(
            &yard(PLANE, r#"{"ascii_grid": "missing.asc"}"#, NETWORK),
            &d,
        );
        assert!(matches!(r, Err(ModelError::Parse(_))), "{:?}", r.err());
    }

    /// An outflow point drains a flat pond as sheet flow, A dh/dt = −c h^(5/3) with
    /// c = w √S / n, whose solution is h = (h0^(−2/3) + 2ct / 3A)^(−3/2).
    #[test]
    fn outflow_point_drains_by_sheet_flow() {
        let (w, s, n, h0, area) = (0.2_f64, 0.004_f64, 0.05_f64, 0.3_f64, 200.0_f64);
        let json = format!(
            r#"{{
          "surface": {{"x0": 0.0, "x1": 20.0, "y0": 0.0, "y1": 10.0, "cell_size": 10.0,
                      "manning_n": {n}, "bed": {{"type": "flat", "z": 1.0}},
                      "initial_level": {},
                      "boundaries": {{"left": "wall", "right": "wall", "top": "wall",
                                      "bottom": "wall"}}}},
          "outflows": [{{"x": 12.0, "y": 3.0, "width": {w}, "slope": {s}}}],
          "duration_s": 3600, "output_interval_s": 3600
        }}"#,
            1.0 + h0
        );
        let mut cm = parse_coupling(&json).expect("parses");
        assert_eq!(cm.boundary_links.len(), 1);
        let v0 = cm.stored(&cm.initial_state()).1;
        let mut st = cm.initial_state();
        let (_, sum) =
            simulate_coupled(&mut cm, &mut st, 1.0, 0.9, &StepOptions::default()).expect("runs");
        let v1 = cm.stored(&st).1;
        assert!(
            ((v0 - v1) - sum.outflow).abs() < 1e-9 * v0,
            "{v0} {v1} {}",
            sum.outflow
        );
        let c = w * s.sqrt() / n;
        let h = (h0.powf(-2.0 / 3.0) + 2.0 * c * 3600.0 / (3.0 * area)).powf(-1.5);
        // The outlet is narrow beside two wide cells, so the pond stays level as it drains:
        // only the time step and the small slope towards the outlet cell separate it from the
        // ODE.
        let got = v1 / area;
        assert!((got - h).abs() < 1e-3 * h, "depth {got} against {h}");
        let bad = json.replace("\"width\": 0.2", "\"width\": 0");
        assert!(matches!(
            parse_coupling(&bad),
            Err(ModelError::Unsupported(_))
        ));
        let outside = json.replace("\"x\": 12.0", "\"x\": 21.0");
        assert!(matches!(
            parse_coupling(&outside),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// Rain on the surface (spec 7): each gage's step-function intensity on each cell's share
    /// of plan area, all of it stored on a closed, flat surface and counted as inflow.
    #[test]
    fn rain_falls_on_the_weighted_cells() {
        let d = dir("rain");
        // Half of every cell to the first gage; the second rains on the east half only.
        std::fs::write(d.join("w1.asc"), ascii(6, 4, 0.0, 0.0, 1.0, |_, _| 0.5)).expect("write");
        std::fs::write(
            d.join("w2.asc"),
            ascii(6, 4, 0.0, 0.0, 1.0, |x, _| if x > 3.0 { 0.25 } else { 0.0 }),
        )
        .expect("write");
        let json = r#"{
          "surface": {"x0": 0.0, "x1": 6.0, "y0": 0.0, "y1": 4.0, "cell_size": 1.0,
                      "manning_n": 0.03, "bed": {"type": "flat", "z": 1.0},
                      "boundaries": {"left": "wall", "right": "wall", "top": "wall",
                                     "bottom": "wall"}},
          "rain": [{"series": [[0, 1e-5], [300, 2e-5], [450, 0]], "weights": "w1.asc"},
                   {"series": [[100, 4e-5], [200, 0]], "weights": "w2.asc"}],
          "duration_s": 600, "output_interval_s": 60
        }"#;
        let mut cm = parse_coupling_in(json, &d).expect("parses");
        let mut s = cm.initial_state();
        let (_, sum) =
            simulate_coupled(&mut cm, &mut s, 5.0, 0.9, &StepOptions::default()).expect("runs");
        let (_, surface) = cm.stored(&s);
        let want = 24.0 * 0.5 * (300.0 * 1e-5 + 150.0 * 2e-5) + 12.0 * 0.25 * 100.0 * 4e-5;
        assert!((surface - want).abs() < 1e-12, "{surface} against {want}");
        assert!(
            (sum.inflow - want).abs() < 1e-12,
            "{} against {want}",
            sum.inflow
        );
        for bad in [
            json.replace("[450, 0]", "[250, 0]"),
            json.replace("1e-5]", "-1e-5]"),
        ] {
            assert!(matches!(
                parse_coupling_in(&bad, &d),
                Err(ModelError::Unsupported(_))
            ));
        }
        std::fs::write(d.join("w3.asc"), ascii(6, 4, 0.0, 0.0, 1.0, |_, _| 1.5)).expect("write");
        assert!(matches!(
            parse_coupling_in(&json.replace("w1.asc", "w3.asc"), &d),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// An outfall onto the surface (spec 7) empties into the cell holding it, so nothing
    /// leaves the model; and a pump switched on by a control rule (spec 6.2) runs in a coupled
    /// model: no water reaches the surface before the rule's time.
    #[test]
    fn outfall_onto_the_surface_and_a_control_rule() {
        let d = dir("outfall");
        std::fs::write(
            d.join("net.inp"),
            "[OPTIONS]\nFLOW_UNITS CMS\nFLOW_ROUTING DYNWAVE\nSTART_DATE 01/01/2000\nSTART_TIME 00:00\n\
             END_DATE 01/01/2000\nEND_TIME 00:10\nRULE_STEP 0:00:10\n\
             [JUNCTIONS]\nM1 -2.0 10 0 0 0\nJ2 -2.5 2.5 0 0 0\n\
             [OUTFALLS]\nO1 -3.0 FREE NO\n\
             [PUMPS]\nPU1 M1 J2 PC OFF 0 0\n\
             [CURVES]\nPC PUMP2 0 0.01\nPC 5 0.01\n\
             [CONDUITS]\nP1 J2 O1 50.0 0.013 0 0 0 0\n\
             [XSECTIONS]\nP1 CIRCULAR 0.3 0 0 0 1\n\
             [INFLOWS]\nM1 FLOW \"\" FLOW 1.0 1.0 0.01\n\
             [CONTROLS]\nRULE R1\nIF SIMULATION TIME > 0.0833333333\nTHEN PUMP PU1 STATUS = ON\n",
        )
        .expect("write");
        let json = r#"{
          "surface": {"x0": 0.0, "x1": 6.0, "y0": 0.0, "y1": 4.0, "cell_size": 1.0,
                      "manning_n": 0.03, "bed": {"type": "flat", "z": -3.5},
                      "boundaries": {"left": "wall", "right": "wall", "top": "wall",
                                     "bottom": "wall"}},
          "network_inp": "net.inp",
          "surface_outfalls": [{"id": "O1", "x": 5.5, "y": 0.5}],
          "duration_s": 600, "output_interval_s": 60
        }"#;
        let mut cm = parse_coupling_in(json, &d).expect("parses");
        assert!(cm.controls.is_some());
        assert!(cm.model.outfalls.is_empty());
        let mut s = cm.initial_state();
        let span = Span {
            end: Some(300.0),
            ..Span::default()
        };
        let (_, _, t) =
            simulate_coupled_span(&mut cm, &mut s, 5.0, 0.9, &StepOptions::default(), &span)
                .expect("runs");
        assert!((t - 300.0).abs() < 1e-9);
        assert_eq!(
            cm.stored(&s).1,
            0.0,
            "no water on the surface before the pump starts"
        );
        let span = Span {
            start: 300.0,
            ..Span::default()
        };
        let (_, sum, _) =
            simulate_coupled_span(&mut cm, &mut s, 5.0, 0.9, &StepOptions::default(), &span)
                .expect("runs");
        let (network, surface) = cm.stored(&s);
        assert!(surface > 0.5, "surface {surface} m³");
        assert_eq!(sum.outflow, 0.0);
        assert!(sum.mass_error < 1e-9, "{sum:?}");
        // All the inflow since the rule fired is in the network or on the surface.
        assert!(
            (network + surface - 6.0).abs() < 1e-6,
            "{network} + {surface}"
        );
        let unknown = json.replace("\"id\": \"O1\"", "\"id\": \"M1\"");
        assert!(matches!(
            parse_coupling_in(&unknown, &d),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// A level boundary that varies in time (spec 7): a flat basin behind it follows the
    /// level as it rises slowly and falls back, on both surfaces.
    #[test]
    fn a_level_series_at_an_edge_fills_and_drains_the_basin() {
        let json = r#"{
          "surface": {"x0": 0.0, "x1": 50.0, "y0": 0.0, "y1": 20.0, "cell_size": 5.0,
                      "manning_n": 0.03, "bed": {"type": "flat", "z": 0.0},
                      "initial_level": 0.5,
                      "boundaries": {"left": {"type": "level",
                                              "series": [[0, 0.5], [600, 1.0], [1200, 0.5]]},
                                     "right": "wall", "top": "wall", "bottom": "wall"}},
          "duration_s": 1800, "output_interval_s": 600
        }"#;
        for explicit in [false, true] {
            let mut cm = parse_coupling(json).expect("parses");
            assert_eq!(cm.edge_levels.len(), 4, "one face per edge cell");
            if explicit {
                cm.explicit_surface = Some(ExplicitOptions::default());
            }
            let mut s = cm.initial_state();
            let at = |cm: &mut CoupledModel, s: &mut State, start: f64, end: f64| {
                let span = Span {
                    start,
                    end: Some(end),
                    ..Span::default()
                };
                simulate_coupled_span(cm, s, 5.0, 0.9, &StepOptions::default(), &span)
                    .expect("runs");
                cm.stored(s).1 / (50.0 * 20.0)
            };
            let high = at(&mut cm, &mut s, 0.0, 600.0);
            assert!(
                (high - 1.0).abs() < 0.02,
                "explicit {explicit}: {high} m at 600 s"
            );
            let low = at(&mut cm, &mut s, 600.0, 1800.0);
            assert!(
                (low - 0.5).abs() < 0.02,
                "explicit {explicit}: {low} m at 1800 s"
            );
        }
        let both = json.replace("\"series\"", "\"level\": 1.0, \"series\"");
        assert!(matches!(
            parse_coupling(&both),
            Err(ModelError::Unsupported(_))
        ));
    }

    /// A network read from an EPA SWMM file builds the same coupled model as the same
    /// network given in the coupling file, and a coupled node's own flooding is closed:
    /// its overflow goes to the surface through the manhole.
    #[test]
    fn network_from_an_inp_file() {
        let d = dir("inp");
        std::fs::write(
            d.join("net.inp"),
            "[OPTIONS]\nFLOW_UNITS CMS\nFLOW_ROUTING DYNWAVE\nSTART_DATE 01/01/2000\nSTART_TIME 00:00\n\
             END_DATE 01/01/2000\nEND_TIME 00:10\n\
             [JUNCTIONS]\nM1 -2.0 2.05 0 0 0\n\
             [OUTFALLS]\nO1 -3.0 FREE NO\n\
             [CONDUITS]\nP1 M1 O1 100.0 0.013 0 0 0 0\n\
             [XSECTIONS]\nP1 CIRCULAR 0.3 0 0 0 1\n",
        )
        .expect("write");
        let mut a = parse_coupling(&yard(PLANE, "0.03", NETWORK)).expect("parses");
        let from_inp = yard(PLANE, "0.03", r#""network_inp": "net.inp","#);
        let mut b = parse_coupling_in(&from_inp, &d).expect("parses");
        assert_eq!(a.nodes, b.nodes);
        assert!(b.model.net.structures.iter().all(|s| !matches!(
            s.kind,
            StructureKind::Outlet { c, .. } if c == super::super::inp::FLOOD_CONDUCTANCE
        )));
        let ((ca, sa), (cb, sb)) = (run(&mut a), run(&mut b));
        assert!(sb.mass_error < 1e-9, "{sb:?}");
        let last = |csv: &str| -> f64 {
            csv.lines()
                .find(|l| l.starts_with("600,M1,exchange,"))
                .and_then(|l| l.split(',').nth(10))
                .and_then(|v| v.parse().ok())
                .expect("exchange row")
        };
        assert!(
            (last(&ca) - last(&cb)).abs() < 1e-6,
            "{} {}",
            last(&ca),
            last(&cb)
        );
        assert!((sa.outflow - sb.outflow).abs() < 1e-6 * sa.outflow.max(1.0));
        let both = from_inp.replace("\"network_inp\"", &format!("{NETWORK} \"network_inp\""));
        assert!(matches!(
            parse_coupling_in(&both, &d),
            Err(ModelError::Unsupported(_))
        ));
    }
}

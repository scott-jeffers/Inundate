//! One semi-implicit time step on a volume–link network (design spec Sections 4.1–4.2).
//!
//! Stage 1a scope: circular conduits as links, the local-inertial momentum model (no advection
//! term; spec 4.3 option 2), fixed-head boundaries and point sources. The full-momentum
//! advection of spec 4.3 option 1, structures and other cross-sections come in Stage 1b.
//!
//! **Provisional choice, to be fixed by the Stage 1b sub-spec:** a link's flow area at time `n`
//! is the circular-segment area at the depth of the *upwind* volume's level above the link's
//! invert at that upwind end. In uniform flow this gives the exact Manning normal depth.

use crate::newton::{Edge, NewtonOptions, NewtonStats, SolveError, solve};
use inundate_geom::{VolumeFn, circle_area, circle_perimeter};

/// Standard gravity, m/s² (the value Benchmark1D2D's references use).
pub const STANDARD_GRAVITY: f64 = 9.806_65;

/// One end of a link.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum End {
    /// A volume, by index.
    Volume(usize),
    /// A fixed-head boundary at this level, m.
    Head(f64),
}

/// A circular conduit joining `from` to `to`. Positive flow runs from `from` to `to`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conduit {
    /// Upstream end (by convention, not necessarily higher).
    pub from: End,
    /// Downstream end.
    pub to: End,
    /// Diameter, m.
    pub d: f64,
    /// Length, m.
    pub length: f64,
    /// Manning's n, s/m^(1/3).
    pub n: f64,
    /// Invert at the `from` end, m.
    pub z_from: f64,
    /// Invert at the `to` end, m.
    pub z_to: f64,
}

/// Settings for [`step`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepOptions {
    /// Implicitness `θ`. Only `θ = 1` is accepted unless `experimental_theta` is set: with
    /// `θ < 1` and wetting and drying, Stage 1a produces spurious flows (spec 4.1).
    pub theta: f64,
    /// Allow `θ ∈ [1/2, 1)` for research on the open issue of spec 4.1. Never for real runs.
    pub experimental_theta: bool,
    /// Gravity, m/s².
    pub g: f64,
    /// Nonlinear solver settings.
    pub newton: NewtonOptions,
}

impl Default for StepOptions {
    fn default() -> Self {
        Self {
            theta: 1.0,
            experimental_theta: false,
            g: STANDARD_GRAVITY,
            newton: NewtonOptions::default(),
        }
    }
}

/// The network: volumes and the conduits between them.
#[derive(Debug, Clone, PartialEq)]
pub struct Network {
    /// Volume functions, one per volume.
    pub volumes: Vec<VolumeFn>,
    /// Conduits.
    pub conduits: Vec<Conduit>,
}

/// The state at one time level.
#[derive(Debug, Clone, PartialEq)]
pub struct State {
    /// Water level of each volume, m.
    pub eta: Vec<f64>,
    /// Flow in each conduit, m³/s, positive from `from` to `to`.
    pub q: Vec<f64>,
}

/// What one step did.
#[derive(Debug, Clone, PartialEq)]
pub struct StepReport {
    /// Nonlinear solver statistics.
    pub newton: NewtonStats,
    /// Volume that entered from fixed-head boundaries during the step, m³ (negative = left).
    pub boundary_inflow: f64,
    /// `ΣV(η^{n+1}) − ΣV(η^n) − Δt ΣP − boundary_inflow`, m³: the step's mass error.
    pub mass_error: f64,
}

/// Advances `state` by `dt` seconds with point inflows `sources` (m³/s per volume).
///
/// # Errors
///
/// [`SolveError`] from the water-level solve, or `BadInput` for inconsistent sizes. On error
/// `state` is unchanged.
pub fn step(
    net: &Network,
    state: &mut State,
    sources: &[f64],
    dt: f64,
    opts: &StepOptions,
) -> Result<StepReport, SolveError> {
    let nv = net.volumes.len();
    let nl = net.conduits.len();
    if state.eta.len() != nv || state.q.len() != nl || sources.len() != nv {
        return Err(SolveError::BadInput(
            "state, sources and network sizes disagree".into(),
        ));
    }
    if !(dt > 0.0 && dt.is_finite()) {
        return Err(SolveError::BadInput("need a positive, finite dt".into()));
    }
    let theta_ok =
        opts.theta == 1.0 || (opts.experimental_theta && (0.5..1.0).contains(&opts.theta));
    if !theta_ok {
        return Err(SolveError::BadInput(
            "theta must be 1 (theta < 1 gives spurious flows with wetting and drying: spec 4.1)"
                .into(),
        ));
    }
    let (theta, g) = (opts.theta, opts.g);
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };

    // Momentum coefficients: Q^{n+1} = G − θ Δt c (η_to − η_from).
    // A link that is dry at time n carries no flow in this step, explicit part included:
    // its old flow is taken as zero (`q_old`). Both ends see the same flux, so mass is
    // conserved, and a volume isolated by dry links receives no explicit flux.
    let mut big_g = vec![0.0; nl];
    let mut c = vec![0.0; nl];
    let mut q_old = vec![0.0; nl];
    for (j, k) in net.conduits.iter().enumerate() {
        let (eta_f, eta_t) = (level(k.from), level(k.to));
        let q = state.q[j];
        let from_upwind = q > 0.0 || (q == 0.0 && eta_f >= eta_t);
        let h = if from_upwind {
            eta_f - k.z_from
        } else {
            eta_t - k.z_to
        };
        let area = circle_area(k.d, h);
        if area <= 0.0 {
            continue; // dry link: no flow, no conductance
        }
        q_old[j] = q;
        let r = area / circle_perimeter(k.d, h);
        let u = q / area;
        let gamma = g * k.n * k.n * u.abs() / r.powf(4.0 / 3.0);
        let denom = 1.0 + dt * gamma;
        c[j] = g * area / (k.length * denom);
        big_g[j] = (q - g * dt * (1.0 - theta) * area / k.length * (eta_t - eta_f)) / denom;
    }

    // The water-level system V(η) + T η = b.
    let mut b: Vec<f64> = (0..nv)
        .map(|i| net.volumes[i].volume(state.eta[i]) + dt * sources[i])
        .collect();
    let mut anchors = Vec::new();
    let mut edges = Vec::new();
    for (j, k) in net.conduits.iter().enumerate() {
        let w = theta * theta * dt * dt * c[j];
        let explicit = theta * dt * big_g[j] + (1.0 - theta) * dt * q_old[j];
        match (k.from, k.to) {
            (End::Volume(a), End::Volume(bb)) => {
                b[a] -= explicit;
                b[bb] += explicit;
                edges.push(Edge { a, b: bb, w });
            }
            (End::Volume(a), End::Head(hh)) => {
                b[a] -= explicit;
                anchors.push((a, w, hh));
            }
            (End::Head(hh), End::Volume(bb)) => {
                b[bb] += explicit;
                anchors.push((bb, w, hh));
            }
            (End::Head(_), End::Head(_)) => {
                return Err(SolveError::BadInput(format!(
                    "conduit {j} joins two boundaries"
                )));
            }
        }
    }

    let v_old: f64 = (0..nv).map(|i| net.volumes[i].volume(state.eta[i])).sum();
    let mut eta = state.eta.clone();
    let newton = solve(&net.volumes, &edges, &anchors, &b, &mut eta, &opts.newton)?;

    // New flows, and the volume exchanged with boundaries.
    let mut q_new = vec![0.0; nl];
    let mut boundary_inflow = 0.0;
    for (j, k) in net.conduits.iter().enumerate() {
        let lev = |e: End| match e {
            End::Volume(i) => eta[i],
            End::Head(h) => h,
        };
        q_new[j] = big_g[j] - theta * dt * c[j] * (lev(k.to) - lev(k.from));
        let moved = dt * (theta * q_new[j] + (1.0 - theta) * q_old[j]);
        match (k.from, k.to) {
            (End::Head(_), End::Volume(_)) => boundary_inflow += moved,
            (End::Volume(_), End::Head(_)) => boundary_inflow -= moved,
            _ => {}
        }
    }
    let v_new: f64 = (0..nv).map(|i| net.volumes[i].volume(eta[i])).sum();
    let mass_error = v_new - v_old - dt * sources.iter().sum::<f64>() - boundary_inflow;
    state.eta = eta;
    state.q = q_new;
    Ok(StepReport {
        newton,
        boundary_inflow,
        mass_error,
    })
}

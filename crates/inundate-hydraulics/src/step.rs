//! One semi-implicit time step on a volume–link network (design spec Sections 4.1–4.2).
//!
//! Stage 1a scope: circular conduits as links, full momentum with explicit conservative
//! advection (the default) or local inertial, implicit friction, fixed-head boundaries and
//! point sources. Structures and other cross-sections come in Stage 1b.
//!
//! Link geometry (spec 3.1): a link is dry when its upwind end is dry. Otherwise its flow area
//! and hydraulic radius are taken at the mean of its two end depths (each end's level above
//! that end's invert). Advection is `Δt (Q²/A_to − Q²/A_from) / L` with the end areas, at time
//! `n`. These choices were measured on Benchmark1D2D A1D-005; see spec 4.3.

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

/// The momentum model (spec 4.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Momentum {
    /// Full momentum: local inertia, explicit conservative advection, gravity, friction.
    Full,
    /// Local inertial: no advection term.
    LocalInertial,
}

/// Settings for [`step`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepOptions {
    /// Implicitness `θ`. Only `θ = 1` is accepted unless `experimental_theta` is set. Without
    /// the explicit-outflow limiter, `θ < 1` failed under wetting and drying; with it, the
    /// random-network sweep is clean. Admitting `θ < 1` awaits review (spec 4.1).
    pub theta: f64,
    /// Allow `θ ∈ [1/2, 1)` for research (spec 4.1). Not for engineering runs until reviewed.
    pub experimental_theta: bool,
    /// Momentum model.
    pub momentum: Momentum,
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
            momentum: Momentum::Full,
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
    /// Largest advective Courant number `|u| Δt / L` over the links at time `n`.
    pub max_courant: f64,
    /// Links whose explicit flux the outflow limiter scaled down this step.
    pub limited_links: usize,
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
            "theta must be 1; theta < 1 is not yet admitted (spec 4.1)".into(),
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
    let mut max_courant: f64 = 0.0;
    for (j, k) in net.conduits.iter().enumerate() {
        let (eta_f, eta_t) = (level(k.from), level(k.to));
        let q = state.q[j];
        let from_upwind = q > 0.0 || (q == 0.0 && eta_f >= eta_t);
        let (h_from, h_to) = (eta_f - k.z_from, eta_t - k.z_to);
        let h_up = if from_upwind { h_from } else { h_to };
        if circle_area(k.d, h_up) <= 0.0 {
            continue; // dry link: no flow, no conductance
        }
        q_old[j] = q;
        let h = 0.5 * (h_from.max(0.0) + h_to.max(0.0));
        let area = circle_area(k.d, h);
        let r = area / circle_perimeter(k.d, h);
        let u = q / area;
        max_courant = max_courant.max(u.abs() * dt / k.length);
        let gamma = g * k.n * k.n * u.abs() / r.powf(4.0 / 3.0);
        let denom = 1.0 + dt * gamma;
        c[j] = g * area / (k.length * denom);
        let mut adv = 0.0;
        if opts.momentum == Momentum::Full {
            let (af, at) = (circle_area(k.d, h_from), circle_area(k.d, h_to));
            let sigma = inertial_damping(u, area, circle_top_width(k.d, h), g);
            if af > 0.0 && at > 0.0 && sigma > 0.0 {
                adv = sigma * dt * q * q * (1.0 / at - 1.0 / af) / k.length;
            }
        }
        big_g[j] = (q - adv - g * dt * (1.0 - theta) * area / k.length * (eta_t - eta_f)) / denom;
    }

    // Explicit advection is stable only for |u| Δt / L ≤ 1 (spec 4.3, option 1).
    if opts.momentum == Momentum::Full && max_courant > 1.0 {
        return Err(SolveError::BadInput(format!(
            "advective Courant number {max_courant:.3} exceeds 1: reduce dt (spec 4.4)"
        )));
    }

    // Explicit-outflow limiter (spec 4.2): a volume cannot send away explicitly more than it
    // holds at time n plus its own inflow. Each link's explicit part (G and the old flow
    // together) is scaled by the factor of the volume it leaves; both ends see the scaled
    // flux, so mass is conserved.
    let explicit_of =
        |j: usize, g: &[f64], q: &[f64]| theta * dt * g[j] + (1.0 - theta) * dt * q[j];
    let mut out = vec![0.0; nv];
    for (j, k) in net.conduits.iter().enumerate() {
        let e = explicit_of(j, &big_g, &q_old);
        match (k.from, k.to) {
            (End::Volume(a), _) if e > 0.0 => out[a] += e,
            (_, End::Volume(bb)) if e < 0.0 => out[bb] -= e,
            _ => {}
        }
    }
    let factor: Vec<f64> = (0..nv)
        .map(|i| {
            let avail = net.volumes[i].volume(state.eta[i]) + dt * sources[i].max(0.0);
            if out[i] > avail { avail / out[i] } else { 1.0 }
        })
        .collect();
    let mut limited = 0;
    for (j, k) in net.conduits.iter().enumerate() {
        let e = explicit_of(j, &big_g, &q_old);
        let f = match (k.from, k.to) {
            (End::Volume(a), _) if e > 0.0 => factor[a],
            (_, End::Volume(bb)) if e < 0.0 => factor[bb],
            _ => 1.0,
        };
        if f < 1.0 {
            big_g[j] *= f;
            q_old[j] *= f;
            limited += 1;
        }
    }

    // The water-level system V(η) + T η = b.
    let mut b: Vec<f64> = (0..nv)
        .map(|i| net.volumes[i].volume(state.eta[i]) + dt * sources[i])
        .collect();
    let mut anchors = Vec::new();
    let mut edges = Vec::new();
    for (j, k) in net.conduits.iter().enumerate() {
        let w = theta * theta * dt * dt * c[j];
        let explicit = explicit_of(j, &big_g, &q_old);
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
        max_courant,
        limited_links: limited,
    })
}

/// Free-surface width of a circular section at depth `h`; zero when dry or full.
fn circle_top_width(d: f64, h: f64) -> f64 {
    if h <= 0.0 || h >= d {
        0.0
    } else {
        2.0 * (h * (d - h)).sqrt()
    }
}

/// EPA SWMM's partial inertial damping (Rossman 2017, Vol. II, dynamic wave): the advection
/// term is kept in full for Froude number `Fr ≤ 1/2`, scaled by `2 (1 − Fr)` up to `Fr = 1`,
/// and dropped for `Fr ≥ 1`. A full conduit (no free surface) keeps it in full.
fn inertial_damping(u: f64, area: f64, top_width: f64, g: f64) -> f64 {
    if top_width <= 0.0 {
        return 1.0;
    }
    let fr = u.abs() / (g * area / top_width).sqrt();
    if fr <= 0.5 {
        1.0
    } else if fr >= 1.0 {
        0.0
    } else {
        2.0 * (1.0 - fr)
    }
}

/// The largest step that keeps every wet link's advective Courant number `|u| Δt / L` at most
/// `courant`, from the state at time `n` (spec 4.4). Infinite for the local-inertial model or
/// when nothing flows.
#[must_use]
pub fn stable_dt(net: &Network, state: &State, opts: &StepOptions, courant: f64) -> f64 {
    if opts.momentum == Momentum::LocalInertial {
        return f64::INFINITY;
    }
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    let mut dt = f64::INFINITY;
    for (j, k) in net.conduits.iter().enumerate() {
        let (h_from, h_to) = (level(k.from) - k.z_from, level(k.to) - k.z_to);
        let area = circle_area(k.d, 0.5 * (h_from.max(0.0) + h_to.max(0.0)));
        if area > 0.0 && state.q[j] != 0.0 {
            dt = dt.min(courant * k.length * area / state.q[j].abs());
        }
    }
    dt
}

/// What [`advance`] did over its interval.
#[derive(Debug, Clone, PartialEq)]
pub struct AdvanceReport {
    /// Steps taken.
    pub steps: usize,
    /// Steps shortened below `dt_max` by the Courant limit (spec 4.4 logs each cause).
    pub courant_limited: usize,
    /// Sum of the absolute step mass errors, m³.
    pub mass_error: f64,
    /// Net volume that entered from fixed-head boundaries, m³.
    pub boundary_inflow: f64,
}

/// Advances `state` by `duration` seconds in steps of at most `dt_max`, each shortened when the
/// Courant limit (`courant ≤ 1`) binds. Sources are constant over the interval.
///
/// # Errors
///
/// The first failing step's [`SolveError`]. `state` then holds the last successful step.
pub fn advance(
    net: &Network,
    state: &mut State,
    sources: &[f64],
    duration: f64,
    dt_max: f64,
    courant: f64,
    opts: &StepOptions,
) -> Result<AdvanceReport, SolveError> {
    if !(duration >= 0.0 && dt_max > 0.0 && courant > 0.0 && courant <= 1.0) {
        return Err(SolveError::BadInput(
            "need duration ≥ 0, dt_max > 0, 0 < courant ≤ 1".into(),
        ));
    }
    let mut rep = AdvanceReport {
        steps: 0,
        courant_limited: 0,
        mass_error: 0.0,
        boundary_inflow: 0.0,
    };
    let mut t = 0.0;
    while t < duration {
        let limit = stable_dt(net, state, opts, courant);
        let mut dt = dt_max.min(duration - t);
        if limit < dt {
            dt = limit;
            rep.courant_limited += 1;
        }
        // Guard against a vanishing step (a flow so fast that the limit is below round-off).
        if dt <= 1e-9 * dt_max {
            return Err(SolveError::BadInput(format!(
                "Courant-limited step {dt} s is too small"
            )));
        }
        let r = step(net, state, sources, dt, opts)?;
        rep.steps += 1;
        rep.mass_error += r.mass_error.abs();
        rep.boundary_inflow += r.boundary_inflow;
        t += dt;
    }
    Ok(rep)
}

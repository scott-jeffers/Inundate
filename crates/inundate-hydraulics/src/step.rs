//! One semi-implicit time step on a volume–link network (design spec Sections 4.1–4.2).
//!
//! Scope: circular conduits, with full momentum (explicit conservative advection, the default)
//! or local inertial and implicit friction; power-law outlets and head–flow pumps as structure
//! links (spec 6.1); fixed-head boundaries and point sources. Other cross-sections and
//! structures come later in Stage 1b.
//!
//! Link geometry (spec 3.1): a link is dry when its upwind end is dry. Otherwise its flow area
//! and hydraulic radius are taken at the mean of its two end depths (each end's level above
//! that end's invert). Advection is `Δt (Q²/A_to − Q²/A_from) / L` with the end areas, at time
//! `n`. These choices were measured on Benchmark1D2D A1D-005; see spec 4.3.

use crate::newton::{Edge, NewtonOptions, NewtonStats, SolveError, solve};
use inundate_geom::{Pixels, Prismatic, Section, VolumeFn};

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

/// A conduit joining `from` to `to`. Positive flow runs from `from` to `to`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conduit {
    /// Upstream end (by convention, not necessarily higher).
    pub from: End,
    /// Downstream end.
    pub to: End,
    /// Cross-section.
    pub section: Section,
    /// Length, m.
    pub length: f64,
    /// Manning's n, s/m^(1/3).
    pub n: f64,
    /// Invert at the `from` end, m.
    pub z_from: f64,
    /// Invert at the `to` end, m.
    pub z_to: f64,
    /// A flap gate: flow only from `from` to `to`. A gated conduit whose flow would reverse
    /// is closed for the step and the step solved again (spec 6.1).
    pub flap_gate: bool,
}

/// Head below which an outlet's rating `c h^b` is replaced by the line through zero and
/// `(h_r, c h_r^b)`, m (spec 6.1). It bounds the secant conductance for `b < 1`; the flow is
/// changed only for heads under a millimetre.
pub const OUTLET_H_REG: f64 = 1e-3;

/// Head difference below which an exchange's orifice law is replaced by the line through zero,
/// m (spec 7). It bounds the law's slope; the flow changes only for heads under a millimetre.
pub const EXCHANGE_H_REG: f64 = 1e-3;

/// A structure's discharge law (spec 6.1).
#[derive(Debug, Clone, PartialEq)]
pub enum StructureKind {
    /// Power-law outlet `Q = c h^b`, `h` the head above `max(z_outlet, downstream level)`.
    /// One-way: no reverse flow.
    Outlet {
        /// Control level (upstream invert plus offset), m.
        z_outlet: f64,
        /// Coefficient `c`, m^(3−b)/s.
        c: f64,
        /// Exponent `b ∈ [0, 1]`.
        b: f64,
    },
    /// Head–flow pump curve: `(head rise, flow)` points, head ascending and flow not
    /// increasing, interpolated linearly and clipped at the ends.
    Pump {
        /// The curve.
        curve: Vec<(f64, f64)>,
    },
    /// Two-way manhole–surface exchange (spec 7), from the manhole (`from`) to the surface
    /// cell (`to`). With `up` and `down` the higher and lower of the two levels, the flow is
    /// the lesser of a weir over the rim, `weir · (up − crest)^(3/2)`, and an orifice,
    /// `orifice · (up − max(down, crest))^(1/2)`: continuous and monotone, so there is no jump
    /// between the two laws. Coefficients include `√(2g)`: `weir = c_w P √(2g)`,
    /// `orifice = c_o A √(2g)`.
    Exchange {
        /// Rim (crest) level, m.
        crest: f64,
        /// Weir coefficient `c_w P √(2g)`, m^(3/2)/s.
        weir: f64,
        /// Orifice coefficient `c_o A √(2g)`, m^(5/2)/s.
        orifice: f64,
    },
}

impl StructureKind {
    /// Whether flow may only run from `from` to `to` (outlets and pumps); exchanges are
    /// two-way.
    #[must_use]
    pub fn one_way(&self) -> bool {
        !matches!(self, Self::Exchange { .. })
    }
}

/// A structure joining `from` to `to`. Positive flow runs from `from` to `to`.
#[derive(Debug, Clone, PartialEq)]
pub struct Structure {
    /// Upstream end.
    pub from: End,
    /// Downstream end.
    pub to: End,
    /// Discharge law.
    pub kind: StructureKind,
}

impl Structure {
    /// Checks the law's parameters.
    ///
    /// # Errors
    ///
    /// A description of the first invalid parameter.
    pub fn validate(&self) -> Result<(), String> {
        match &self.kind {
            StructureKind::Outlet { z_outlet, c, b } => {
                if !(z_outlet.is_finite() && *c >= 0.0 && c.is_finite() && (0.0..=3.0).contains(b))
                {
                    return Err(format!(
                        "outlet needs finite level, c ≥ 0 and 0 ≤ b ≤ 3: {self:?}"
                    ));
                }
            }
            StructureKind::Exchange {
                crest,
                weir,
                orifice,
            } => {
                if !(crest.is_finite() && *weir > 0.0 && *orifice > 0.0) {
                    return Err(format!(
                        "exchange needs a finite crest and positive coefficients: {self:?}"
                    ));
                }
            }
            StructureKind::Pump { curve } => {
                if curve.is_empty() {
                    return Err("pump curve is empty".into());
                }
                for w in curve.windows(2) {
                    if !(w[1].0 > w[0].0 && w[1].1 <= w[0].1) {
                        return Err(format!(
                            "pump curve must have rising heads and non-increasing flows: {curve:?}"
                        ));
                    }
                }
                if curve
                    .iter()
                    .any(|&(h, q)| !(h.is_finite() && q.is_finite() && q >= 0.0))
                {
                    return Err(format!(
                        "pump curve needs finite heads and flows ≥ 0: {curve:?}"
                    ));
                }
            }
        }
        Ok(())
    }

    /// The flow of an exchange in its free regime (the receiving side below the crest) with
    /// the upstream level at `up`: the lesser of the weir and the orifice; zero for other
    /// structures.
    #[must_use]
    pub fn free_flow(&self, up: f64) -> f64 {
        let StructureKind::Exchange {
            crest,
            weir,
            orifice,
        } = self.kind
        else {
            return 0.0;
        };
        let over = up - crest;
        if over <= 0.0 {
            return 0.0;
        }
        let qo = if over >= EXCHANGE_H_REG {
            orifice * over.sqrt()
        } else {
            orifice / EXCHANGE_H_REG.sqrt() * over
        };
        (weir * over.powf(1.5)).min(qo)
    }

    /// The slope of [`Self::free_flow`] at `up`.
    #[must_use]
    pub fn free_slope(&self, up: f64) -> f64 {
        let StructureKind::Exchange {
            crest,
            weir,
            orifice,
        } = self.kind
        else {
            return 0.0;
        };
        let over = up - crest;
        if over <= 0.0 {
            return 0.0;
        }
        let (qw, dqw) = (weir * over.powf(1.5), 1.5 * weir * over.sqrt());
        let (qo, dqo) = if over >= EXCHANGE_H_REG {
            (orifice * over.sqrt(), 0.5 * orifice / over.sqrt())
        } else {
            (
                orifice / EXCHANGE_H_REG.sqrt() * over,
                orifice / EXCHANGE_H_REG.sqrt(),
            )
        };
        if qw <= qo { dqw } else { dqo }
    }

    /// The tangent linearization `Q ≈ a + k (η_from − η_to)` at the given levels: exact at
    /// those levels, with `k` the law's slope there (spec 6.1).
    #[must_use]
    pub fn linearize(&self, eta_from: f64, eta_to: f64) -> (f64, f64) {
        match &self.kind {
            StructureKind::Outlet { z_outlet, c, b } => {
                let z_star = z_outlet.max(eta_to);
                let h = eta_from - z_star;
                if h <= 0.0 {
                    return (0.0, 0.0);
                }
                // Secant conductance of the regularized rating: linear through zero below
                // OUTLET_H_REG, so the conductance stays bounded as the head vanishes (spec 6.1).
                // Tangent of the regularized rating at this head: f = c h^b for h ≥ h_r, the
                // line through zero and (h_r, c h_r^b) below. If the downstream level controls
                // (submerged), f depends on η_from − η_to; otherwise on η_from alone, and the
                // fixed control level z* is folded into a.
                let (f, df) = if h >= OUTLET_H_REG {
                    (c * h.powf(*b), c * b * h.powf(b - 1.0))
                } else {
                    let k_lin = c * OUTLET_H_REG.powf(b - 1.0);
                    (k_lin * h, k_lin)
                };
                (f - df * (eta_from - eta_to), df)
            }
            StructureKind::Exchange {
                crest,
                weir,
                orifice,
            } => {
                let (up, down) = (eta_from.max(eta_to), eta_from.min(eta_to));
                let sign = if eta_from >= eta_to { 1.0 } else { -1.0 };
                let over = up - crest;
                if over <= 0.0 {
                    return (0.0, 0.0);
                }
                // Weir branch (depends on the higher level only).
                let qw = weir * over.powf(1.5);
                let dqw = 1.5 * weir * over.sqrt();
                // Orifice branch on up − max(down, crest), regularized below EXCHANGE_H_REG.
                let head = up - down.max(*crest);
                let (qo, dqo) = if head >= EXCHANGE_H_REG {
                    (orifice * head.sqrt(), 0.5 * orifice / head.sqrt())
                } else {
                    let k_lin = orifice / EXCHANGE_H_REG.sqrt();
                    (k_lin * head, k_lin)
                };
                let (q, k) = if qw <= qo { (qw, dqw) } else { (qo, dqo) };
                (sign * q - k * (eta_from - eta_to), k)
            }
            StructureKind::Pump { curve } => {
                let rise = eta_to - eta_from;
                let first = curve[0];
                let last = curve[curve.len() - 1];
                if rise <= first.0 {
                    return (first.1, 0.0);
                }
                if rise >= last.0 {
                    return (last.1, 0.0);
                }
                let i = curve.partition_point(|&(h, _)| h <= rise) - 1;
                let ((h0, q0), (h1, q1)) = (curve[i], curve[i + 1]);
                let s = (q1 - q0) / (h1 - h0);
                (q0 - s * h0, -s)
            }
        }
    }
}

/// A 2D face between two cells (spec 3.2). Its flow area at level `η` is
/// `Σ w_p max(0, η − z_p)` over the pixels along the face, and its wet width `Σ_{z_p ≤ η} w_p`.
/// Under full momentum, advection along the face normal is momentum-conservative and upwind
/// (spec 4.3); the cross terms are later work.
#[derive(Debug, Clone, PartialEq)]
pub struct Face {
    /// One cell (or a fixed head).
    pub from: End,
    /// The other cell (or a fixed head). Positive flow runs from `from` to `to`.
    pub to: End,
    /// Distance between the two cell centres, m.
    pub length: f64,
    /// Manning's n, s/m^(1/3).
    pub n: f64,
    /// The face's cross-section: pixel bed levels along it, each with its width.
    pub section: Pixels,
    /// The face on the far side of the `from` cell along the same axis, if any (a wall
    /// otherwise). Used by advection.
    pub prev: Option<usize>,
    /// The face on the far side of the `to` cell along the same axis, if any.
    pub next: Option<usize>,
    /// Known flows across the far sides of the `from` and `to` cells where there is no face
    /// (`prev`, `next` absent): an inflow edge's discharge, in this face's direction, m³/s.
    /// `None` is a wall (no flow). A side beyond a fixed head continues the face's own flow
    /// (zero gradient) whatever this says (spec 4.3).
    pub beyond: [Option<f64>; 2],
}

/// The advection scheme of 2D faces (spec 4.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceAdvection {
    /// Momentum-conservative upwind flux difference on `Q`, with SWMM's partial damping
    /// between Froude 1/2 and 1 and none at or above 1 (Stage 2a).
    Damped,
    /// Stelling & Duinmeijer (2003): for the face velocity, the momentum-conservative form
    /// `[Δ(q̄ u*) − u Δq̄] / (Δx h̄)` where the flow decelerates, the energy-head form
    /// `u Δu / Δx` (upwind) where it accelerates, at every Froude number; off only on films
    /// thinner than `SD_MIN_DEPTH`.
    StellingDuinmeijer,
}

/// EXPERIMENT (INUNDATE_SDU): face areas used in the previous step, so that the face velocity
/// u^n = Q^n / A^{n-1} is the state of the momentum equation (Casulli; Stelling-Duinmeijer).
pub static PREV_FACE_AREA: std::sync::Mutex<Vec<f64>> = std::sync::Mutex::new(Vec::new());

/// Hydraulic depth below which a face carries no advection under
/// [`FaceAdvection::StellingDuinmeijer`], m.
pub static SD_MIN_DEPTH: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| std::env::var("SD_MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(1e-3));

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
    /// SWMM's partial inertial damping of conduit advection (`INERTIAL_DAMPING PARTIAL`,
    /// spec 4.3). `false` keeps the full advection term at every Froude number (`NONE`).
    pub conduit_damping: bool,
    /// The advection scheme of 2D faces.
    pub face_advection: FaceAdvection,
    /// Least weight of the new flow in each structure's volume transfer over a step: 1/2 is
    /// trapezoidal (EPA SWMM averages old and new flows), 1 fully implicit. Each structure
    /// raises it to `1 − 1/z` when stiff (spec 6.1).
    pub structure_theta: f64,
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
            conduit_damping: true,
            face_advection: FaceAdvection::Damped,
            structure_theta: 0.5,
            g: STANDARD_GRAVITY,
            newton: NewtonOptions::default(),
        }
    }
}

/// The network: volumes, and the conduits, structures and 2D faces between them. Links are
/// numbered conduits first, then structures, then faces.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Network {
    /// Volume functions, one per volume.
    pub volumes: Vec<VolumeFn>,
    /// Conduits.
    pub conduits: Vec<Conduit>,
    /// Structures.
    pub structures: Vec<Structure>,
    /// 2D faces.
    pub faces: Vec<Face>,
}

impl Network {
    /// Number of links (conduits, structures and faces).
    #[must_use]
    pub fn links(&self) -> usize {
        self.conduits.len() + self.structures.len() + self.faces.len()
    }
}

/// The state at one time level.
#[derive(Debug, Clone, PartialEq)]
pub struct State {
    /// Water level of each volume, m.
    pub eta: Vec<f64>,
    /// Flow in each link (conduits, then structures), m³/s, positive from `from` to `to`.
    pub q: Vec<f64>,
}

/// What one step did.
#[derive(Debug, Clone, PartialEq)]
pub struct StepReport {
    /// Nonlinear solver statistics.
    pub newton: NewtonStats,
    /// Volume that entered from fixed-head boundaries during the step, m³ (negative = left).
    pub boundary_inflow: f64,
    /// Of that, the volume that left through fixed-head boundaries, m³ (≥ 0, link by link, so
    /// inflow at one boundary and outflow at another are not netted).
    pub boundary_outflow: f64,
    /// `ΣV(η^{n+1}) − ΣV(η^n) − Δt ΣP − boundary_inflow`, m³: the step's mass error.
    pub mass_error: f64,
    /// Largest advective Courant number `|u| Δt / L` over the links at time `n`.
    pub max_courant: f64,
    /// Links whose explicit flux the outflow limiter scaled down this step.
    pub limited_links: usize,
    /// Times the step was solved again because a one-way link reversed (spec 6.1).
    pub one_way_resolves: usize,
}

/// Re-solves allowed per step when one-way links reverse (spec 6.1).
pub const MAX_ONE_WAY_RESOLVES: usize = 8;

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
    let nc = net.conduits.len();
    let nl = net.links();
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
    if !(0.5..=1.0).contains(&opts.structure_theta) {
        return Err(SolveError::BadInput(
            "structure_theta must be in [1/2, 1]".into(),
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
    let mut q_old: Vec<f64> = vec![0.0; nl];
    // Implicitness per link: θ for conduits, 1 for structures (spec 6.1).
    let mut th = vec![theta; nl];
    let ends: Vec<(End, End)> = net
        .conduits
        .iter()
        .map(|k| (k.from, k.to))
        .chain(net.structures.iter().map(|s| (s.from, s.to)))
        .chain(net.faces.iter().map(|f| (f.from, f.to)))
        .collect();
    let mut max_courant: f64 = 0.0;
    for (j, k) in net.conduits.iter().enumerate() {
        let (eta_f, eta_t) = (level(k.from), level(k.to));
        let q = state.q[j];
        let from_upwind = q > 0.0 || (q == 0.0 && eta_f >= eta_t);
        let (h_from, h_to) = (eta_f - k.z_from, eta_t - k.z_to);
        let h_up = if from_upwind { h_from } else { h_to };
        if k.section.area(h_up) <= 0.0 {
            continue; // dry link: no flow, no conductance
        }
        q_old[j] = q;
        let h = 0.5 * (h_from.max(0.0) + h_to.max(0.0));
        let area = k.section.area(h);
        let r = area / k.section.perimeter(h);
        let u = q / area;
        max_courant = max_courant.max(u.abs() * dt / k.length);
        let gamma = g * k.n * k.n * u.abs() / r.powf(4.0 / 3.0);
        let denom = 1.0 + dt * gamma;
        c[j] = g * area / (k.length * denom);
        let mut adv = 0.0;
        if opts.momentum == Momentum::Full {
            let (af, at) = (k.section.area(h_from), k.section.area(h_to));
            let sigma = if opts.conduit_damping {
                inertial_damping(u, area, k.section.top_width(h), g)
            } else {
                1.0
            };
            if af > 0.0 && at > 0.0 && sigma > 0.0 {
                adv = sigma * dt * q * q * (1.0 / at - 1.0 / af) / k.length;
            }
        }
        big_g[j] = (q - adv - g * dt * (1.0 - theta) * area / k.length * (eta_t - eta_f)) / denom;
    }
    for st in &net.structures {
        st.validate().map_err(SolveError::BadInput)?;
    }
    // 2D faces: the flow area is taken at the higher of the two levels (Bates et al.); a face
    // is dry when its upwind cell's level does not reach it.
    let nf0 = nc + net.structures.len();
    let face_level = |f: &Face| level(f.from).max(level(f.to));
    let face_area: Vec<f64> = net
        .faces
        .iter()
        .map(|f| f.section.volume(face_level(f)))
        .collect();
    // A face's velocity for advection: zero where advection is switched off (dry, or
    // Fr ≥ 1, which includes the thin films at a moving shoreline; spec 4.3).
    let sdu = std::env::var("INUNDATE_SDU").is_ok();
    let prev_area: Vec<f64> = PREV_FACE_AREA.lock().unwrap().clone();
    let mut used_area = vec![0.0; net.faces.len()];
    let cell_xs = |e: End, l: f64, fallback: f64| match e {
        End::Volume(i) => net.volumes[i].volume(state.eta[i]) / l,
        End::Head(_) => fallback,
    };
    let face_u = |k: usize| {
        let (a, w) = (
            face_area[k],
            net.faces[k].section.slope(face_level(&net.faces[k])),
        );
        if a <= 0.0 {
            return 0.0;
        }
        let u = if sdu && prev_area.len() == net.faces.len() {
            if prev_area[k] > 0.0 { state.q[nf0 + k] / prev_area[k] } else { 0.0 }
        } else {
            state.q[nf0 + k] / a
        };
        let active = match opts.face_advection {
            FaceAdvection::Damped => inertial_damping(u, a, w, g) > 0.0,
            FaceAdvection::StellingDuinmeijer => a / w >= *SD_MIN_DEPTH
                && (std::env::var("SD_FRCUT").is_err() || u.abs() < (g * a / w).sqrt()),
        };
        if active { u } else { 0.0 }
    };
    for (f_idx, f) in net.faces.iter().enumerate() {
        let j = nf0 + f_idx;
        let (eta_f, eta_t) = (level(f.from), level(f.to));
        let q = state.q[j];
        let from_upwind = q > 0.0 || (q == 0.0 && eta_f >= eta_t);
        let eta_up = if from_upwind { eta_f } else { eta_t };
        if f.section.volume(eta_up) <= 0.0 {
            continue; // dry face
        }
        let area = face_area[f_idx];
        let width = f.section.slope(face_level(f));
        q_old[j] = q;
        let r = area / width;
        let u = if sdu && prev_area.len() == net.faces.len() {
            if prev_area[f_idx] > 0.0 { q / prev_area[f_idx] } else { 0.0 }
        } else {
            q / area
        };
        used_area[f_idx] = area;
        let gamma = g * f.n * f.n * u.abs() / r.powf(4.0 / 3.0);
        let denom = 1.0 + dt * gamma;
        c[j] = g * area / (f.length * denom);
        // EXPERIMENT (SD_WETU): a face wetting this step takes its upwind neighbour's velocity.
        let u = if sdu && std::env::var("SD_WETU").is_ok() && prev_area.len() == net.faces.len()
            && prev_area[f_idx] == 0.0 {
            let up = if eta_f >= eta_t { f.prev } else { f.next };
            up.map_or(u, |k| { let v = face_u(k); if (eta_f >= eta_t) == (v > 0.0) { v } else { u } })
        } else { u };
        let mut adv = if sdu { q - area * u } else { 0.0 };
        let sd = opts.face_advection == FaceAdvection::StellingDuinmeijer;
        let sigma = if sd {
            if r >= *SD_MIN_DEPTH && (std::env::var("SD_FRCUT").is_err() || u.abs() < (g * r).sqrt()) { 1.0 } else { 0.0 }
        } else {
            inertial_damping(u, area, width, g)
        };
        if opts.momentum == Momentum::Full && sigma > 0.0 {
            max_courant = max_courant.max(u.abs() * dt / f.length);
            // Momentum-conservative upwind advection along the face normal (spec 4.3): the
            // difference of cell-centre fluxes Q̄ u, with Q̄ the mean of a cell's two faces on
            // this axis and u from the upwind one. For steady flow (equal discharges) this is
            // the conduit form Q² (1/A_to − 1/A_from) / L.
            // Beyond the last face: a fixed head continues this face's flow (zero gradient);
            // a known edge inflow enters at this face's area; a wall carries nothing.
            let beyond = |side: usize, end: End| match (end, f.beyond[side]) {
                (End::Head(_), _) => (q, u),
                (End::Volume(_), Some(b)) => (b, b / area),
                (End::Volume(_), None) => (0.0, 0.0),
            };
            let (q_prev, u_prev) = f
                .prev
                .map_or_else(|| beyond(0, f.from), |k| (state.q[nf0 + k], face_u(k)));
            let (q_next, u_next) = f
                .next
                .map_or_else(|| beyond(1, f.to), |k| (state.q[nf0 + k], face_u(k)));
            let qbar_from = 0.5 * (q_prev + q);
            let qbar_to = 0.5 * (q + q_next);
            let flux_from = qbar_from * if qbar_from >= 0.0 { u_prev } else { u };
            let flux_to = qbar_to * if qbar_to >= 0.0 { u } else { u_next };
            if sd {
                // Stelling & Duinmeijer (2003), for the face velocity; times the face area
                // for Q. Accelerating flow (speed rising towards this face from upstream):
                // energy-head form; otherwise momentum-conservative, divided by the mean
                // cross-section of the two cells along this axis.
                let (u_up, accelerating) = if q >= 0.0 {
                    (u_prev, u > u_prev)
                } else {
                    (u_next, u < u_next)
                };
                let accelerating = match std::env::var("SD_BRANCH").as_deref() {
                    Ok("energy") => true,
                    Ok("momentum") => false,
                    _ => accelerating,
                };
                let adv_u = if accelerating {
                    if q >= 0.0 {
                        u * (u - u_up) / f.length
                    } else {
                        u * (u_up - u) / f.length
                    }
                } else {
                    // The face's own area, so that this branch is exactly the conservative
                    // flux difference Δ(q̄ u*) / Δx in Q (experiment).
                    let mean_area = area;
                    if mean_area > 0.0 {
                        ((flux_to - flux_from) - u * (qbar_to - qbar_from))
                            / (f.length * mean_area)
                    } else {
                        0.0
                    }
                };
                if sdu {
                    // Velocity form with h̄ = mean cross-section of the two cells.
                    let hbar = 0.5 * (cell_xs(f.from, f.length, area) + cell_xs(f.to, f.length, area));
                    let adv_u = if accelerating {
                        if q >= 0.0 { u * (u - u_up) / f.length } else { u * (u_up - u) / f.length }
                    } else if hbar > 0.0 {
                        ((flux_to - flux_from) - u * (qbar_to - qbar_from)) / (f.length * hbar)
                    } else {
                        0.0
                    };
                    // G = A^n (u^n − Δt adv_u); A^n u^n replaces Q^n below.
                    adv = q - area * (u - dt * adv_u);
                } else {
                // In Q: ∂Q/∂t = A ∂u/∂t + u ∂A/∂t, and ∂A/∂t = −∂q/∂x, so the Q update adds
                // u Δq̄ / Δx to A times the velocity form.
                adv = dt * (area * adv_u + u * (qbar_to - qbar_from) / f.length);
                }
            } else {
                adv = sigma * dt * (flux_to - flux_from) / f.length;
            }
        }
        big_g[j] = (q - adv - g * dt * (1.0 - theta) * area / f.length * (eta_t - eta_f)) / denom;
    }

    // Explicit advection is stable only for |u| Δt / L ≤ 1 (spec 4.3, option 1).
    if opts.momentum == Momentum::Full && max_courant > 1.0 {
        return Err(SolveError::BadInput(format!(
            "advective Courant number {max_courant:.3} exceeds 1: reduce dt (spec 4.4)"
        )));
    }

    // Structures: tangent linearization at time n with the non-oscillatory weight (spec 6.1),
    // a linearly implicit trapezoidal scheme. One pass: there is no structure iteration.
    let v_old: f64 = (0..nv).map(|i| net.volumes[i].volume(state.eta[i])).sum();
    let ts = opts.structure_theta;
    let lev = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    for (s_idx, st) in net.structures.iter().enumerate() {
        let j = nc + s_idx;
        let (a, k) = st.linearize(lev(st.from), lev(st.to));
        // A structure's flow is set by the levels (it has no memory): its old flow is its law
        // at the old levels; never negative for a one-way structure.
        let q_lin = a + k * (lev(st.from) - lev(st.to));
        let q_now = if st.kind.one_way() {
            q_lin.max(0.0)
        } else {
            q_lin
        };
        // Non-oscillatory weight: with stiffness z = k Δt Σ 1/A over the structure's volume
        // ends, θ = max(structure_theta, 1 − 1/z). Trapezoidal (second order) while z ≤ 2,
        // tending to fully implicit as z grows; fully implicit when an end is dry (A = 0).
        let inv_area = |e: End| match e {
            End::Volume(i) => {
                let area = net.volumes[i].slope(lev(e));
                if area > 0.0 {
                    1.0 / area
                } else {
                    f64::INFINITY
                }
            }
            End::Head(_) => 0.0,
        };
        let z = k * dt * (inv_area(st.from) + inv_area(st.to));
        let theta_j = if z.is_nan() || z <= 0.0 {
            ts
        } else if z.is_infinite() {
            1.0
        } else {
            ts.max(1.0 - 1.0 / z)
        };
        // Linearly implicit: Q^{n+1} = Q^n + k Δ(η_from − η_to), i.e. G = Q^n − k (η_f^n − η_t^n).
        th[j] = theta_j;
        big_g[j] = q_now - k * (lev(st.from) - lev(st.to));
        c[j] = k / (theta_j * dt);
        q_old[j] = q_now;
    }
    let sol = solve_links(
        net,
        state,
        sources,
        dt,
        opts,
        &ends,
        nc,
        net.structures.len(),
        &th,
        &big_g,
        &c,
        &q_old,
    )?;
    let v_new: f64 = (0..nv).map(|i| net.volumes[i].volume(sol.eta[i])).sum();
    let mass_error = v_new - v_old - dt * sources.iter().sum::<f64>() - sol.boundary_inflow;
    state.eta = sol.eta;
    state.q = sol.q;
    *PREV_FACE_AREA.lock().unwrap() = used_area;
    Ok(StepReport {
        newton: sol.newton,
        boundary_inflow: sol.boundary_inflow,
        boundary_outflow: sol.boundary_outflow,
        mass_error,
        max_courant,
        limited_links: sol.limited,
        one_way_resolves: sol.resolves,
    })
}

/// The outcome of one solve of the step's water-level system.
struct Solved {
    eta: Vec<f64>,
    q: Vec<f64>,
    boundary_inflow: f64,
    boundary_outflow: f64,
    newton: NewtonStats,
    limited: usize,
    resolves: usize,
}

/// Limits explicit outflows, assembles and solves `V(η) + T η = b` for the given per-link
/// coefficients, and computes the new flows. One-way links that reverse are closed and the
/// system solved again.
#[allow(clippy::too_many_arguments)]
fn solve_links(
    net: &Network,
    state: &State,
    sources: &[f64],
    dt: f64,
    opts: &StepOptions,
    ends: &[(End, End)],
    nc: usize,
    ns: usize,
    th: &[f64],
    big_g: &[f64],
    c: &[f64],
    q_old: &[f64],
) -> Result<Solved, SolveError> {
    // One-way links (outlets and pumps, spec 6.1) whose new flow comes out negative are closed
    // and the step is solved again, at most MAX_ONE_WAY_RESOLVES times.
    let (nv, nl) = (net.volumes.len(), ends.len());
    let mut closed = vec![false; nl];
    let mut resolves = 0;
    // Exchanges in their free regime (spec 7): the flow depends on the upstream level only.
    // Pass A solves each as a clipped outflow of its upstream volume, exact inside the
    // Newton solve; pass B moves the volumes pass A found, as fixed transfers, so the water
    // arrives downstream and the step conserves mass exactly.
    let lev_n = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    let vol_ends = |j: usize| match ends[j] {
        (End::Volume(f), End::Volume(t)) => Some((f, t)),
        _ => None,
    };
    let mut free: Vec<Option<(bool, f64, f64)>> = (0..nl)
        .map(|j| {
            if (nc..nc + ns).contains(&j) && vol_ends(j).is_some() {
                free_exchange(&net.structures[j - nc], lev_n(ends[j].0), lev_n(ends[j].1))
            } else {
                None
            }
        })
        .collect();
    let mut transfers: Option<Vec<(usize, f64, f64)>> = None;
    loop {
        let mut big_g = big_g.to_vec();
        let mut c = c.to_vec();
        let mut q_old = q_old.to_vec();
        for j in (0..nl).filter(|&j| closed[j]) {
            big_g[j] = 0.0;
            c[j] = 0.0;
            q_old[j] = 0.0;
        }
        let mut ends_eff = ends.to_vec();
        for j in 0..nl {
            let (Some((from_up, q, k)), Some((f, t))) = (free[j], vol_ends(j)) else {
                continue;
            };
            if transfers.is_some() {
                big_g[j] = 0.0;
                c[j] = 0.0;
                q_old[j] = 0.0;
            } else {
                let u = if from_up { f } else { t };
                ends_eff[j] = (End::Volume(u), End::Head(state.eta[u]));
                big_g[j] = q;
                c[j] = k / (th[j] * dt);
                q_old[j] = q;
            }
        }
        let ends = &ends_eff[..];

        // Explicit-outflow limiter (spec 4.2): a volume cannot send away explicitly more than
        // it holds at time n plus its own inflow. Each link's explicit part (G and the old flow
        // together) is scaled by the factor of the volume it leaves; both ends see the scaled
        // flux, so mass is conserved.
        // A structure from a volume to a fixed head with k > 0 is "clipped": its new flow
        // max(0, G + k (η_from − H)) is solved exactly inside the nested Newton as a convex
        // term of its volume (spec 6.1), so only its (1 − θ) old-flow part is explicit.
        let one_way = |j: usize| {
            if (nc..nc + ns).contains(&j) {
                net.structures[j - nc].kind.one_way()
            } else if j < nc {
                net.conduits[j].flap_gate
            } else {
                false
            }
        };
        let clipped: Vec<bool> = (0..nl)
            .map(|j| {
                (nc..nc + ns).contains(&j)
                    && (one_way(j) || free[j].is_some())
                    && c[j] > 0.0
                    && matches!(ends[j], (End::Volume(_), End::Head(_)))
            })
            .collect();
        let explicit_of = |j: usize, g: &[f64], q: &[f64]| {
            let implicit_part = if clipped[j] { 0.0 } else { th[j] * dt * g[j] };
            implicit_part + (1.0 - th[j]) * dt * q[j]
        };
        let mut out = vec![0.0; nv];
        for (j, &(from, to)) in ends.iter().enumerate() {
            let e = explicit_of(j, &big_g, &q_old);
            match (from, to) {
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
        for (j, &(from, to)) in ends.iter().enumerate() {
            let e = explicit_of(j, &big_g, &q_old);
            let f = match (from, to) {
                (End::Volume(a), _) if e > 0.0 => factor[a],
                (_, End::Volume(bb)) if e < 0.0 => factor[bb],
                _ => 1.0,
            };
            if f < 1.0 {
                if !clipped[j] {
                    big_g[j] *= f;
                }
                q_old[j] *= f;
                limited += 1;
            }
        }

        // The water-level system V(η) + T η = b.
        let mut b: Vec<f64> = (0..nv)
            .map(|i| net.volumes[i].volume(state.eta[i]) + dt * sources[i])
            .collect();
        for &(j, moved, _) in transfers.iter().flatten() {
            let ((f, t), (from_up, _, _)) = (vol_ends(j).expect("free"), free[j].expect("free"));
            let (u, d) = if from_up { (f, t) } else { (t, f) };
            b[u] -= moved;
            b[d] += moved;
        }
        let mut anchors = Vec::new();
        let mut edges = Vec::new();
        let mut extra: Vec<Vec<VolumeFn>> = vec![Vec::new(); nv];
        for (j, &(from, to)) in ends.iter().enumerate() {
            let w = th[j] * th[j] * dt * dt * c[j];
            let explicit = explicit_of(j, &big_g, &q_old);
            match (from, to) {
                (End::Volume(a), End::Volume(bb)) => {
                    b[a] -= explicit;
                    b[bb] += explicit;
                    edges.push(Edge { a, b: bb, w });
                }
                (End::Volume(a), End::Head(hh)) => {
                    b[a] -= explicit;
                    if clipped[j] {
                        // θ Δt max(0, G + k (η − H)) = w max(0, η − level), w = θ Δt k.
                        let k = c[j] * th[j] * dt;
                        let level = hh - big_g[j] / k;
                        extra[a].push(VolumeFn::Prismatic(Prismatic::new(level, th[j] * dt * k)));
                    } else {
                        anchors.push((a, w, hh));
                    }
                }
                (End::Head(hh), End::Volume(bb)) => {
                    b[bb] += explicit;
                    anchors.push((bb, w, hh));
                }
                (End::Head(_), End::Head(_)) => {
                    return Err(SolveError::BadInput(format!(
                        "link {j} joins two boundaries"
                    )));
                }
            }
        }

        let mut eta = state.eta.clone();
        // Volumes with clipped outflows solve with their outflow term added (spec 6.1); the
        // mass account below uses the real volumes.
        let augmented: Vec<VolumeFn>;
        let volumes: &[VolumeFn] = if extra.iter().all(Vec::is_empty) {
            &net.volumes
        } else {
            augmented = net
                .volumes
                .iter()
                .zip(extra)
                .map(|(v, x)| {
                    if x.is_empty() {
                        v.clone()
                    } else {
                        VolumeFn::Sum(std::iter::once(v.clone()).chain(x).collect())
                    }
                })
                .collect();
            &augmented
        };
        let newton = solve(volumes, &edges, &anchors, &b, &mut eta, &opts.newton)?;

        // New flows, and the volume exchanged with boundaries.
        let mut q_new = vec![0.0; nl];
        let mut boundary_inflow = 0.0;
        let mut boundary_outflow = 0.0;
        for (j, &(from, to)) in ends.iter().enumerate() {
            let lev = |e: End| match e {
                End::Volume(i) => eta[i],
                End::Head(h) => h,
            };
            q_new[j] = big_g[j] - th[j] * dt * c[j] * (lev(to) - lev(from));
            if clipped[j] {
                q_new[j] = q_new[j].max(0.0);
            }
            let moved = dt * (th[j] * q_new[j] + (1.0 - th[j]) * q_old[j]);
            let entered = match (from, to) {
                (End::Head(_), End::Volume(_)) => moved,
                (End::Volume(_), End::Head(_)) => -moved,
                _ => 0.0,
            };
            boundary_inflow += entered;
            boundary_outflow += (-entered).max(0.0);
        }

        let reversed: Vec<usize> = (0..nc + ns)
            .filter(|&j| one_way(j) && !closed[j] && !clipped[j] && q_new[j] < -1e-12)
            .collect();
        if !reversed.is_empty() {
            if resolves == MAX_ONE_WAY_RESOLVES {
                return Err(SolveError::BadInput(format!(
                    "one-way links {reversed:?} still reverse after {resolves} re-solves"
                )));
            }
            for j in reversed {
                closed[j] = true;
            }
            resolves += 1;
            continue;
        }

        if transfers.is_none() {
            // A submerged exchange whose lower side fell below the crest during the step was
            // linearized in the wrong regime: solve again with it free.
            let mut switched = false;
            for j in nc..nc + ns {
                let Some((f, t)) = vol_ends(j) else { continue };
                if free[j].is_some()
                    || !matches!(net.structures[j - nc].kind, StructureKind::Exchange { .. })
                {
                    continue;
                }
                let st = &net.structures[j - nc];
                if free_exchange(st, eta[f], eta[t]).is_some() {
                    let from_up = state.eta[f] >= state.eta[t];
                    let up = if from_up { state.eta[f] } else { state.eta[t] };
                    let k = st.free_slope(up);
                    if k > 0.0 {
                        free[j] = Some((from_up, st.free_flow(up), k));
                        switched = true;
                    }
                }
            }
            if switched && resolves < MAX_ONE_WAY_RESOLVES {
                resolves += 1;
                continue;
            }
            if free.iter().any(Option::is_some) {
                transfers = Some(
                    (0..nl)
                        .filter_map(|j| {
                            free[j].map(|(from_up, _, _)| {
                                let moved = dt * (th[j] * q_new[j] + (1.0 - th[j]) * q_old[j]);
                                (j, moved, if from_up { q_new[j] } else { -q_new[j] })
                            })
                        })
                        .collect(),
                );
                continue;
            }
        }
        for &(j, _, q) in transfers.iter().flatten() {
            q_new[j] = q;
        }
        return Ok(Solved {
            eta,
            q: q_new,
            boundary_inflow,
            boundary_outflow,
            newton,
            limited,
            resolves,
        });
    }
}

/// The free regime of an exchange between two volumes (spec 7): with the lower level below
/// the crest and the higher above it, the flow depends on the higher level only. Returns
/// whether `from` is the upstream end, and the law's flow and slope at the upstream level.
fn free_exchange(st: &Structure, l_from: f64, l_to: f64) -> Option<(bool, f64, f64)> {
    let StructureKind::Exchange { crest, .. } = st.kind else {
        return None;
    };
    let (from_up, up, down) = if l_from >= l_to {
        (true, l_from, l_to)
    } else {
        (false, l_to, l_from)
    };
    if !(down < crest && up > crest) {
        return None;
    }
    let (q, k) = (st.free_flow(up), st.free_slope(up));
    (k > 0.0).then_some((from_up, q, k))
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
        let area = k.section.area(0.5 * (h_from.max(0.0) + h_to.max(0.0)));
        if area > 0.0 && state.q[j] != 0.0 {
            dt = dt.min(courant * k.length * area / state.q[j].abs());
        }
    }
    let cfl2d = std::env::var("INUNDATE_CFL2D").is_ok();
    let sdu_dt = std::env::var("INUNDATE_SDU").is_ok();
    let prev_dt: Vec<f64> = PREV_FACE_AREA.lock().unwrap().clone();
    let mut rate = vec![0.0; net.volumes.len()];
    // Faces where advection is active (wet, Fr < 1), as in `step`.
    let nf0 = net.conduits.len() + net.structures.len();
    for (k, f) in net.faces.iter().enumerate() {
        let lev = level(f.from).max(level(f.to));
        let (area, width) = (f.section.volume(lev), f.section.slope(lev));
        let mut q = state.q[nf0 + k];
        if sdu_dt && prev_dt.len() == net.faces.len() {
            // velocity u^n = Q / A^{n-1}; express as an equivalent Q at today's area
            q = if prev_dt[k] > 0.0 && area > 0.0 { q / prev_dt[k] * area } else { 0.0 };
        }
        let active = match opts.face_advection {
            FaceAdvection::Damped => {
                area > 0.0 && inertial_damping(q / area, area, width, opts.g) > 0.0
            }
            FaceAdvection::StellingDuinmeijer => area > 0.0 && area / width >= *SD_MIN_DEPTH,
        };
        if active && q != 0.0 {
            dt = dt.min(courant * f.length * area / q.abs());
            // EXPERIMENT: 2D upwind stability, sum over each cell's outflowing faces.
            let out = if q > 0.0 { f.from } else { f.to };
            if let End::Volume(i) = out {
                rate[i] += q.abs() / (area * f.length);
            }
        }
    }
    if cfl2d {
        for r in &rate {
            if *r > 0.0 {
                dt = dt.min(courant / r);
            }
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

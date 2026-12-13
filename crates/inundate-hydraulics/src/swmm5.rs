//! EPA SWMM 5 compatibility mode (`--swmm5`, design spec 8): EPA SWMM's own conduit rules,
//! ported from its public-domain source (`dwflow.c`, `link.c`) with the routine named at each
//! item. Nothing in the core engine depends on this module; [`crate::step`] calls it only when
//! [`StepOptions::swmm_momentum`] or [`StepOptions::normal_flow_limit`] is set.
//!
//! The mode is frozen (owner decision, 2026-12-09): it exists to reproduce EPA SWMM, and no
//! further EPA SWMM devices are ported into it. Its remaining differences from EPA SWMM are
//! recorded as intended (spec 8; `docs/results/stage1b-swmm-node-storage.md`).

use crate::section::{critical_depth, normal_depth};
use crate::step::{Conduit, End, Momentum, Network, StepOptions};
use inundate_geom::Section;

/// What EPA SWMM 5's update makes of one conduit for one step.
pub(crate) enum Update {
    /// No flow (a dry class, or no mid-section area). `area` is EPA SWMM's next `aOld`.
    Dry { area: f64 },
    /// `Q^{n+1} = big_g − th Δt c (η_to − η_from)`, with the mid-section area kept as the next
    /// `aOld`, the velocity for the Courant number, and whether the class is subcritical (only
    /// then is the normal flow limit checked).
    Wet {
        th: f64,
        big_g: f64,
        c: f64,
        area: f64,
        v: f64,
        subcritical: bool,
    },
}

/// The mid-section area EPA SWMM 5's update of conduit `k` divides its flow by for the velocity
/// (`dwflow.c`: `v = qLast / aMid`), `None` for a conduit it treats as dry. The step's Courant
/// limit (`stable_dt`) takes the velocity from it, so the limit and the step agree.
pub(crate) fn velocity_area(
    net: &Network,
    k: &Conduit,
    q: f64,
    levels: (f64, f64),
    g: f64,
) -> Option<f64> {
    let e = SwmmEnds::new(k, q, levels, end_offsets(net, k), g);
    (e.class != SwmmClass::Dry && e.a_mid > SWMM_FUDGE * SWMM_FUDGE).then_some(e.a_mid)
}

/// A conduit's end offsets above its nodes' inverts; an outfall's counts from its water level
/// (EPA SWMM's `getFlowClass`).
fn end_offsets(net: &Network, k: &Conduit) -> (f64, f64) {
    let offset = |e: End, z: f64| match e {
        End::Volume(i) => z - net.volumes[i].bottom(),
        End::Head(h) => (z - h).max(0.0),
    };
    (offset(k.from, k.z_from), offset(k.to, k.z_to))
}

/// EPA SWMM 5's momentum update of conduit `k` at flow `q` and end levels `levels`, with
/// `a_prev` the mid-section area it kept from the previous step (spec 8). As in `dwflow.c`
/// (`dwflow_findConduitFlow`), with `Q^n` in place of EPA SWMM's Picard iterate and the head
/// term θ-weighted and implicit.
pub(crate) fn conduit_update(
    net: &Network,
    k: &Conduit,
    q: f64,
    levels: (f64, f64),
    a_prev: Option<f64>,
    opts: &StepOptions,
    dt: f64,
) -> Update {
    let (g, theta) = (opts.g, opts.theta);
    let (eta_f, eta_t) = levels;
    let e = SwmmEnds::new(k, q, levels, end_offsets(net, k), g);
    if e.class == SwmmClass::Dry || e.a_mid <= SWMM_FUDGE * SWMM_FUDGE {
        // EPA SWMM keeps the end-mean area of a dry conduit as its next `aOld`.
        return Update::Dry {
            area: 0.5 * (e.a1 + e.a2),
        };
    }
    let a_old = a_prev.unwrap_or(e.a_mid).max(SWMM_FUDGE * SWMM_FUDGE);
    let t = swmm_momentum(k, &e, q, a_old, e.h1 >= e.h2, opts, dt);
    let k_head = g * t.a_wtd / (k.length * t.denom);
    let subcritical = e.class == SwmmClass::Subcritical;
    let (th, big_g, c) = if subcritical {
        (
            theta,
            (q + t.dq34 - g * dt * (1.0 - theta) * t.a_wtd / k.length * (eta_t - eta_f)) / t.denom,
            k_head,
        )
    } else {
        // One end at critical (or normal) depth: its head is fixed, and the flow follows the
        // other end only. Taken, as the normal flow limit is, as the tangent at the time-n
        // levels in the symmetric form of structures (spec 6.1): Q = Q* + k (Δη_from − Δη_to).
        let q_star = (q + t.dq34 - g * dt * t.a_wtd / k.length * (e.h2 - e.h1)) / t.denom;
        let dq = theta * dt * k_head;
        (1.0, q_star - dq * (eta_f - eta_t), dq / dt)
    };
    Update::Wet {
        th,
        big_g,
        c,
        area: e.a_mid,
        v: t.v,
        subcritical,
    }
}

/// EPA SWMM's tests for limiting a conduit to its normal flow (`NORMAL_FLOW_LIMITED`; spec 8).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NormalFlowLimit {
    /// The water surface slopes less than the conduit (upstream depth below downstream).
    Slope,
    /// The upstream end is at or above Froude 1.
    Froude,
    /// Either test.
    Both,
}

/// EPA SWMM 5's normal flow limit for a conduit (`dwflow.c`, `checkNormalFlow`; public
/// domain; spec 8): `Some((Q_N, dQ_N/dh₁))` when the conduit, flowing forwards at `q_dyn`, is
/// to carry its normal flow at the upstream depth `h_from` instead.
pub(crate) fn normal_flow_limit(
    k: &Conduit,
    rule: NormalFlowLimit,
    q_dyn: f64,
    h_from: f64,
    h_to: f64,
    g: f64,
) -> Option<(f64, f64)> {
    let full = k.section.depth();
    if q_dyn <= 0.0 || h_from <= 0.0 || h_from >= full {
        return None;
    }
    let outfall = matches!(k.from, End::Head(_)) || matches!(k.to, End::Head(_));
    let slope_test = matches!(rule, NormalFlowLimit::Slope | NormalFlowLimit::Both) || outfall;
    let mut check = slope_test && h_from < h_to;
    if !check
        && matches!(rule, NormalFlowLimit::Froude | NormalFlowLimit::Both)
        && !outfall
        && h_to > 0.0
    {
        // SWMM's link_getFroude: v / √(g · A/T) at the upstream depth.
        let (a1, t1) = (k.section.area(h_from), k.section.top_width(h_from));
        check = t1 > 0.0 && (q_dyn / a1) / (g * a1 / t1).sqrt() >= 1.0;
    }
    if !check {
        return None;
    }
    let s0 = ((k.z_from - k.z_to) / k.length).abs();
    let q_norm = |h: f64| {
        let a = k.section.area(h);
        let p = k.section.perimeter(h);
        if a > 0.0 && p > 0.0 {
            s0.sqrt() / k.n * a * (a / p).powf(2.0 / 3.0)
        } else {
            0.0
        }
    };
    let q_n = q_norm(h_from);
    if q_n >= q_dyn {
        return None;
    }
    let dh = 1e-6 * full;
    let lo = (h_from - dh).max(0.0);
    let hi = (h_from + dh).min(full);
    let dq_n = ((q_norm(hi) - q_norm(lo)) / (hi - lo)).max(0.0);
    Some((q_n, dq_n))
}

/// EPA SWMM 5's `FUDGE` (0.0001 ft), m: the least depth of a conduit end (`dwflow.c`).
const SWMM_FUDGE: f64 = 0.0001 * 0.3048;

/// EPA SWMM 5's flow classes of a conduit (`dwflow.c`, `getFlowClass`), as Inundate uses
/// them: its supercritical class acts as subcritical here, and its three dry classes as one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SwmmClass {
    Subcritical,
    /// The upstream end at the lesser of critical and normal depth.
    UpCritical,
    /// The downstream end at the lesser of critical and normal depth.
    DnCritical,
    /// No flow: both ends dry, or one end dry with the other end's head below its invert.
    Dry,
}

/// A conduit's end and mid-section geometry as EPA SWMM 5 takes it (`dwflow.c`,
/// `dwflow_findConduitFlow`, `getFlowClass` and `findSurfArea`; public domain): heads raised
/// to the end inverts, depths at least [`SWMM_FUDGE`] and at most full, and an end at the
/// lesser of critical and normal depth where its class says so.
struct SwmmEnds {
    class: SwmmClass,
    h1: f64,
    h2: f64,
    y1: f64,
    y2: f64,
    a1: f64,
    a2: f64,
    a_mid: f64,
    y_mid: f64,
}

impl SwmmEnds {
    /// `levels` are the end nodes' levels, `offsets` the conduit's end offsets above its
    /// nodes' inverts (for an outfall, above its level), `q` the flow at time `n`.
    fn new(k: &Conduit, q: f64, levels: (f64, f64), offsets: (f64, f64), g: f64) -> Self {
        let full = k.section.depth();
        let mut h1 = levels.0.max(k.z_from);
        let mut h2 = levels.1.max(k.z_to);
        // Unclamped depths decide the class; EPA SWMM's `y > FUDGE` tests them.
        let (d1, d2) = (h1 - k.z_from, h2 - k.z_to);
        let mut y1 = d1.max(SWMM_FUDGE).min(full);
        let mut y2 = d2.max(SWMM_FUDGE).min(full);
        // The lesser of critical and normal depth for |q| (link_getYcrit, link_getYnorm).
        let end_depth = || {
            let s0 = ((k.z_from - k.z_to) / k.length).abs();
            let yc = critical_depth(&k.section, q.abs(), g);
            let yn = normal_depth(&k.section, k.n, s0, q.abs());
            (yc, yn)
        };
        let wet = |d: f64| d > SWMM_FUDGE;
        let class = if y1 >= full && y2 >= full {
            SwmmClass::Subcritical
        } else if wet(d1) && wet(d2) {
            if q < 0.0 && offsets.0 > 0.0 {
                let (yc, yn) = end_depth();
                if y1 < yc.min(yn) {
                    SwmmClass::UpCritical
                } else {
                    SwmmClass::Subcritical
                }
            } else if q >= 0.0 && offsets.1 > 0.0 {
                let (yc, yn) = end_depth();
                if y2 < yc.min(yn) {
                    SwmmClass::DnCritical
                } else {
                    SwmmClass::Subcritical
                }
            } else {
                SwmmClass::Subcritical
            }
        } else if !wet(d1) && !wet(d2) {
            SwmmClass::Dry
        } else if wet(d2) {
            if h2 < k.z_from {
                SwmmClass::Dry // UP_DRY
            } else if offsets.0 > 0.0 {
                SwmmClass::UpCritical
            } else {
                SwmmClass::Subcritical
            }
        } else if h1 < k.z_to {
            SwmmClass::Dry // DN_DRY
        } else if offsets.1 > 0.0 {
            SwmmClass::DnCritical
        } else {
            SwmmClass::Subcritical
        };
        // findSurfArea: a critical end takes the lesser of critical and normal depth, and a
        // dry end of a dry class the least depth.
        match class {
            SwmmClass::UpCritical => {
                let (yc, yn) = end_depth();
                y1 = yc.min(yn).max(SWMM_FUDGE);
                h1 = k.z_from + y1;
            }
            SwmmClass::DnCritical => {
                let (yc, yn) = end_depth();
                y2 = yc.min(yn).max(SWMM_FUDGE);
                h2 = k.z_to + y2;
            }
            SwmmClass::Dry => {
                if !wet(d1) {
                    y1 = SWMM_FUDGE;
                }
                if !wet(d2) {
                    y2 = SWMM_FUDGE;
                }
            }
            SwmmClass::Subcritical => {}
        }
        let y_mid = 0.5 * (y1 + y2);
        Self {
            class,
            h1,
            h2,
            y1,
            y2,
            a1: k.section.area(y1),
            a2: k.section.area(y2),
            a_mid: k.section.area(y_mid),
            y_mid,
        }
    }
}

/// The terms of EPA SWMM 5's conduit momentum update (`dwflow.c`, `dwflow_findConduitFlow`).
struct SwmmTerms {
    /// Velocity, `Q / A_mid`.
    v: f64,
    /// Upstream-weighted area of the gravity term.
    a_wtd: f64,
    /// `dq3 + dq4`: the inertial terms.
    dq34: f64,
    /// `1 + dq1`: one plus the friction term.
    denom: f64,
}

/// Whether a section has a lid (EPA SWMM's `!xsect_isOpen`).
fn is_closed(s: &Section) -> bool {
    match *s {
        Section::Circular { .. } => true,
        Section::Trapezoid { closed, .. } => closed,
        Section::Shaped(ref sh) => !sh.is_open(),
        Section::Barrels { ref one, .. } => is_closed(one),
    }
}

/// EPA SWMM 5's momentum terms for conduit `k` at flow `q` (`dwflow.c`,
/// `dwflow_findConduitFlow`; public domain; spec 8). `a_old` is the mid-section area of the
/// previous step and `from_higher` whether the upstream head is at least the downstream one.
/// EPA SWMM's `h1 ≥ h2` compares heads raised to the end inverts; Inundate's levels are not
/// raised, which differs only when an end is dry.
fn swmm_momentum(
    k: &Conduit,
    e: &SwmmEnds,
    q: f64,
    a_old: f64,
    from_higher: bool,
    opts: &StepOptions,
    dt: f64,
) -> SwmmTerms {
    let g = opts.g;
    let s = &k.section;
    let full = s.depth();
    let hyd_rad = |y: f64| {
        let p = s.perimeter(y);
        if p > 0.0 { s.area(y) / p } else { 0.0 }
    };
    let (r1, r_mid) = (hyd_rad(e.y1), hyd_rad(e.y_mid));
    let is_full = e.y1 >= full && e.y2 >= full;
    let v = q / e.a_mid;
    // link_getFroude (link.c): zero for an empty conduit or a full closed one.
    let width = s.top_width(e.y_mid);
    let fr = if e.y_mid <= SWMM_FUDGE || (is_closed(s) && full - e.y_mid <= SWMM_FUDGE) {
        0.0
    } else if width > 0.0 {
        v.abs() / (g * e.a_mid / width).sqrt()
    } else {
        0.0
    };
    let mut sigma = if fr <= 0.5 {
        1.0
    } else if fr >= 1.0 {
        0.0
    } else {
        2.0 * (1.0 - fr)
    };
    // Upstream weighting of area and hydraulic radius by the Froude-based factor, whatever
    // the damping option (EPA SWMM's version of R. Dickinson's slope weighting).
    let rho = if !is_full && q > 0.0 && from_higher {
        sigma
    } else {
        1.0
    };
    let a_wtd = e.a1 + (e.a_mid - e.a1) * rho;
    let r_wtd = r1 + (r_mid - r1) * rho;
    if !opts.conduit_damping {
        sigma = 1.0; // INERTIAL_DAMPING NONE
    }
    if opts.momentum == Momentum::LocalInertial || (is_full && is_closed(s)) {
        sigma = 0.0;
    }
    let dq1 = if r_wtd > 0.0 {
        dt * g * k.n * k.n / r_wtd.powf(4.0 / 3.0) * v.abs()
    } else {
        0.0
    };
    let dq34 = if sigma > 0.0 {
        2.0 * v * (e.a_mid - a_old) * sigma + dt * v * v * (e.a2 - e.a1) / k.length * sigma
    } else {
        0.0
    };
    SwmmTerms {
        v,
        a_wtd,
        dq34,
        denom: 1.0 + dq1,
    }
}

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

use crate::newton::{ATOL_FLOOR, Edge, NewtonOptions, NewtonStats, SolveError, solve_with_known};
use crate::section::critical_depth;
use crate::swmm5;
pub use crate::swmm5::NormalFlowLimit;
use inundate_geom::{Hinges, Pixels, Prismatic, Section, VolumeFn};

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
#[derive(Debug, Clone, PartialEq)]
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
    /// Closed by a control rule (EPA SWMM's conduit `STATUS = CLOSED`, spec 6.2): it carries
    /// no flow, but still holds water.
    pub closed: bool,
    /// A culvert's inlet control (spec 6.1): its flow from `from` cannot exceed the rating
    /// of its inlet depth `η_from − z_from`.
    pub inlet_control: Option<crate::culvert::InletControl>,
    /// Local losses (EPA SWMM's `[LOSSES]`, spec 3.1): velocity heads lost at the `from` end,
    /// the `to` end and along the conduit.
    pub losses: Losses,
    /// The friction law of the full conduit (spec 3.3, force mains); Manning's `n` applies
    /// whenever it is not full.
    pub friction: Friction,
}

/// A full conduit's friction law (spec 3.3, force mains; EPA SWMM's `FORCE_MAIN`). Below full
/// depth every conduit takes Manning's law with its `n`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Friction {
    /// Manning's law with the conduit's `n`, full or not.
    #[default]
    Manning,
    /// Hazen–Williams with coefficient `c`: `u = 0.849 c R^0.63 S^0.54` (SI).
    HazenWilliams {
        /// The Hazen–Williams coefficient.
        c: f64,
    },
    /// Darcy–Weisbach, `S = f u² / (2 g D)` with `D = 4 R`, the friction factor `f` from
    /// Colebrook–White for the wall roughness and the water's kinematic viscosity.
    DarcyWeisbach {
        /// Wall roughness height, m.
        roughness: f64,
        /// Kinematic viscosity, m²/s.
        viscosity: f64,
    },
}

/// The Hazen–Williams constant of the SI form `u = k c R^0.63 S^0.54`.
pub const HAZEN_WILLIAMS_K: f64 = 0.849;

impl Friction {
    /// The friction rate `γ` (1/s) of a full conduit with speed `u` and hydraulic radius `r`:
    /// the momentum equation loses `γ Q`, which is `g A S` for the friction slope `S`.
    #[must_use]
    pub fn full_rate(&self, g: f64, u: f64, r: f64) -> Option<f64> {
        match *self {
            Self::Manning => None,
            _ if r <= 0.0 => Some(f64::INFINITY),
            // S = (|u| / (k c R^0.63))^(1/0.54); γ = g S / |u|. EPA SWMM 5.2.4 forcmain.c,
            // forcemain_getFricSlope, takes the exponents 1.852 and 0.63 · 1.852 = 1.1667.
            Self::HazenWilliams { c } => {
                let e = 1.0 / 0.54;
                Some(g * u.abs().powf(e - 1.0) / (HAZEN_WILLIAMS_K * c * r.powf(0.63)).powf(e))
            }
            Self::DarcyWeisbach {
                roughness,
                viscosity,
            } => {
                let d = 4.0 * r;
                let f = darcy_friction_factor(u.abs() * d / viscosity, roughness / d);
                Some(f * u.abs() / (2.0 * d))
            }
        }
    }
}

/// The Darcy friction factor at Reynolds number `re` and relative roughness `rel` (spec 3.3):
/// `64 / Re` up to 2000; Colebrook–White, solved to round-off, from 4000; linear in `Re`
/// between `0.032` and its value at 4000 in the transition, as EPA SWMM 5.2.4 interpolates it
/// (forcmain.c, forcemain_getFricFactor, which takes Swamee–Jain in place of Colebrook–White).
#[must_use]
pub fn darcy_friction_factor(re: f64, rel: f64) -> f64 {
    let re = re.max(10.0);
    if re <= 2000.0 {
        return 64.0 / re;
    }
    if re < 4000.0 {
        let f4 = darcy_friction_factor(4000.0, rel);
        return 0.032 + (f4 - 0.032) * (re - 2000.0) / 2000.0;
    }
    // Colebrook–White, 1/√f = −2 log10(rel/3.7 + 2.51/(Re √f)), by Newton's method on
    // x = 1/√f from the Swamee–Jain value.
    let sj = 0.25 / (rel / 3.7 + 5.74 / re.powf(0.9)).log10().powi(2);
    let mut x = 1.0 / sj.sqrt();
    for _ in 0..50 {
        let a = rel / 3.7 + 2.51 * x / re;
        let fx = x + 2.0 * a.log10();
        let dfx = 1.0 + 2.0 * (2.51 / re) / (a * std::f64::consts::LN_10);
        let next = x - fx / dfx;
        if (next - x).abs() <= 1e-15 * next.abs() {
            x = next;
            break;
        }
        x = next;
    }
    1.0 / (x * x)
}

/// A conduit's local-loss coefficients (spec 3.1, EPA SWMM's `[LOSSES]`): the head lost is
/// `entry u_from²/2g + exit u_to²/2g + avg u²/2g`, at the speeds at the `from` end, the `to` end
/// and the mean depth. A segment of a split conduit takes the entry loss if it is the first,
/// the exit loss if it is the last, and its share of the length of the average loss.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Losses {
    /// Entry (EPA SWMM's inlet) coefficient, at the `from` end.
    pub entry: f64,
    /// Exit (outlet) coefficient, at the `to` end.
    pub exit: f64,
    /// Average coefficient, at the mean depth.
    pub avg: f64,
}

impl Losses {
    /// No local losses.
    pub const NONE: Self = Self {
        entry: 0.0,
        exit: 0.0,
        avg: 0.0,
    };

    /// Whether every coefficient is zero.
    #[must_use]
    pub fn is_none(&self) -> bool {
        self.entry == 0.0 && self.exit == 0.0 && self.avg == 0.0
    }

    /// The loss rate `γ_L` (1/s) of a conduit of length `length` carrying `q`, with end areas
    /// `a_from` and `a_to` and mean area `a`: the momentum equation loses `γ_L Q`, which is
    /// `g A` times the slope `Σ K u²/(2 g L)`. An area at or below `a_min` contributes nothing
    /// (EPA SWMM 5.2.4 `dwflow.c`, `findLocalLosses`, public domain).
    #[must_use]
    pub fn rate(&self, q: f64, a_from: f64, a_to: f64, a: f64, length: f64, a_min: f64) -> f64 {
        let q = q.abs();
        let mut losses = 0.0;
        if a_from > a_min {
            losses += self.entry * (q / a_from);
        }
        if a_to > a_min {
            losses += self.exit * (q / a_to);
        }
        if a > a_min {
            losses += self.avg * (q / a);
        }
        losses / 2.0 / length
    }
}

/// Head below which an outlet's rating `c h^b` is replaced by the line through zero and
/// `(h_r, c h_r^b)`, m (spec 6.1). It bounds the secant conductance for `b < 1`; the flow is
/// changed only for heads under a millimetre.
pub const OUTLET_H_REG: f64 = 1e-3;

/// Head difference below which an exchange's orifice law is replaced by the line through zero,
/// m (spec 7). It bounds the law's slope; the flow changes only for heads under a millimetre.
pub const EXCHANGE_H_REG: f64 = 1e-3;

/// Inlet depth below which a pump's flow is scaled linearly to zero, m (spec 6.1): a pump
/// cannot draw from an empty inlet.
pub const PUMP_DRY_DEPTH: f64 = 1e-3;

/// Head, and difference of levels, below which an orifice's law is regularized, m (spec 6.1):
/// the flow changes only within a millimetre.
pub const ORIFICE_H_REG: f64 = 1e-3;

/// Villemonte's exponents for a submerged weir, as EPA SWMM 5.2.4 applies them to an orifice's
/// weir branch (`link.c`, `orifice_getInflow`).
const VILLEMONTE: (f64, f64) = (1.5, 0.385);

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
        /// Exponent `b ∈ [0, 3]` (spec 6.1).
        b: f64,
    },
    /// Head–flow pump curve: `(head rise, flow)` points, head ascending and flow not
    /// increasing, interpolated linearly and clipped at the ends (EPA SWMM types 3 and 5).
    /// Within `PUMP_DRY_DEPTH` of the `inlet` level the flow is scaled linearly to zero, so the
    /// pump cannot draw from an empty inlet (spec 6.1).
    Pump {
        /// The curve.
        curve: Vec<(f64, f64)>,
        /// The inlet's bottom, m: the `from` node's invert (`-∞` for a fixed head).
        inlet: f64,
        /// Its setting (spec 6.2): 0 when off, 1 at full speed. The flow is scaled by it; a
        /// variable-speed pump's head is also divided by its square, by the affinity laws.
        setting: f64,
        /// A variable-speed pump (EPA SWMM type 5).
        variable_speed: bool,
    },
    /// Pump whose flow is a rating of its inlet depth `η_from − inlet` (EPA SWMM types 4, 2 and
    /// 1, spec 6.1), whatever the outlet level: one-way, and regularized to zero within 1 mm of
    /// an empty inlet as an outlet's rating is. The step solves it exactly, fully implicit in
    /// the inlet level, so a steep rating (a step of EPA SWMM's types 1 and 2) neither
    /// overshoots nor chatters.
    DepthPump {
        /// The inlet's bottom, m.
        inlet: f64,
        /// `Q(depth)`: `(depth, flow)` points, depth increasing and flow non-decreasing,
        /// interpolated linearly and flat beyond the ends, as a [`RatingCurve::Table`].
        curve: Vec<(f64, f64)>,
        /// Its setting (spec 6.2): 0 when off, 1 at full speed; the flow is scaled by it.
        setting: f64,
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
        /// Weir coefficient `c_w P √(2g)`, m^(3/2)/s. `f64::INFINITY` leaves the orifice
        /// alone (OpenSWMM 6's default `COUPLING_LAW ORIFICE`, spec 7).
        weir: f64,
        /// Orifice coefficient `c_o A √(2g)`, m^(5/2)/s.
        orifice: f64,
        /// An inlet's capture curve (spec 7): `(head over the crest, flow)` points from
        /// `(0, 0)`, flows non-decreasing, linear between points and along the last segment
        /// beyond it. When given, it takes the weir's place for flow from the surface (`to`)
        /// into the manhole; flow out of the manhole keeps the weir.
        capture: Option<Vec<(f64, f64)>>,
    },
    /// EPA SWMM orifice (spec 6.1): a side or bottom opening, weir flow below its crown (side)
    /// or critical head (bottom), orifice flow above; two-way, from the higher level.
    Orifice {
        /// Crest level, m.
        crest: f64,
        /// Opening height `D`, m.
        height: f64,
        /// `C_d A √(2g)`, m^(5/2)/s.
        c_orif: f64,
        /// A bottom orifice's critical head `h_c = (C_d/0.414) A/P`, m; `None` for a side
        /// orifice.
        h_crit: Option<f64>,
    },
    /// EPA SWMM weir (spec 6.1): transverse, side-flow, V-notch or trapezoidal; two-way.
    Weir(Weir),
    /// EPA SWMM outlet (spec 6.1): a rating curve on the depth or the head over a crest;
    /// two-way unless gated.
    Rating(Rating),
    /// A structure that carries no flow: an orifice or weir closed by a control rule
    /// (setting 0, spec 6.2).
    Closed,
}

/// An EPA SWMM outlet's rating `Q = R(h)` (spec 6.1): a power law or a table, in SI.
#[derive(Debug, Clone, PartialEq)]
pub enum RatingCurve {
    /// `R(h) = c h^b`.
    Power {
        /// Coefficient, m^(3−b)/s.
        c: f64,
        /// Exponent, `0 ≤ b ≤ 3`.
        b: f64,
    },
    /// `(h, Q)` points, `h` increasing and `Q` non-decreasing, interpolated linearly and held
    /// at the first and last flows beyond them (EPA SWMM 5.2.4 `table.c`, `table_lookup`).
    Table(Vec<(f64, f64)>),
}

impl RatingCurve {
    /// Whether the rating is usable: a power law with `c > 0` and `0 ≤ b ≤ 3`, or a table
    /// with increasing heads, non-decreasing non-negative flows and some flow.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        match self {
            Self::Power { c, b } => c.is_finite() && *c > 0.0 && (0.0..=3.0).contains(b),
            Self::Table(t) => {
                !t.is_empty()
                    && t.iter()
                        .all(|(h, q)| h.is_finite() && q.is_finite() && *q >= 0.0)
                    && t.windows(2).all(|w| w[1].0 > w[0].0 && w[1].1 >= w[0].1)
                    && t[t.len() - 1].1 > 0.0
            }
        }
    }

    /// `R(h)` and its slope for `h > 0`, without regularization. A table's slope at a point
    /// is that of the segment below it.
    fn eval(&self, h: f64) -> (f64, f64) {
        match self {
            Self::Power { c, b } => (c * h.powf(*b), c * b * h.powf(b - 1.0)),
            Self::Table(t) => table_eval(t, h),
        }
    }

    /// `R(h)` regularized below `OUTLET_H_REG` by the line through zero and
    /// `(h_r, R(h_r))`, and zero for `h ≤ 0`, with its slope: continuous at zero head however
    /// the curve starts, and with a bounded slope.
    fn regularized(&self, h: f64) -> (f64, f64) {
        if h <= 0.0 {
            (0.0, 0.0)
        } else if h >= OUTLET_H_REG {
            self.eval(h)
        } else {
            let k = self.eval(OUTLET_H_REG).0 / OUTLET_H_REG;
            (k * h, k)
        }
    }
}

/// A table's `R(h)` and slope: linear between points, flat beyond the ends. The slope at a
/// point is that of the segment below it.
fn table_eval(t: &[(f64, f64)], h: f64) -> (f64, f64) {
    let (first, last) = (t[0], t[t.len() - 1]);
    if h <= first.0 {
        return (first.1, 0.0);
    }
    if h > last.0 {
        return (last.1, 0.0);
    }
    let i = t.partition_point(|&(x, _)| x < h) - 1;
    let ((x0, y0), (x1, y1)) = (t[i], t[i + 1]);
    let s = (y1 - y0) / (x1 - x0);
    (y0 + s * (h - x0), s)
}

/// An exchange's capture curve is usable: points from `(0, 0)`, heads increasing, flows
/// finite and non-decreasing, and some flow (spec 7).
fn capture_curve_is_valid(t: &[(f64, f64)]) -> bool {
    t.len() >= 2
        && t[0] == (0.0, 0.0)
        && t.iter().all(|(h, q)| h.is_finite() && q.is_finite())
        && t.windows(2).all(|w| w[1].0 > w[0].0 && w[1].1 >= w[0].1)
        && t[t.len() - 1].1 > 0.0
}

/// A capture curve's flow and slope at head `h > 0`: linear between points, and along the
/// last segment beyond the last point, so that it never caps the flow (spec 7). The slope at
/// a point is that of the segment below it.
fn capture_eval(t: &[(f64, f64)], h: f64) -> (f64, f64) {
    let i = (t.partition_point(|&(x, _)| x < h).max(1) - 1).min(t.len() - 2);
    let ((x0, y0), (x1, y1)) = (t[i], t[i + 1]);
    let s = (y1 - y0) / (x1 - x0);
    (y0 + s * (h - x0), s)
}

/// The weir term of an exchange at head `over > 0` above its crest, with its slope: the
/// capture curve for flow into the manhole when the exchange has one, else the weir
/// `weir · over^(3/2)` (infinite for the orifice alone, spec 7).
fn exchange_cap(weir: f64, capture: Option<&[(f64, f64)]>, over: f64, into: bool) -> (f64, f64) {
    match capture {
        Some(t) if into => capture_eval(t, over),
        _ => (weir * over.powf(1.5), 1.5 * weir * over.sqrt()),
    }
}

/// A depth pump's flow at inlet depth `d` (spec 6.1): its table, and within `PUMP_DRY_DEPTH`
/// of an empty inlet the line through zero and `(d_r, R(d_r))`; zero for `d ≤ 0`.
fn depth_pump_rate(t: &[(f64, f64)], d: f64) -> f64 {
    if d <= 0.0 {
        0.0
    } else if d >= PUMP_DRY_DEPTH {
        table_eval(t, d).0
    } else {
        table_eval(t, PUMP_DRY_DEPTH).0 * d / PUMP_DRY_DEPTH
    }
}

/// `Δt R(η − inlet)` for a depth pump's table (spec 6.1), as [`Hinges`]: zero up to the
/// inlet, the dry-inlet line to `PUMP_DRY_DEPTH`, then the table's segments, flat above it.
/// Pass A of a step adds it to the inlet's volume function, so the nested Newton solves the
/// pump's outflow exactly. `scale` is `Δt` times the pump's setting.
fn depth_pump_hinges(t: &[(f64, f64)], inlet: f64, scale: f64) -> Hinges {
    let mut depths = vec![0.0, PUMP_DRY_DEPTH];
    depths.extend(t.iter().map(|&(x, _)| x).filter(|&x| x > PUMP_DRY_DEPTH));
    let mut segs: Vec<(f64, f64)> = depths
        .windows(2)
        .map(|w| {
            let (r0, r1) = (depth_pump_rate(t, w[0]), depth_pump_rate(t, w[1]));
            (inlet + w[0], scale * ((r1 - r0) / (w[1] - w[0])).max(0.0))
        })
        .collect();
    segs.push((inlet + depths[depths.len() - 1], 0.0));
    // Levels that coincide after adding the inlet (far above sea level) are merged.
    segs.dedup_by(|b, a| b.0 <= a.0);
    Hinges::new(&segs)
}

/// An EPA SWMM outlet (spec 6.1; EPA SWMM 5.2.4 `link.c`, `outlet_getInflow` and
/// `outlet_getFlow`), in SI. With `up` and `down` the higher and lower levels, the flow runs
/// from `up` and is `R(h)`, with `h = up − crest` for a depth rating, or
/// `h = up − max(crest, down)` for a head rating.
#[derive(Debug, Clone, PartialEq)]
pub struct Rating {
    /// Crest level, m.
    pub crest: f64,
    /// The rating.
    pub curve: RatingCurve,
    /// A head rating (`/HEAD`); otherwise a depth rating (`/DEPTH`).
    pub head: bool,
    /// A flap gate: no flow from `to` to `from`.
    pub gated: bool,
    /// Its setting in `[0, 1]` (spec 6.2), which scales the flow: 0 is closed.
    pub setting: f64,
}

impl Rating {
    /// The law without the regularization near equal levels: `(Q, ∂Q/∂up, ∂Q/∂down)`.
    fn raw(&self, up: f64, down: f64) -> (f64, f64, f64) {
        if self.head && down > self.crest {
            let (q, dq) = self.curve.regularized(up - down);
            (q, dq, -dq)
        } else {
            let (q, dq) = self.curve.regularized(up - self.crest);
            (q, dq, 0.0)
        }
    }

    /// The law with the regularization of spec 6.1 near equal levels: `(Q, ∂Q/∂up,
    /// ∂Q/∂down)` for flow from `up` to `down`, `forward` when that is `from` to `to`. A depth
    /// rating depends on `up` alone, so EPA SWMM's flow reverses with a jump when the two
    /// levels cross above the crest; within 1 mm of equal levels the flow is the law at 1 mm
    /// of difference scaled linearly to zero, as for weirs.
    fn law(&self, up: f64, down: f64, forward: bool) -> (f64, f64, f64) {
        let (q, du, dd) = self.open_law(up, down, forward);
        if self.setting == 1.0 {
            (q, du, dd)
        } else {
            (self.setting * q, self.setting * du, self.setting * dd)
        }
    }

    /// [`Rating::law`] fully open.
    fn open_law(&self, up: f64, down: f64, forward: bool) -> (f64, f64, f64) {
        if self.gated && !forward {
            return (0.0, 0.0, 0.0);
        }
        let diff = up - down;
        if down > self.crest && diff < OUTLET_H_REG {
            let (q, du, dd) = self.raw(up, up - OUTLET_H_REG);
            let r = diff / OUTLET_H_REG;
            return (q * r, (du + dd) * r + q / OUTLET_H_REG, -q / OUTLET_H_REG);
        }
        self.raw(up, down)
    }
}

/// An EPA SWMM weir's law (spec 6.1; EPA SWMM 5.2.4 `link.c`, `weir_getInflow`,
/// `weir_getFlow`, `weir_validate`), in SI. With `h` the head over the crest:
/// - central section `Q₁ = c1 · max(L − 0.1 n h, 0)^m · h^p`, with `(m, p) = (1, 3/2)`, or
///   `(0.83, 1.67)` for a side-flow weir in its forward direction;
/// - end sections `Q₂ = c2 · h^{5/2}` (a V-notch, or a trapezoid's sloping sides).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weir {
    /// Crest level, m.
    pub crest: f64,
    /// Opening height, crest to crown, m.
    pub height: f64,
    /// Central-section coefficient `c1`, in SI (EPA SWMM's `C_d` converted).
    pub c1: f64,
    /// Crest length `L`, m.
    pub length: f64,
    /// Number of end contractions `n`.
    pub end_con: f64,
    /// A side-flow weir: `(m, p) = (0.83, 1.67)` forwards, a transverse weir backwards.
    pub side_flow: bool,
    /// Villemonte's exponent for the central section: 3/2, or 5/3 for a side-flow weir.
    pub villemonte: f64,
    /// End-section coefficient `c2`, m^(1/2)/s.
    pub c2: f64,
    /// Whether the weir surcharges: above its crown it becomes an equivalent orifice;
    /// otherwise its head is capped at its height.
    pub surcharge: bool,
    /// An EPA SWMM roadway weir (spec 6.1): `Q = C L h^{3/2}` with no crown, end sections or
    /// Villemonte factor; `c1` and `length` as for a transverse weir.
    pub roadway: Option<Roadway>,
}

/// How a roadway weir's discharge coefficient is found (EPA SWMM 5.2.4 `roadway.c`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Roadway {
    /// The weir's own `c1`, whatever the heads (no road width or surface given).
    Fixed,
    /// FHWA HDS-5's coefficient `C_r` of the head and road width, times its submergence
    /// factor `k_t` of the ratio of the downstream to the upstream head over the road.
    Hds5 {
        /// Road width in the direction of flow, m.
        width: f64,
        /// A gravel surface (otherwise paved).
        gravel: bool,
    },
}

/// Metres per foot: HDS-5's roadway tables are in feet.
const ROAD_FT: f64 = 0.3048;

/// `C_r` for `h/W ≤ 0.15`, against the head in ft, and for `h/W > 0.15`, against `h/W`, then
/// `k_t` against the submergence ratio (EPA SWMM 5.2.4 `roadway.c`, from FHWA/RD-86/108,
/// Figure 10); paved then gravel. Each is linear between points and held beyond its ends.
const CR_LOW: [&[(f64, f64)]; 2] = [
    &[(0.0, 2.85), (0.2, 2.95), (0.7, 3.03), (4.0, 3.05)],
    &[
        (0.0, 2.5),
        (0.5, 2.7),
        (1.0, 2.8),
        (1.5, 2.9),
        (2.0, 2.98),
        (2.5, 3.02),
        (3.0, 3.03),
        (4.0, 3.05),
    ],
];
const CR_HIGH: [&[(f64, f64)]; 2] = [&[(0.15, 3.05), (0.25, 3.10)], &[(0.15, 2.95), (0.30, 3.10)]];
const KT: [&[(f64, f64)]; 2] = [
    &[
        (0.8, 1.0),
        (0.85, 0.98),
        (0.90, 0.92),
        (0.93, 0.85),
        (0.95, 0.80),
        (0.97, 0.70),
        (0.98, 0.60),
        (0.99, 0.50),
        (1.00, 0.40),
    ],
    &[
        (0.75, 1.00),
        (0.80, 0.985),
        (0.83, 0.97),
        (0.86, 0.93),
        (0.89, 0.90),
        (0.90, 0.87),
        (0.92, 0.80),
        (0.94, 0.70),
        (0.96, 0.60),
        (0.98, 0.50),
        (0.99, 0.40),
        (1.00, 0.24),
    ],
];

/// The ratio `h/W` over which Inundate blends EPA SWMM's two `C_r` tables, from 0.15:
/// EPA SWMM switches at 0.15 with a jump (on gravel a fall, 3.05 to 2.95).
const ROAD_BLEND: f64 = 0.0075;

/// `y(x)` and its slope on a table held beyond its ends (EPA SWMM `roadway.c`, `getY`).
fn held(t: &[(f64, f64)], x: f64) -> (f64, f64) {
    let (first, last) = (t[0], t[t.len() - 1]);
    if x <= first.0 {
        return (first.1, 0.0);
    }
    if x >= last.0 {
        return (last.1, 0.0);
    }
    let k = t.partition_point(|&(a, _)| a < x).max(1);
    let ((x0, y0), (x1, y1)) = (t[k - 1], t[k]);
    let s = (y1 - y0) / (x1 - x0);
    (y0 + s * (x - x0), s)
}

impl Roadway {
    /// `C_r` and its slope against the head `h` ft, for road width `w` ft.
    fn cr(gravel: bool, h: f64, w: f64) -> (f64, f64) {
        let i = usize::from(gravel);
        let low = |h: f64| held(CR_LOW[i], h);
        let high = |h: f64| {
            let (c, s) = held(CR_HIGH[i], h / w);
            (c, s / w)
        };
        let r = h / w;
        if r <= 0.15 {
            low(h)
        } else if r >= 0.15 + ROAD_BLEND {
            high(h)
        } else {
            // Linear in h between the low table at h/W = 0.15 and the high one at the end of
            // the blend.
            let (h0, h1) = (0.15 * w, (0.15 + ROAD_BLEND) * w);
            let (c0, c1) = (low(h0).0, high(h1).0);
            let s = (c1 - c0) / (h1 - h0);
            (c0 + s * (h - h0), s)
        }
    }
}

impl Weir {
    /// A roadway weir's law without the regularization near equal levels (EPA SWMM 5.2.4
    /// `roadway.c`, `roadway_getInflow`): `Q = C L u^{3/2}`, `u` the head over the road, with
    /// `C = C_r(u) k_t(w/u)` in feet for an HDS-5 coefficient, and `(Q, ∂Q/∂up, ∂Q/∂down)`.
    fn road(&self, road: Roadway, up: f64, down: f64) -> (f64, f64, f64) {
        let u = up - self.crest;
        if u <= 0.0 {
            return (0.0, 0.0, 0.0);
        }
        match road {
            Roadway::Fixed => {
                let q = self.c1 * self.length * u.powf(1.5);
                (q, 1.5 * q / u, 0.0)
            }
            Roadway::Hds5 { width, gravel } => {
                let (h, w, t) = (u / ROAD_FT, width / ROAD_FT, (down - self.crest) / ROAD_FT);
                let l = self.length / ROAD_FT;
                let (cr, dcr) = Self::road_cr(gravel, h, w);
                let (kt, dkt) = if t > 0.0 {
                    held(KT[usize::from(gravel)], t / h)
                } else {
                    (1.0, 0.0)
                };
                let f = l * h.powf(1.5);
                let q = cr * kt * f;
                // In ft and cfs; ∂/∂h and ∂/∂t, with r = t/h.
                let dq_dh =
                    l * h.sqrt() * (1.5 * cr * kt + h * dcr * kt) - cr * dkt * f * t / (h * h);
                let dq_dt = cr * dkt * f / h;
                let ft3 = ROAD_FT * ROAD_FT * ROAD_FT;
                (ft3 * q, ft3 / ROAD_FT * dq_dh, ft3 / ROAD_FT * dq_dt)
            }
        }
    }

    fn road_cr(gravel: bool, h: f64, w: f64) -> (f64, f64) {
        if w > 0.0 {
            Roadway::cr(gravel, h, w)
        } else {
            (0.0, 0.0)
        }
    }
}

impl Weir {
    /// The free weir flow at head `h ≥ 0` and its slope: the sections' sum. With end
    /// contractions the central section's flow peaks where `∂Q₁/∂h = 0`, at
    /// `h* = p L / (0.1 n (p + m))`, and is held there (spec 6.1): EPA SWMM's formula falls
    /// beyond it, which a monotone law cannot.
    fn free(&self, h: f64, forward: bool) -> (f64, f64) {
        if h <= 0.0 {
            return (0.0, 0.0);
        }
        let (m, p) = if forward && self.side_flow {
            (0.83, 1.67)
        } else {
            (1.0, 1.5)
        };
        let a = 0.1 * self.end_con;
        let h_star = if a > 0.0 {
            p * self.length / (a * (p + m))
        } else {
            f64::INFINITY
        };
        let he = h.min(h_star);
        let l_eff = (self.length - a * he).max(0.0);
        let q1 = self.c1 * l_eff.powf(m) * he.powf(p);
        let dq1 = if h < h_star && l_eff > 0.0 {
            self.c1
                * (p * l_eff.powf(m) * he.powf(p - 1.0) - a * m * l_eff.powf(m - 1.0) * he.powf(p))
        } else {
            0.0
        };
        let q2 = self.c2 * h.powf(2.5);
        (q1 + q2, dq1 + 2.5 * q2 / h)
    }

    /// The equivalent orifice coefficient of a surcharged weir, EPA SWMM's `cSurcharge`: the
    /// free flow at the crown over `√(height/2)`.
    fn c_surcharge(&self) -> f64 {
        self.free(self.height, true).0 / (self.height / 2.0).sqrt()
    }

    /// The law without the regularization near equal levels: `(Q, ∂Q/∂up, ∂Q/∂down)`.
    fn raw(&self, up: f64, down: f64, forward: bool) -> (f64, f64, f64) {
        if let Some(road) = self.roadway {
            return self.road(road, up, down);
        }
        let u = up - self.crest;
        if u <= 0.0 {
            return (0.0, 0.0, 0.0);
        }
        let (h, dh) = if self.surcharge || u < self.height {
            (u, 1.0)
        } else {
            (self.height, 0.0)
        };
        // Sections, each with its own Villemonte exponent when `down` is above the crest.
        let (q_all, dq_all) = self.free(h, forward);
        let q2 = if h > 0.0 { self.c2 * h.powf(2.5) } else { 0.0 };
        let dq2 = if h > 0.0 { 2.5 * q2 / h } else { 0.0 };
        let (q1, dq1) = (q_all - q2, dq_all - dq2);
        let w = down - self.crest;
        let factor = |pw: f64| -> (f64, f64) {
            if w <= 0.0 {
                return (1.0, 0.0);
            }
            let r = w / u;
            let s = r.powf(pw);
            if s >= 1.0 {
                return (0.0, 0.0);
            }
            let f = (1.0 - s).powf(VILLEMONTE.1);
            let df_dr = -VILLEMONTE.1 * pw * r.powf(pw - 1.0) * (1.0 - s).powf(VILLEMONTE.1 - 1.0);
            (f, df_dr)
        };
        let (f1, df1) = factor(self.villemonte);
        let (f2, df2) = factor(2.5);
        let r_u = if w > 0.0 { -w / (u * u) } else { 0.0 };
        let r_w = if w > 0.0 { 1.0 / u } else { 0.0 };
        let weir = (
            q1 * f1 + q2 * f2,
            (dq1 * f1 + dq2 * f2) * dh + (q1 * df1 + q2 * df2) * r_u,
            (q1 * df1 + q2 * df2) * r_w,
        );
        if !(self.surcharge && u >= self.height) {
            return weir;
        }
        // Surcharged: the equivalent orifice on the head over the higher of mid-opening and
        // `down`; the lesser of it and the weir, continued, as for orifices (spec 6.1).
        let mid = self.crest + self.height / 2.0;
        let (head, dh_dd) = if down > mid {
            (up - down, -1.0)
        } else {
            (up - mid, 0.0)
        };
        let c_s = self.c_surcharge();
        let orifice = if head <= 0.0 {
            (0.0, 0.0, 0.0)
        } else if head >= ORIFICE_H_REG {
            let q = c_s * head.sqrt();
            (q, 0.5 * q / head, 0.5 * q / head * dh_dd)
        } else {
            let k = c_s / ORIFICE_H_REG.sqrt();
            (k * head, k, k * dh_dd)
        };
        if weir.0 < orifice.0 { weir } else { orifice }
    }

    /// The law with the regularization of spec 6.1 near equal levels: `(Q, ∂Q/∂up,
    /// ∂Q/∂down)` for flow from `up` to `down`, `forward` when that is `from` to `to`.
    fn law(&self, up: f64, down: f64, forward: bool) -> (f64, f64, f64) {
        let diff = up - down;
        if down > self.crest && diff < ORIFICE_H_REG {
            let (q, du, dd) = self.raw(up, up - ORIFICE_H_REG, forward);
            let r = diff / ORIFICE_H_REG;
            return (q * r, (du + dd) * r + q / ORIFICE_H_REG, -q / ORIFICE_H_REG);
        }
        self.raw(up, down, forward)
    }
}

impl StructureKind {
    /// Whether the structure is a pump: its flow may run uphill, and its control level is the
    /// floor of its inlet, below which it cannot draw.
    #[must_use]
    pub fn lifts(&self) -> bool {
        matches!(self, Self::Pump { .. } | Self::DepthPump { .. })
    }

    /// Whether flow may only run from `from` to `to` (outlets and pumps); exchanges are
    /// two-way.
    #[must_use]
    pub fn one_way(&self) -> bool {
        match self {
            Self::Exchange { .. } | Self::Orifice { .. } | Self::Weir(_) | Self::Closed => false,
            Self::Rating(r) => r.gated,
            Self::Outlet { .. } | Self::Pump { .. } | Self::DepthPump { .. } => true,
        }
    }
}

/// An orifice's law (spec 6.1; EPA SWMM 5.2.4 `link.c`, `orifice_getInflow`,
/// `orifice_getFlow`), without the regularization near equal levels: `(Q, ∂Q/∂up, ∂Q/∂down)`
/// for the higher level `up` and the lower `down`. Above the switch from weir to orifice flow
/// it is the lesser of the two, which is EPA SWMM's law when the lower side is below the crest
/// and removes its jump at the switch when submerged (spec 6.1).
#[allow(clippy::many_single_char_names)]
fn orifice_raw(
    crest: f64,
    height: f64,
    c_orif: f64,
    h_crit: Option<f64>,
    up: f64,
    down: f64,
) -> (f64, f64, f64) {
    let u = up - crest;
    if u <= 0.0 {
        return (0.0, 0.0, 0.0);
    }
    // Weir branch: Q = cw (x/x_c)^1.5 on the head x, with Villemonte's factor when `down` is
    // above the crest. A side orifice's head is u; a bottom orifice's is up − max(crest, down).
    let (head, x_c, cw, dhead_ddown) = match h_crit {
        None => (u, height, c_orif * (height / 2.0).sqrt(), 0.0),
        Some(hc) => {
            let (h, d) = if down > crest {
                (up - down, -1.0)
            } else {
                (u, 0.0)
            };
            (h, hc, c_orif * hc.sqrt(), d)
        }
    };
    if head <= 0.0 {
        return (0.0, 0.0, 0.0);
    }
    let weir = {
        let q0 = cw * (head / x_c).powf(1.5);
        let dq0 = 1.5 * q0 / head;
        let (mut q, mut du, mut dd) = (q0, dq0, dq0 * dhead_ddown);
        let w = down - crest;
        if w > 0.0 {
            let (a, b) = VILLEMONTE;
            let s = (w / u).powf(a);
            let v = (1.0 - s).max(0.0).powf(b);
            let dv_ds = if s < 1.0 {
                -b * (1.0 - s).powf(b - 1.0)
            } else {
                0.0
            };
            let (ds_du, ds_dw) = (-a * s / u, a * s / w);
            du = du * v + q0 * dv_ds * ds_du;
            dd = dd * v + q0 * dv_ds * ds_dw;
            q = q0 * v;
        }
        (q, du, dd)
    };
    if head < x_c {
        return weir;
    }
    // Orifice branch. A side orifice's head is over the higher of mid-opening and `down`.
    let (h, dh_ddown) = match h_crit {
        None => {
            let mid = crest + height / 2.0;
            if down > mid {
                (up - down, -1.0)
            } else {
                (up - mid, 0.0)
            }
        }
        Some(_) => (head, dhead_ddown),
    };
    let orifice = if h <= 0.0 {
        (0.0, 0.0, 0.0)
    } else if h >= ORIFICE_H_REG {
        let q = c_orif * h.sqrt();
        let dq = 0.5 * q / h;
        (q, dq, dq * dh_ddown)
    } else {
        let k = c_orif / ORIFICE_H_REG.sqrt();
        (k * h, k, k * dh_ddown)
    };
    if weir.0 < orifice.0 { weir } else { orifice }
}

/// An orifice's law with the regularization of spec 6.1: within [`ORIFICE_H_REG`] of equal
/// levels, with `down` above the crest, the law at that difference scaled linearly to zero.
/// Returns `(Q, ∂Q/∂up, ∂Q/∂down)`.
fn orifice_law(
    crest: f64,
    height: f64,
    c_orif: f64,
    h_crit: Option<f64>,
    up: f64,
    down: f64,
) -> (f64, f64, f64) {
    let diff = up - down;
    if down > crest && diff < ORIFICE_H_REG {
        let (q, du, dd) = orifice_raw(crest, height, c_orif, h_crit, up, up - ORIFICE_H_REG);
        let r = diff / ORIFICE_H_REG;
        return (q * r, (du + dd) * r + q / ORIFICE_H_REG, -q / ORIFICE_H_REG);
    }
    orifice_raw(crest, height, c_orif, h_crit, up, down)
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
            StructureKind::Closed => {}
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
                capture,
            } => {
                if !(crest.is_finite() && *weir > 0.0 && *orifice > 0.0) {
                    return Err(format!(
                        "exchange needs a finite crest and positive coefficients: {self:?}"
                    ));
                }
                if let Some(t) = capture
                    && !capture_curve_is_valid(t)
                {
                    return Err(format!(
                        "an exchange's capture curve needs points from (0, 0) with increasing \
heads, non-decreasing finite flows and some flow: {self:?}"
                    ));
                }
            }
            &StructureKind::Orifice {
                crest,
                height,
                c_orif,
                h_crit,
            } => {
                if !(crest.is_finite()
                    && height.is_finite()
                    && height > 0.0
                    && c_orif.is_finite()
                    && c_orif > 0.0
                    && h_crit.is_none_or(|h| h.is_finite() && h > 0.0))
                {
                    return Err(format!(
                        "orifice needs a finite crest, a positive height and coefficient, and a \
positive critical head: {self:?}"
                    ));
                }
            }
            StructureKind::Weir(w) => {
                let finite_pos = |x: f64| x.is_finite() && x >= 0.0;
                if !(w.crest.is_finite()
                    && w.height.is_finite()
                    && w.height > 0.0
                    && finite_pos(w.c1)
                    && finite_pos(w.length)
                    && finite_pos(w.end_con)
                    && finite_pos(w.c2)
                    && w.c1 * w.length + w.c2 > 0.0
                    && [1.5, 5.0 / 3.0, 2.5].contains(&w.villemonte))
                {
                    return Err(format!(
                        "weir needs a finite crest, a positive height, non-negative \
coefficients with some flow, and a Villemonte exponent of 3/2, 5/3 or 5/2: {self:?}"
                    ));
                }
            }
            StructureKind::Rating(r) => {
                if !(r.crest.is_finite() && r.curve.is_valid() && (0.0..=1.0).contains(&r.setting))
                {
                    return Err(format!(
                        "rating needs a finite crest and a power law with c > 0 and 0 ≤ b ≤ 3, \
or a table with increasing heads, non-decreasing non-negative flows and some flow, and a \
setting in [0, 1]: {self:?}"
                    ));
                }
            }
            StructureKind::DepthPump {
                inlet,
                curve,
                setting,
            } => {
                if !(inlet.is_finite()
                    && RatingCurve::Table(curve.clone()).is_valid()
                    && setting.is_finite()
                    && *setting >= 0.0)
                {
                    return Err(format!(
                        "depth pump needs a finite inlet, a valid rising rating and a setting \
≥ 0: {self:?}"
                    ));
                }
            }
            StructureKind::Pump {
                curve,
                inlet,
                setting,
                ..
            } => {
                if inlet.is_nan() || *inlet == f64::INFINITY {
                    return Err(format!("pump needs an inlet level: {self:?}"));
                }
                if !(setting.is_finite() && *setting >= 0.0) {
                    return Err(format!("pump setting must be finite and ≥ 0: {self:?}"));
                }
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

    /// The level that controls the structure's free regime: an outlet's `z_outlet`, an
    /// exchange's crest; `None` for a pump.
    #[must_use]
    pub fn control_level(&self) -> Option<f64> {
        match self.kind {
            StructureKind::Outlet { z_outlet, .. } => Some(z_outlet),
            StructureKind::Exchange { crest, .. } | StructureKind::Orifice { crest, .. } => {
                Some(crest)
            }
            StructureKind::Weir(w) => Some(w.crest),
            StructureKind::Rating(Rating { crest, .. }) => Some(crest),
            StructureKind::Closed => None,
            // A pump's floor: it cannot draw its inlet below its bottom.
            StructureKind::DepthPump { inlet, .. } | StructureKind::Pump { inlet, .. } => {
                inlet.is_finite().then_some(inlet)
            }
        }
    }

    /// The flow in the free regime (the receiving side at or below the control level) with
    /// the upstream level at `up`: an outlet's regularized rating, the lesser of an
    /// exchange's weir and orifice, an orifice's or weir's law; zero for a pump. `forward` is
    /// whether `up` is the `from` end (a side-flow weir's law depends on the direction).
    #[must_use]
    pub fn free_flow(&self, up: f64, forward: bool) -> f64 {
        if let StructureKind::Outlet { z_outlet, c, b } = self.kind {
            return outlet_rating(up - z_outlet, c, b).0;
        }
        if let StructureKind::Weir(w) = self.kind {
            return w.law(up, w.crest, forward).0;
        }
        if let StructureKind::Rating(r) = &self.kind {
            return r.law(up, r.crest, forward).0;
        }
        if let StructureKind::Orifice {
            crest,
            height,
            c_orif,
            h_crit,
        } = self.kind
        {
            return orifice_law(crest, height, c_orif, h_crit, up, crest).0;
        }
        let StructureKind::Exchange {
            crest,
            weir,
            orifice,
            ref capture,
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
        exchange_cap(weir, capture.as_deref(), over, !forward)
            .0
            .min(qo)
    }

    /// The slope of [`Self::free_flow`] at `up`, in the direction `forward`.
    #[must_use]
    pub fn free_slope(&self, up: f64, forward: bool) -> f64 {
        if let StructureKind::Outlet { z_outlet, c, b } = self.kind {
            return outlet_rating(up - z_outlet, c, b).1;
        }
        if let StructureKind::Weir(w) = self.kind {
            return w.law(up, w.crest, forward).1;
        }
        if let StructureKind::Rating(r) = &self.kind {
            return r.law(up, r.crest, forward).1;
        }
        if let StructureKind::Orifice {
            crest,
            height,
            c_orif,
            h_crit,
        } = self.kind
        {
            return orifice_law(crest, height, c_orif, h_crit, up, crest).1;
        }
        let StructureKind::Exchange {
            crest,
            weir,
            orifice,
            ref capture,
        } = self.kind
        else {
            return 0.0;
        };
        let over = up - crest;
        if over <= 0.0 {
            return 0.0;
        }
        let (qw, dqw) = exchange_cap(weir, capture.as_deref(), over, !forward);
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
    ///
    /// In the free regime (the receiving level at or below the control level) the law depends
    /// on the upstream level only, so this form is its tangent only while the receiving level
    /// is fixed (a fixed head). Between two volumes [`step`] solves the free regime separately
    /// (spec 6.1, 7).
    #[must_use]
    pub fn linearize(&self, eta_from: f64, eta_to: f64) -> (f64, f64) {
        match &self.kind {
            StructureKind::Closed => (0.0, 0.0),
            StructureKind::Outlet { z_outlet, c, b } => {
                let z_star = z_outlet.max(eta_to);
                let h = eta_from - z_star;
                if h <= 0.0 {
                    return (0.0, 0.0);
                }
                // Tangent of the regularized rating at this head (spec 6.1). If the downstream
                // level controls (submerged), f depends on η_from − η_to; otherwise on η_from
                // alone, and the fixed control level z* is folded into a.
                let (f, df) = outlet_rating(h, *c, *b);
                (f - df * (eta_from - eta_to), df)
            }
            StructureKind::Exchange {
                crest,
                weir,
                orifice,
                capture,
            } => {
                let (up, down) = (eta_from.max(eta_to), eta_from.min(eta_to));
                let sign = if eta_from >= eta_to { 1.0 } else { -1.0 };
                let over = up - crest;
                if over <= 0.0 {
                    return (0.0, 0.0);
                }
                // Weir branch, or the capture curve into the manhole (depends on the higher
                // level only).
                let (qw, dqw) = exchange_cap(*weir, capture.as_deref(), over, eta_to > eta_from);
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
            &StructureKind::Orifice {
                crest,
                height,
                c_orif,
                h_crit,
            } => {
                let (up, down) = (eta_from.max(eta_to), eta_from.min(eta_to));
                let sign = if eta_from >= eta_to { 1.0 } else { -1.0 };
                let (q, du, dd) = orifice_law(crest, height, c_orif, h_crit, up, down);
                // Free (the lower side at or below the crest): the law depends on `up` alone.
                // Submerged: the symmetric link's single slope is the mean of the two (spec 6.1).
                let k = if down <= crest { du } else { 0.5 * (du - dd) };
                (sign * q - k * (eta_from - eta_to), k)
            }
            StructureKind::Weir(w) => {
                let forward = eta_from >= eta_to;
                let (up, down) = (eta_from.max(eta_to), eta_from.min(eta_to));
                let sign = if forward { 1.0 } else { -1.0 };
                let (q, du, dd) = w.law(up, down, forward);
                let k = if down <= w.crest { du } else { 0.5 * (du - dd) };
                (sign * q - k * (eta_from - eta_to), k)
            }
            StructureKind::Rating(r) => {
                let forward = eta_from >= eta_to;
                let (up, down) = (eta_from.max(eta_to), eta_from.min(eta_to));
                let sign = if forward { 1.0 } else { -1.0 };
                let (q, du, dd) = r.law(up, down, forward);
                let k = if down <= r.crest { du } else { 0.5 * (du - dd) };
                (sign * q - k * (eta_from - eta_to), k)
            }
            // The inlet depth alone sets the flow, whatever the outlet level: its value here,
            // with no slope in η_from − η_to. The step solves it exactly in η_from (spec 6.1).
            StructureKind::DepthPump {
                inlet,
                curve,
                setting,
            } => {
                if *setting > 0.0 {
                    (setting * depth_pump_rate(curve, eta_from - inlet), 0.0)
                } else {
                    (0.0, 0.0)
                }
            }
            StructureKind::Pump {
                curve,
                inlet,
                setting,
                variable_speed,
            } => {
                let depth = eta_from - inlet;
                if *setting <= 0.0 || depth < 0.0 {
                    return (0.0, 0.0);
                }
                // At speed σ a variable-speed pump delivers σ Q(H / σ²) (EPA SWMM
                // pump_getInflow); any pump's flow is scaled by its setting.
                let sigma = *setting;
                let s2 = if *variable_speed { sigma * sigma } else { 1.0 };
                let rise = (eta_to - eta_from) / s2;
                let first = curve[0];
                let last = curve[curve.len() - 1];
                // The curve's segment at this rise as Q = a + k (η_from − η_to): the segment
                // itself, exact while the operating point stays on it; flat beyond the ends.
                let (a, k) = if rise <= first.0 {
                    (first.1, 0.0)
                } else if rise >= last.0 {
                    (last.1, 0.0)
                } else {
                    let i = curve.partition_point(|&(h, _)| h <= rise) - 1;
                    let ((h0, q0), (h1, q1)) = (curve[i], curve[i + 1]);
                    let s = (q1 - q0) / (h1 - h0);
                    (q0 - s * h0, -s)
                };
                let (a, k) = (sigma * a, sigma * k / s2);
                if depth >= PUMP_DRY_DEPTH {
                    return (a, k);
                }
                // Near an empty inlet: Q = (depth / d_r) H(rise), tangent in η_from (spec 6.1).
                let h_q = a + k * (eta_from - eta_to);
                let r = depth / PUMP_DRY_DEPTH;
                let k = h_q / PUMP_DRY_DEPTH + r * k;
                (r * h_q - k * (eta_from - eta_to), k)
            }
        }
    }
}

/// A 2D face between two cells (spec 3.2). Its flow area at level `η` is
/// `Σ w_p max(0, η − z_p)` over the pixels along the face, and its wet width `Σ_{z_p ≤ η} w_p`.
/// Under full momentum, advection along the face normal is momentum-conservative and upwind
/// (spec 4.3); under Stelling–Duinmeijer the cross terms are included too.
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
    /// The speed of a known inflow beyond (in this face's direction, m/s), where the edge
    /// sets it (supercritical inflow, spec 3.2); otherwise the inflow is taken at this face's
    /// area.
    pub beyond_speed: [Option<f64>; 2],
    /// The parallel faces on the low and high transverse side, if any: on an x-face, the
    /// x-faces south and north of it. Used by the cross terms (spec 4.3).
    pub side: [Option<usize>; 2],
    /// The transverse faces bounding this face's momentum control volume: `[low, high]`
    /// sides, each `[from cell's, to cell's]`. Their positive direction must run from the low
    /// side to the high side. Absent faces carry no flow.
    pub corner: [[Option<usize>; 2]; 2],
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
    /// Implicitness `θ`, from 0.7 to 1 (spec 4.1). 1 (the default) is the most robust; lower
    /// values damp gravity waves less (`docs/results/stage2a-theta.md`). With the
    /// explicit-outflow limiter, the random-network sweep is clean for every `θ` from 1/2.
    pub theta: f64,
    /// Also allow `θ ∈ [1/2, 0.7)`, for research (spec 4.1): at 0.6 and below A1F-040 went unstable.
    pub experimental_theta: bool,
    /// Momentum model.
    pub momentum: Momentum,
    /// The advection scheme of conduits (spec 4.3).
    pub conduit_advection: ConduitAdvection,
    /// EPA SWMM's partial inertial damping of conduit advection (`INERTIAL_DAMPING PARTIAL`).
    /// Off by default: conduits keep the full advection term at every Froude number (spec 4.3).
    /// The SWMM 5 compatibility mode sets it from the file (spec 8); `--partial-damping` turns
    /// it on in the core engine, for comparison.
    pub conduit_damping: bool,
    /// A conduit's friction radius and pressure area are weighted towards its upstream end as
    /// the Froude number rises from 1/2 to 1 (spec 3.1). On by default; off restores the mean
    /// of the end depths at every Froude number, for comparison.
    pub upwind_area: bool,
    /// Water accelerating into a conduit from a slower node loses its velocity head at the
    /// entrance (Bernoulli), and the entrance passes no more than critical flow for the node's
    /// energy (spec 3.1, entrance energy). Applies with the full momentum equation and upwinded
    /// conduit advection. Off by default: decided once per step from time-`n` levels, it costs
    /// 1.4 to 1.7 times the wall time on real networks (`docs/results/entrance-energy.md`) until
    /// it is made implicit.
    pub entrance_energy: bool,
    /// Least weight of the new flow in each structure's volume transfer over a step: 1/2 is
    /// trapezoidal (EPA SWMM averages old and new flows), 1 fully implicit. Each structure
    /// raises it to `1 − 1/z` when stiff (spec 6.1).
    pub structure_theta: f64,
    /// Gravity, m/s².
    pub g: f64,
    /// Nonlinear solver settings.
    pub newton: NewtonOptions,
    /// The advection scheme of 2D faces (spec 4.3).
    pub face_advection: FaceAdvection,
    /// A 2D face's flow area at its upwind cell's level, by the direction of its time-`n`
    /// flow, as Stelling and Duinmeijer (2003) take it (the default); `false`: at the higher
    /// of its two cells' levels (Bates et al. 2010). Spec 3.2.
    pub upwind_face_depth: bool,
    /// A still conduit's Courant limit from the flow the water at its higher end can start
    /// (spec 4.4, reachable flow); `false`: no limit from a conduit that carries nothing.
    pub reachable_courant: bool,
    /// An optional accuracy limit on 2D faces: `(|u| + √(g h)) Δt / L ≤ wave_courant` on every
    /// wet face, `h` its hydraulic depth (spec 4.4). Not needed for stability; for rapidly
    /// varied flow and refinement studies at a fixed Courant number.
    pub wave_courant: Option<f64>,
    /// EPA SWMM's `NORMAL_FLOW_LIMITED` for conduits, in the SWMM 5 compatibility mode only
    /// (spec 8). `None`: no limit (the default engine).
    pub normal_flow_limit: Option<NormalFlowLimit>,
    /// EPA SWMM 5's dynamic-wave momentum terms for conduits, in the SWMM 5 compatibility
    /// mode only (spec 8). `false`: Inundate's conservative advection (the default engine).
    pub swmm_momentum: bool,
}

/// The advection scheme of conduits (spec 4.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ConduitAdvection {
    /// Stage 1a: `σ Q² (1/A_to − 1/A_from) / L`, each conduit with its own flow and the
    /// areas at its two ends. A centred difference along a chain of conduits: at Froude
    /// numbers from about 0.75 to 1.3 without damping, steady flow oscillates
    /// (`docs/results/stage1b-conduit-upwind.md`).
    EndAreas,
    /// The momentum flux at a node is `Q̄ |u|` of the conduits that feed it, as for 2D faces
    /// (spec 4.3); each conduit's advection is the difference of the fluxes at its two
    /// nodes. The default.
    #[default]
    Upwind,
}

/// The node momentum fluxes (spec 4.3) and conduit entrances (spec 3.1) at time `n`, both
/// empty unless conduits advect by upwind node fluxes with full momentum. An entrance's drop
/// lowers its conduit's upstream end, so the fluxes are computed again with the drops, as the
/// conduit loop and [`stable_dt`] both see them.
fn node_flux_and_entrances(
    net: &Network,
    state: &State,
    sources: &[f64],
    opts: &StepOptions,
    a_crit: &mut [Option<f64>],
) -> (Vec<Option<NodeFlux>>, Vec<Option<Entrance>>) {
    if opts.conduit_advection != ConduitAdvection::Upwind
        || opts.momentum != Momentum::Full
        || opts.swmm_momentum
    {
        return (Vec::new(), Vec::new());
    }
    let (nv, g) = (net.volumes.len(), opts.g);
    let first = conduit_node_flux(net, state, sources, nv, g, a_crit, &[]);
    if !opts.entrance_energy {
        return (first, Vec::new());
    }
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    let entrances: Vec<Option<Entrance>> = net
        .conduits
        .iter()
        .enumerate()
        .map(|(j, k)| {
            let depths = (level(k.from) - k.z_from, level(k.to) - k.z_to);
            entrance_state(k, state.q[j], depths, &first, g)
        })
        .collect();
    if entrances.iter().all(Option::is_none) {
        return (first, entrances);
    }
    let drops: Vec<f64> = entrances
        .iter()
        .map(|e| e.map_or(0.0, |e| e.drop))
        .collect();
    (
        conduit_node_flux(net, state, sources, nv, g, a_crit, &drops),
        entrances,
    )
}

/// The area at critical depth of conduit `j` for its time-`n` flow `q`, computed once per step
/// and kept in `cache`: the conduit loop and [`conduit_node_flux`] both need it for the same
/// `q`, and the bisection in [`critical_depth`] is the costliest part of a conduit's update.
fn critical_area(cache: &mut [Option<f64>], j: usize, section: &Section, q: f64, g: f64) -> f64 {
    *cache[j].get_or_insert_with(|| section.area(critical_depth(section, q.abs(), g)))
}

/// The momentum flux `Q̄ |u|` at each volume fed by a conduit at time `n` (spec 4.3): `Q̄` the
/// mean of the total flow into and out of it through conduits, and `|u|` the speed of the
/// conduits that feed it, weighted by their flow. `None` for a volume no conduit feeds. A
/// conduit's speed is its flow over its area at the mean of its end depths.
fn conduit_node_flux(
    net: &Network,
    state: &State,
    sources: &[f64],
    nv: usize,
    g: f64,
    a_crit: &mut [Option<f64>],
    drops: &[f64],
) -> Vec<Option<NodeFlux>> {
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    let (mut q_in, mut q_out, mut qu_in) = (vec![0.0; nv], vec![0.0; nv], vec![0.0; nv]);
    for (j, k) in net.conduits.iter().enumerate() {
        let q = state.q[j];
        // An entrance's drop lowers the conduit's upstream end (spec 3.1, entrance energy).
        let drop = drops.get(j).copied().unwrap_or(0.0);
        let (df, dt_) = if q > 0.0 { (drop, 0.0) } else { (0.0, drop) };
        let h = 0.5
            * ((level(k.from) - k.z_from - df).max(0.0) + (level(k.to) - k.z_to - dt_).max(0.0));
        let a = k.section.area(h);
        if a <= 0.0 || h < SD_FILM_DEPTH {
            continue;
        }
        // A conduit passes its flow at no less than critical depth, as at its ends below.
        let a = if q != 0.0 {
            a.max(critical_area(a_crit, j, &k.section, q, g))
        } else {
            a
        };
        let (up, down) = if q >= 0.0 {
            (k.from, k.to)
        } else {
            (k.to, k.from)
        };
        if let End::Volume(i) = down {
            q_in[i] += q.abs();
            qu_in[i] += q.abs() * (q / a).abs();
        }
        if let End::Volume(i) = up {
            q_out[i] += q.abs();
        }
    }
    // Structures carry no momentum flux, but the flow they take out of a node takes its share
    // of the feeders' flux with it, out of the conduit network. So does a withdrawal (a
    // negative inflow), such as a water network's demand (spec 4.3).
    let mut q_out_all = q_out.clone();
    for (q, s) in q_out_all.iter_mut().zip(sources) {
        *q += (-s).max(0.0);
    }
    let nc = net.conduits.len();
    for (s, st) in net.structures.iter().enumerate() {
        let q = state.q[nc + s];
        let up = if q >= 0.0 { st.from } else { st.to };
        if let End::Volume(i) = up {
            q_out_all[i] += q.abs();
        }
    }
    (0..nv)
        .map(|i| {
            (q_in[i] > 0.0 && q_out[i] > 0.0).then(|| NodeFlux {
                flux: qu_in[i],
                q_in: q_in[i],
                q_out: q_out_all[i],
            })
        })
        .collect()
}

/// The advection scheme of 2D faces (spec 4.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FaceAdvection {
    /// Momentum-conservative upwind flux difference on the discharge, with SWMM's partial
    /// damping between Froude 1/2 and 1 and no advection at or above 1, and no cross terms
    /// (Stage 2a; the default until the Stelling–Duinmeijer scheme replaced it).
    Damped,
    /// Stelling & Duinmeijer (2003), in full: the face velocity is the momentum unknown, the
    /// momentum flux is divided by the mean cross-section of the two cells, and advection is
    /// active at every Froude number on faces deeper than [`SD_FILM_DEPTH`], with the cross
    /// terms. The default (spec 4.3).
    #[default]
    StellingDuinmeijer,
}

/// Hydraulic depth (area over wet width) below which a face carries no advection under
/// [`FaceAdvection::StellingDuinmeijer`], m.
///
/// A fixed film depth is a grid-independent error at a moving shoreline: at 1e-3 m, Thacker's
/// bowl (0.1 m deep) converged at order 0.63; at 1e-6 m 0.84, at 1e-8 m 0.85, against 0.86 for
/// the damped scheme (`docs/results/stage2a-stelling-duinmeijer.md`). 1e-8 m is Zijlema's
/// (2019) threshold.
pub const SD_FILM_DEPTH: f64 = 1e-8;

/// A flow left on a drained conduit whose critical depth is below this (m) sets no reachable
/// Courant limit (spec 4.4): it is a trickle, not a flow that can empty its upstream junction
/// within a step. The same 1 mm as the pump and outlet dry-depth regularisations.
pub const REACHABLE_TRICKLE_DEPTH: f64 = 1e-3;

/// Most sweeps of the explicit-outflow limiter's inflow count in a step (spec 4.2).
const MAX_LIMITER_SWEEPS: usize = 64;

/// A 2D face's velocity at time `n` (spec 4.3): its discharge over the area of the step that
/// produced it, or over `area` (the current one) before the first step.
fn face_velocity(state: &State, nf0: usize, k: usize, area: f64) -> f64 {
    let a = state.face_area.get(k).copied().unwrap_or(area);
    if a > 0.0 { state.q[nf0 + k] / a } else { 0.0 }
}

/// Whether a wet face with this area, wet width and velocity carries advection.
fn face_advects(scheme: FaceAdvection, u: f64, area: f64, width: f64, g: f64) -> bool {
    area > 0.0
        && match scheme {
            FaceAdvection::Damped => inertial_damping(u, area, width, g) > 0.0,
            FaceAdvection::StellingDuinmeijer => area / width >= SD_FILM_DEPTH,
        }
}

impl Default for StepOptions {
    fn default() -> Self {
        Self {
            theta: 1.0,
            experimental_theta: false,
            momentum: Momentum::Full,
            conduit_damping: false,
            upwind_area: true,
            entrance_energy: false,
            conduit_advection: ConduitAdvection::Upwind,
            structure_theta: 0.5,
            g: STANDARD_GRAVITY,
            face_advection: FaceAdvection::StellingDuinmeijer,
            upwind_face_depth: true,
            reachable_courant: true,
            wave_courant: None,
            normal_flow_limit: None,
            swmm_momentum: false,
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
    /// The flow area each 2D face had in the step that produced `q` (zero for a face that was
    /// dry), so that a face's velocity is `q / face_area` (spec 4.3). Empty before the first
    /// step: the velocity is then taken at the current area.
    pub face_area: Vec<f64>,
    /// The mid-section flow area each conduit had in the step that produced `q`, under
    /// [`StepOptions::swmm_momentum`] only (EPA SWMM's `aOld`; spec 8). Empty otherwise, and
    /// before the first step.
    pub conduit_area: Vec<f64>,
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
    /// Largest advective Courant number at time `n`: `|u| Δt / L` per conduit, and for 2D
    /// faces the sum over each cell's outflowing faces (spec 4.4).
    pub max_courant: f64,
    /// Links whose explicit flux the outflow limiter scaled down this step.
    pub limited_links: usize,
    /// Volumes whose explicit outflow the limiter scaled down in the step's last solve, in
    /// increasing order. Such a volume holds what the step left it, an amount that scales with
    /// the step, so its level does not measure the step's error (spec 4.4).
    pub limited_volumes: Vec<usize>,
    /// Times the step was solved again because a one-way link reversed (spec 6.1).
    pub one_way_resolves: usize,
    /// Times the step was solved again to bring the conduits' pressure areas to the new
    /// levels (spec 4.2).
    pub pressure_resolves: usize,
    /// Solver work over every water-level solve of the step, re-solves included.
    pub work: SolverWork,
}

/// Solver work, summed over water-level solves: a deterministic measure of a step's cost,
/// free of the timing noise of a shared machine (`inundate bench`, `scripts/fastloop`).
///
/// Every solve after a step's first has one cause, counted below, so `solves` is the steps
/// plus the five `*_resolves` counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SolverWork {
    /// Water-level solves (nested Newton calls).
    pub solves: usize,
    /// Outer iterations.
    pub outer: usize,
    /// Linear solves (inner Newton steps).
    pub linear_solves: usize,
    /// Conjugate-gradient iterations.
    pub cg_iterations: usize,
    /// Of the linear solves, those of the plain-Newton phase (spec 5.2.1, step 2a).
    pub plain_linear_solves: usize,
    /// Of the conjugate-gradient iterations, those of the plain-Newton phase.
    pub plain_cg_iterations: usize,
    /// Of the plain-Newton linear solves, the local ones (spec 5.2.1, step 2a).
    pub local_linear_solves: usize,
    /// Linear solves whose conjugate gradient stopped short of its tolerance.
    pub unconverged_linear_solves: usize,
    /// Solves of a pressure pass after the first (spec 4.2), each the first of its pass.
    pub pressure_resolves: usize,
    /// Solves after one-way links reversed and were closed (spec 6.1).
    pub reversal_resolves: usize,
    /// Solves after outlets or exchanges changed regime (spec 6.1, 7).
    pub regime_resolves: usize,
    /// Pass-B solves of free structures (spec 6.1).
    pub pass_b_resolves: usize,
    /// Solves after culverts entered or left inlet control (spec 6.1).
    pub culvert_resolves: usize,
    /// Solves after a volume the explicit-outflow limiter had left alone emptied below its
    /// bed (spec 4.2).
    pub limiter_resolves: usize,
}

impl SolverWork {
    /// Adds one water-level solve's statistics.
    pub fn add(&mut self, s: &NewtonStats) {
        self.solves += 1;
        self.outer += s.outer;
        self.linear_solves += s.linear_solves;
        self.cg_iterations += s.cg_iterations;
        self.plain_linear_solves += s.plain_linear_solves;
        self.plain_cg_iterations += s.plain_cg_iterations;
        self.local_linear_solves += s.local_linear_solves;
        self.unconverged_linear_solves += s.unconverged_linear_solves;
    }

    /// Adds another total.
    pub fn add_work(&mut self, w: &SolverWork) {
        self.solves += w.solves;
        self.outer += w.outer;
        self.linear_solves += w.linear_solves;
        self.cg_iterations += w.cg_iterations;
        self.plain_linear_solves += w.plain_linear_solves;
        self.plain_cg_iterations += w.plain_cg_iterations;
        self.local_linear_solves += w.local_linear_solves;
        self.unconverged_linear_solves += w.unconverged_linear_solves;
        self.pressure_resolves += w.pressure_resolves;
        self.reversal_resolves += w.reversal_resolves;
        self.regime_resolves += w.regime_resolves;
        self.pass_b_resolves += w.pass_b_resolves;
        self.culvert_resolves += w.culvert_resolves;
        self.limiter_resolves += w.limiter_resolves;
    }

    /// Solves after a step's first, of all causes.
    #[must_use]
    pub fn resolves(&self) -> usize {
        self.pressure_resolves
            + self.reversal_resolves
            + self.regime_resolves
            + self.pass_b_resolves
            + self.culvert_resolves
            + self.limiter_resolves
    }

    /// The breakdown of the counts, as `inundate` prints it after its work line: the
    /// plain-Newton share, the linear solves that stopped short, and the re-solves by cause.
    #[must_use]
    pub fn breakdown(&self) -> String {
        format!(
            "plain Newton {} linear solves ({} local), {} cg iterations; {} unconverged linear solves; \
re-solves {} pressure, {} reversal, {} regime, {} pass B, {} culvert, {} limiter",
            self.plain_linear_solves,
            self.local_linear_solves,
            self.plain_cg_iterations,
            self.unconverged_linear_solves,
            self.pressure_resolves,
            self.reversal_resolves,
            self.regime_resolves,
            self.pass_b_resolves,
            self.culvert_resolves,
            self.limiter_resolves
        )
    }
}

/// Re-solves allowed per step when one-way links reverse or structures change regime
/// (spec 6.1, 7).
pub const MAX_ONE_WAY_RESOLVES: usize = 8;

/// A reversal of two levels smaller than this is not counted as water carried past its
/// source's level, m (spec 6.1).
const LEVEL_TOL: f64 = 1e-9;

/// Re-solves allowed per step to bring the conduits' pressure areas to the new levels (spec 4.2).
pub const MAX_PRESSURE_RESOLVES: usize = 8;

/// A conduit's pressure area is close enough to the new levels when updating it would change
/// it by at most this fraction of the section's full area (spec 4.2).
const PRESSURE_TOL: f64 = 1e-2;

/// Manning friction as a rate, `g n² |u| / R^{4/3}`, 1/s (spec 4.1). A film so thin that
/// `R^{4/3}` underflows to zero has infinite friction, which takes away its conductance and
/// flow, the limit as `R → 0`; without this, a still film gave `0 / 0`.
fn friction_rate(g: f64, n: f64, u: f64, r: f64) -> f64 {
    let r43 = r.powf(4.0 / 3.0);
    if n == 0.0 {
        0.0
    } else if r43 > 0.0 {
        g * n * n * u.abs() / r43
    } else {
        f64::INFINITY
    }
}

/// What a step's passes compute from the time-`n` state alone: each conduit's area at
/// critical depth for its time-`n` flow, and the node momentum fluxes (spec 4.3). Every pass
/// of a step starts from that state, so a pressure re-solve reuses the first pass's values.
#[derive(Debug, Default)]
struct TimeN {
    a_crit: Vec<Option<f64>>,
    node_flux: Option<Vec<Option<NodeFlux>>>,
    /// Each conduit's entrance at time n (spec 3.1, entrance energy); empty when off.
    entrances: Vec<Option<Entrance>>,
    /// Each volume's water at time n, `V_i(η_i^n)`: the limiter, the right-hand side, the
    /// mass account and the face cross-sections all read it, in every pass and re-solve.
    volume: Vec<f64>,
    /// Each volume's bed, `VolumeFn::bottom`: the solve leaves out the volumes that are dry,
    /// still and at or below it (spec 5.2.1, step 4) without reading their geometry.
    bed: Vec<f64>,
    /// Each volume's full plan area, `VolumeFn::full_area`, which scales its tolerance in every
    /// solve of the step (spec 5.2.1): found once, as a manhole's walks all its parts.
    full: Vec<f64>,
    /// Pressure areas a re-solve takes as they are, under-relaxed where the passes reversed a
    /// conduit's area (spec 4.2); `None`: the area at the pass's levels.
    area_override: Vec<Option<f64>>,
}

/// What a conduit's momentum takes from time `n` alone (spec 4.1, 4.3): everything but its
/// pressure area. Found in a step's first pass; its pressure re-solves reuse it (spec 4.2).
#[derive(Debug, Clone, Copy)]
struct ConduitPre {
    /// The weight of the upstream end's depth in the conduit's depth (spec 3.1).
    rho: f64,
    /// The conduit's entrance at time `n` (spec 3.1, entrance energy).
    entrance: Option<Entrance>,
    /// Its advective Courant number (spec 4.4); zero for a film.
    courant: f64,
    /// `1 + (1 + w) Δt γ`, friction's share of the denominator (spec 4.1).
    denom: f64,
    /// The flow carried from time `n`, with friction's `w` (spec 4.1).
    carried: f64,
    /// The advective term (spec 4.3).
    adv: f64,
}

/// What a step's pressure passes hand on to the next (spec 6.1): each culvert's regime at the
/// end of the pass, and whether it has left inlet control in the step. Empty before the first.
#[derive(Debug, Clone, Default)]
struct CulvertPasses {
    /// Under inlet control at the end of the last pass, per conduit.
    inlet_control: Vec<bool>,
    /// Left inlet control in an earlier pass of the step, per conduit.
    left: Vec<bool>,
    /// Per link, a culvert's or depth pump's outflow over the step as hinges in its inlet's
    /// level (`None` for other links): they depend only on the step, so each is built the
    /// first time a pass needs it (under inlet control, or a pump that runs) and reused by
    /// later passes.
    hinges: Option<Vec<std::cell::OnceCell<Option<VolumeFn>>>>,
}

/// A node's upwinded momentum flux `F = Σ Q_k |u_k|` over the conduits that feed it, and the
/// flow that leaves it through conduits and structures. Each draining conduit takes the share
/// of `F` that its flow is of that outflow; each feeder passes its own `Q u` (spec 4.3).
#[derive(Debug, Clone, Copy)]
struct NodeFlux {
    flux: f64,
    /// The flow the feeding conduits bring in.
    q_in: f64,
    q_out: f64,
}

impl NodeFlux {
    /// The momentum flux taken by a conduit draining the node at flow `q` and speed `u`: its
    /// share `|q| / Q_out` of the feeders' flux and of the water that leaves without having
    /// arrived through a conduit, `max(0, Q_out − Q_in)` (lateral inflow, exchange with the
    /// surface, a falling level). That water carries the draining conduit's own speed, as at a
    /// node no conduit feeds, so the share goes continuously to the conduit's own `Q u` as the
    /// feeders' flow goes to zero (spec 4.3).
    fn drained(&self, q: f64, u: f64) -> f64 {
        let share = (q.abs() / self.q_out).min(1.0);
        share * (self.flux + (self.q_out - self.q_in).max(0.0) * u)
    }
}

/// Advances `state` by `dt` seconds with point inflows `sources` (m³/s per volume).
///
/// A conduit's pressure term is `g Ā (η_to − η_from)`, with `Ā` the mean flow area over the
/// depths of its two ends at the `θ`-weighted levels of the step (spec 4.2), which are not
/// known until it is solved. The step is solved with `Ā` at the time-`n` levels, then again
/// with `Ā` at the levels found, until no conduit's `Ā` would change by more than
/// `PRESSURE_TOL` of its full area, at most [`MAX_PRESSURE_RESOLVES`] times.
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
    if opts.swmm_momentum || net.conduits.is_empty() {
        let mut time_n = TimeN::default();
        let eta_n = if opts.swmm_momentum {
            Vec::new()
        } else {
            state.eta.clone()
        };
        let rep = step_once(
            net,
            state,
            sources,
            dt,
            opts,
            None,
            None,
            None,
            &mut time_n,
            &mut Vec::new(),
            &mut CulvertPasses::default(),
        )
        .map(|(r, _)| r)?;
        if !opts.swmm_momentum {
            settle_empty(&mut state.eta, &eta_n, &time_n.bed);
        }
        return Ok(rep);
    }
    let start = state.clone();
    // What every pass computes from the time-n state alone, computed in the first.
    let mut time_n = TimeN::default();
    // Culvert regimes carry from pass to pass: a culvert leaves inlet control at most once in
    // a step, not once in each pass (spec 6.1).
    let mut culverts = CulvertPasses::default();
    // Each conduit's time-n part of its momentum, found in the first pass (spec 4.2).
    let mut conduit_pre = Vec::new();
    // In a network without 2D faces the first pass takes its pressure areas at predicted
    // levels rather than at time n (spec 4.2): the fixed point below then usually holds after
    // one solve. On the coupled Exton run the prediction cost more re-solves than it saved, so a
    // network with faces keeps the time-n levels.
    let predicted = net
        .faces
        .is_empty()
        .then(|| predicted_levels(net, &start, sources, dt, opts.theta));
    let (mut rep, mut used) = step_once(
        net,
        state,
        sources,
        dt,
        opts,
        predicted.as_deref(),
        None,
        None,
        &mut time_n,
        &mut conduit_pre,
        &mut culverts,
    )?;
    // Each conduit's last change of pressure area between passes.
    let mut last_move = vec![0.0_f64; net.conduits.len()];
    for _ in 0..MAX_PRESSURE_RESOLVES {
        let theta = opts.theta;
        let levels: Vec<f64> = state
            .eta
            .iter()
            .zip(&start.eta)
            .map(|(&new, &old)| theta * new + (1.0 - theta) * old)
            .collect();
        let (moved, mut areas) = pressure_areas_moved(net, &used, &levels);
        relax_reversed_areas(&used, &mut areas, &mut last_move, &mut time_n.area_override);
        if !moved {
            break;
        }
        let mut next = start.clone();
        // The previous pass's levels start the Newton iteration: a guess only, the system is
        // still built from time n (spec 4.2).
        let (r, a) = step_once(
            net,
            &mut next,
            sources,
            dt,
            opts,
            Some(&levels),
            Some(&areas),
            Some(&state.eta),
            &mut time_n,
            &mut conduit_pre,
            &mut culverts,
        )?;
        *state = next;
        let mut work = rep.work;
        work.add_work(&r.work);
        work.pressure_resolves += 1;
        rep = StepReport {
            work,
            pressure_resolves: rep.pressure_resolves + 1,
            one_way_resolves: rep.one_way_resolves + r.one_way_resolves,
            ..r
        };
        used = a;
    }
    settle_empty(&mut state.eta, &start.eta, &time_n.bed);
    Ok(rep)
}

/// Under-relaxes the pressure areas of conduits whose area the passes moved one way and then
/// back (spec 4.2): from then on in the step, a pass takes the mean of the area the last pass
/// was solved with and the area at that pass's levels. Taken as they were, such areas
/// alternated from pass to pass up to the re-solve cap: a conduit out of a node with little
/// storage drained it far below its bed with the area of a full pipe, then let it fill with no
/// area at all, and the step ended on whichever pass the cap fell. EPA SWMM 5 relaxes every
/// iteration by half (`dynwave.c`, `OMEGA`); here only the conduits that reversed are relaxed,
/// so a fixed point that the passes approach steadily is reached as before.
fn relax_reversed_areas(
    used: &[Option<(f64, AreaWeight)>],
    areas: &mut [Option<f64>],
    last_move: &mut [f64],
    area_override: &mut Vec<Option<f64>>,
) {
    if area_override.len() != areas.len() {
        *area_override = vec![None; areas.len()];
    }
    for (j, (u, a)) in used.iter().zip(areas.iter_mut()).enumerate() {
        let (Some((old, _)), Some(new)) = (u, a.as_mut()) else {
            area_override[j] = None;
            continue;
        };
        let d = *new - *old;
        if area_override[j].is_some() || d * last_move[j] < 0.0 {
            area_override[j] = Some(0.5 * (*old + *new));
        }
        last_move[j] = d;
    }
}

/// The levels at which a step's first pass takes its conduits' pressure areas (spec 4.2):
/// `θ η* + (1 − θ) η^n`, where `η*` is one explicit Euler step of each volume, its time-`n` net
/// inflow (its source and the time-`n` flows of its links) over its plan area at time `n`. A
/// volume with no plan area (dry) keeps its time-`n` level. Only a starting point for the
/// fixed point on the pressure areas: the step is still solved until the areas agree with the
/// levels found.
fn predicted_levels(
    net: &Network,
    state: &State,
    sources: &[f64],
    dt: f64,
    theta: f64,
) -> Vec<f64> {
    let nv = net.volumes.len();
    let mut net_in: Vec<f64> = (0..nv)
        .map(|i| sources.get(i).copied().unwrap_or(0.0))
        .collect();
    let ends = net
        .conduits
        .iter()
        .map(|k| (k.from, k.to))
        .chain(net.structures.iter().map(|s| (s.from, s.to)))
        .chain(net.faces.iter().map(|f| (f.from, f.to)));
    for ((from, to), &q) in ends.zip(&state.q) {
        if let End::Volume(i) = from {
            net_in[i] -= q;
        }
        if let End::Volume(i) = to {
            net_in[i] += q;
        }
    }
    net.volumes
        .iter()
        .zip(&state.eta)
        .zip(&net_in)
        .map(|((v, &e), &inflow)| {
            let area = v.slope(e);
            let next = if area > 0.0 {
                e + dt * inflow / area
            } else {
                e
            };
            theta * next + (1.0 - theta) * e
        })
        .collect()
}

/// Sets each volume that the step emptied, from a level at or above its bed to one below it, to
/// its bed (spec 5.2). A volume holds nothing at or below its bed, so its water and the mass
/// balance are unchanged. The solve's level below the bed only balances an outflow larger than
/// the water there; carried into the next step it stood for water far below a conduit's lip, and
/// the conduit draining the volume counted as dry (spec 3.1). A level already below the bed at
/// time n (a dry start) is left as it is.
fn settle_empty(eta: &mut [f64], eta_n: &[f64], bed: &[f64]) {
    for ((e, &n), &b) in eta.iter_mut().zip(eta_n).zip(bed) {
        if *e < b && n >= b {
            *e = b;
        }
    }
}

/// Each conduit's pressure area at `levels`, by the weight its step was solved with (`used`,
/// `None` for conduits without a pressure term), and whether any differs from the area it was
/// solved with by more than `PRESSURE_TOL` of its full area (spec 4.2). A re-solve takes its
/// pressure areas at these same levels, by the same weights, so it reuses them.
fn pressure_areas_moved(
    net: &Network,
    used: &[Option<(f64, AreaWeight)>],
    levels: &[f64],
) -> (bool, Vec<Option<f64>>) {
    let at = |e: End| match e {
        End::Volume(i) => levels[i],
        End::Head(h) => h,
    };
    let mut moved = false;
    let areas = net
        .conduits
        .iter()
        .zip(used)
        .map(|(k, &old)| {
            old.map(|(old, weight)| {
                let new = weight.pressure_area(k, at(k.from) - k.z_from, at(k.to) - k.z_to);
                moved |= (new - old).abs() > PRESSURE_TOL * k.section.area(k.section.depth());
                new
            })
        })
        .collect();
    (moved, areas)
}

/// One solve of the step, with the conduits' pressure areas at `pressure_levels` (the time-`n`
/// levels when `None`). Also returns each conduit's pressure area, `None` for a conduit without
/// a pressure term: dry at time `n`, or closed at the end of the step.
#[allow(clippy::too_many_arguments)]
fn step_once(
    net: &Network,
    state: &mut State,
    sources: &[f64],
    dt: f64,
    opts: &StepOptions,
    pressure_levels: Option<&[f64]>,
    known_areas: Option<&[Option<f64>]>,
    guess: Option<&[f64]>,
    time_n: &mut TimeN,
    conduit_pre: &mut Vec<Option<Option<ConduitPre>>>,
    culverts: &mut CulvertPasses,
) -> Result<(StepReport, PressureAreas), SolveError> {
    let nv = net.volumes.len();
    let nc = net.conduits.len();
    let nl = net.links();
    if state.eta.len() != nv
        || state.q.len() != nl
        || sources.len() != nv
        || !(state.face_area.is_empty() || state.face_area.len() == net.faces.len())
        || !(state.conduit_area.is_empty() || state.conduit_area.len() == nc)
    {
        return Err(SolveError::BadInput(
            "state, sources and network sizes disagree".into(),
        ));
    }
    if !(dt > 0.0 && dt.is_finite()) {
        return Err(SolveError::BadInput("need a positive, finite dt".into()));
    }
    let theta_ok = (0.7..=1.0).contains(&opts.theta)
        || (opts.experimental_theta && (0.5..1.0).contains(&opts.theta));
    if !theta_ok {
        return Err(SolveError::BadInput(
            "theta must be in [0.7, 1] (spec 4.1); [1/2, 0.7) only with experimental_theta".into(),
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
    if conduit_pre.len() != nc {
        *conduit_pre = vec![None; nc];
    }
    // Read only where a conduit's time-n part is not yet known: in a step's first pass.
    let approach =
        if opts.upwind_area && !opts.swmm_momentum && conduit_pre.iter().any(Option::is_none) {
            approach_speeds(net, state)
        } else {
            Vec::new()
        };

    // Momentum coefficients: Q^{n+1} = G − θ Δt c (η_to − η_from).
    // A link that is dry at time n carries no flow in this step, explicit part included:
    // its old flow is taken as zero (`q_old`). Both ends see the same flux, so mass is
    // conserved, and a volume isolated by dry links receives no explicit flux.
    let mut big_g = vec![0.0; nl];
    let mut c = vec![0.0; nl];
    let mut q_old: Vec<f64> = vec![0.0; nl];
    // Each conduit's pressure area; `None` when dry at time `n` (default momentum only).
    let mut pressure_area: PressureAreas = vec![None; nc];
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
    // Summed advective Courant number of each volume's outflowing faces (spec 4.4).
    let mut cell_courant = vec![0.0_f64; nv];
    let mut new_conduit_area = vec![0.0; if opts.swmm_momentum { nc } else { 0 }];
    // Area at critical depth per conduit for its time-n flow, filled on first use.
    // Both depend only on the time-n state, which every pass of a step starts from, so the
    // first pass computes them and a pressure re-solve reuses them (spec 4.2).
    if time_n.a_crit.len() != nc {
        time_n.a_crit = vec![None; nc];
    }
    if time_n.node_flux.is_none() {
        let (flux, entrances) =
            node_flux_and_entrances(net, state, sources, opts, &mut time_n.a_crit);
        time_n.node_flux = Some(flux);
        time_n.entrances = entrances;
    }
    if time_n.volume.len() != nv {
        time_n.volume = (0..nv)
            .map(|i| net.volumes[i].volume(state.eta[i]))
            .collect();
        time_n.bed = net.volumes.iter().map(VolumeFn::bottom).collect();
        time_n.full = net.volumes.iter().map(VolumeFn::full_area).collect();
    }
    let vol_n = &time_n.volume[..];
    let bed = &time_n.bed[..];
    let full = &time_n.full[..];
    let node_flux = time_n.node_flux.as_deref().unwrap_or_default();
    let a_crit_cache = &mut time_n.a_crit;
    for (j, k) in net.conduits.iter().enumerate() {
        let (eta_f, eta_t) = (level(k.from), level(k.to));
        let q = state.q[j];
        let from_upwind = q > 0.0 || (q == 0.0 && eta_f >= eta_t);
        let (h_from, h_to) = (eta_f - k.z_from, eta_t - k.z_to);
        let h_up = if from_upwind { h_from } else { h_to };
        // EPA SWMM 5 compatibility mode (spec 8): its own conduit update, in `swmm5`.
        let mut swmm_subcritical = true;
        if opts.swmm_momentum {
            match swmm5::conduit_update(
                net,
                k,
                q,
                (eta_f, eta_t),
                state.conduit_area.get(j).copied(),
                opts,
                dt,
            ) {
                swmm5::Update::Dry { area } => {
                    new_conduit_area[j] = area;
                    continue; // dry link: no flow, no conductance
                }
                swmm5::Update::Wet {
                    th: t,
                    big_g: gg,
                    c: cc,
                    area,
                    v,
                    subcritical,
                } => {
                    new_conduit_area[j] = area;
                    q_old[j] = q;
                    max_courant = max_courant.max(v.abs() * dt / k.length);
                    th[j] = t;
                    big_g[j] = gg;
                    c[j] = cc;
                    swmm_subcritical = subcritical;
                }
            }
        } else {
            // What the conduit's momentum takes from time n alone, found in the step's first
            // pass and reused by its pressure re-solves, which change only the pressure area
            // (spec 4.2). `None`: dry, no flow and no conductance in this step.
            let pre = match conduit_pre[j] {
                Some(pre) => pre,
                None => {
                    let pre = 'pre: {
                        // A conduit that carried flow at time n stays wet while the node it drains has just
                        // emptied (its level at its bed): dry, it carried nothing for a step, the node
                        // filled, and the next step drained it at twice the flow, without end (spec 4.1).
                        let carrying = q != 0.0;
                        if k.section.area(h_up) <= 0.0
                            && (!carrying
                                || k.section.area(0.5 * (h_from.max(0.0) + h_to.max(0.0))) <= 0.0)
                        {
                            break 'pre None; // dry link: no flow, no conductance
                        }
                        // Water crosses a conduit only over its higher end: while neither level reaches that
                        // end's invert, no water can leave by it, and the conduit carries no flow. Without
                        // this a rising pipe passed water out of its raised end to a lower node, driven by
                        // the level difference of its nodes (spec 4.1). A level at that invert is wet for a
                        // conduit carrying flow, as above.
                        let (top, lip) = (eta_f.max(eta_t), k.z_from.max(k.z_to));
                        if top < lip || (top == lip && !carrying) {
                            break 'pre None;
                        }
                        // Entrance energy (spec 3.1): the depth at the conduit's entrance, a velocity head
                        // below its node's level where the water accelerates into it.
                        let entrance = time_n.entrances.get(j).copied().flatten();
                        let (h_from, h_to) = match entrance {
                            Some(en) if q > 0.0 => (h_from - en.drop, h_to),
                            Some(en) => (h_from, h_to - en.drop),
                            None => (h_from, h_to),
                        };
                        // Past an entrance the water moves at the conduit's own speed there, `Q / A(y_e)`.
                        let u_in = arrival_speed(&approach, k, q)
                            .map(|u| if entrance.is_some() { f64::INFINITY } else { u });
                        let (h, rho) = conduit_depth(k, q, h_from, h_to, g, u_in);
                        let area = k.section.area(h);
                        let r = area / k.section.perimeter(h);
                        let u = q / area;
                        let mut courant = 0.0;
                        // A film under `SD_FILM_DEPTH` carries no advection, so it sets no Courant limit
                        // (spec 4.3, 4.4): there `q / A` is unbounded as the depth goes to zero.
                        if h >= SD_FILM_DEPTH {
                            // The speed the advection transports: the flow over the larger of its area and
                            // its area at critical depth, as in the node fluxes (spec 4.3, 4.4).
                            let speed = if q == 0.0 {
                                0.0
                            } else {
                                q.abs() / area.max(critical_area(a_crit_cache, j, &k.section, q, g))
                            };
                            courant = speed * dt / k.length;
                        }
                        // A full force main takes its own law (spec 3.3); otherwise Manning's.
                        let mut gamma = if h >= k.section.depth() {
                            k.friction.full_rate(g, u, r)
                        } else {
                            None
                        }
                        .unwrap_or_else(|| friction_rate(g, k.n, u, r));
                        // Local losses (spec 3.1) add to the friction rate, at the speeds at the ends
                        // and the mean depth. An end shallower than the flow's critical depth passes it
                        // at critical depth, so its speed is at most the critical speed, as in the
                        // advection's end areas below.
                        if !k.losses.is_none() && q != 0.0 {
                            let mut end_area = |h: f64| {
                                let a = k.section.area(h.max(0.0));
                                if q * q * k.section.top_width(h.max(0.0)) >= g * a * a * a {
                                    critical_area(a_crit_cache, j, &k.section, q, g)
                                } else {
                                    a
                                }
                            };
                            let (af, at) = (end_area(h_from), end_area(h_to));
                            gamma += k.losses.rate(q, af, at, area, k.length, 0.0);
                        }
                        // Friction `γ Q`, with `γ ∝ |Q|`, as `γ^n ((1 + w) Q^{n+1} − w Q^n)` (spec 4.1). With
                        // `w = 0` (`γ^n Q^{n+1}`) a friction balance is approached with the factor
                        // `(1 − Δt γ) / (1 + Δt γ)` a step, which alternates once `Δt γ > 1`; `w = 1 − 1 / (Δt γ)`
                        // there makes the factor zero. An infinite rate (a vanishing film) still stops the flow.
                        let x = dt * gamma;
                        let w = if x > 1.0 && x.is_finite() {
                            1.0 - 1.0 / x
                        } else {
                            0.0
                        };
                        let denom = 1.0 + (1.0 + w) * x;
                        let carried = if w > 0.0 { q * (1.0 + w * x) } else { q };
                        let mut adv = 0.0;
                        if opts.momentum == Momentum::Full {
                            let sigma = if opts.conduit_damping {
                                inertial_damping(u, area, k.section.top_width(h), g)
                            } else {
                                1.0
                            };
                            if sigma > 0.0 && q != 0.0 && h >= SD_FILM_DEPTH {
                                // An end shallower than the flow's critical depth passes it at critical depth
                                // (a free overfall or inlet control): the momentum flux there is at most
                                // Q²/A_c. Without this floor, Q²/A grows without bound as an end's depth goes
                                // to zero, and can hold a conduit's flow out of a nearly dry node (spec 4.3).
                                // As in EPA SWMM 5's UP_CRITICAL and DN_CRITICAL ends (dwflow.c, public
                                // domain), which it applies only where the conduit is offset.
                                let mut end_area = |h: f64| {
                                    let a = k.section.area(h.max(0.0));
                                    if q * q * k.section.top_width(h.max(0.0)) >= g * a * a * a {
                                        critical_area(a_crit_cache, j, &k.section, q, g)
                                    } else {
                                        a
                                    }
                                };
                                let (af, at) = (end_area(h_from), end_area(h_to));
                                if af > 0.0 && at > 0.0 {
                                    adv = if node_flux.is_empty() {
                                        sigma * dt * q * q * (1.0 / at - 1.0 / af) / k.length
                                    } else {
                                        // The momentum flux at each end is upwinded. Where this conduit
                                        // feeds its node, it is its own `Q u`. Where it drains a node that
                                        // conduits feed, it is its share (its flow over the flow leaving the
                                        // node through conduits and structures) of the feeders' flux and of
                                        // the other inflow at its own speed. A node fed by no conduit, or a
                                        // head boundary, passes this conduit's own `Q u` (spec 4.3).
                                        let u_own = q.abs()
                                            / area.max(critical_area(
                                                a_crit_cache,
                                                j,
                                                &k.section,
                                                q,
                                                g,
                                            ));
                                        let own = q.abs() * u_own;
                                        let flux = |e: End, feeds: bool| match (e, feeds) {
                                            // Water accelerated at the entrance (`entrance`) carries
                                            // the conduit's own flux in.
                                            (End::Volume(_), false) if entrance.is_some() => own,
                                            (End::Volume(i), false) => {
                                                node_flux[i].map_or(own, |n| n.drained(q, u_own))
                                            }
                                            _ => own,
                                        };
                                        // A positive flow feeds its `to` node and drains its `from` node.
                                        let fwd = q > 0.0;
                                        sigma * dt * (flux(k.to, fwd) - flux(k.from, !fwd))
                                            / k.length
                                    };
                                }
                            }
                        }
                        Some(ConduitPre {
                            rho,
                            entrance,
                            courant,
                            denom,
                            carried,
                            adv,
                        })
                    };
                    conduit_pre[j] = Some(pre);
                    pre
                }
            };
            let Some(ConduitPre {
                rho,
                entrance,
                courant,
                denom,
                carried,
                adv,
            }) = pre
            else {
                continue; // dry link: no flow, no conductance
            };
            q_old[j] = q;
            max_courant = max_courant.max(courant);
            // The pressure area: the mean flow area over the two ends' depths (spec 4.2).
            let (p_from, p_to) = match pressure_levels {
                Some(l) => {
                    let at = |e: End| match e {
                        End::Volume(i) => l[i],
                        End::Head(hh) => hh,
                    };
                    (at(k.from) - k.z_from, at(k.to) - k.z_to)
                }
                None => (eta_f - k.z_from, eta_t - k.z_to),
            };
            // The node depths, with the entrance's drop in the weight, so that the pass test
            // (`pressure_areas_moved`) takes the drop the same way.
            let weight = AreaWeight {
                rho,
                forward: q >= 0.0,
                drop: entrance.map_or(0.0, |en| en.drop),
            };
            // Found already by the pass test, at these levels and by this weight, for a
            // conduit that had a pressure term in the last pass.
            // An area the passes reversed is taken under-relaxed, as the pass test set it.
            let relaxed = time_n.area_override.get(j).copied().flatten();
            let area_p = relaxed.unwrap_or_else(|| {
                known_areas
                    .and_then(|a| a[j])
                    .unwrap_or_else(|| weight.pressure_area(k, p_from, p_to))
            });
            debug_assert!(
                relaxed.is_some()
                    || area_p.to_bits() == weight.pressure_area(k, p_from, p_to).to_bits(),
                "a pass test's pressure area must be the re-solve's"
            );
            pressure_area[j] = Some((area_p, weight));
            c[j] = g * area_p / (k.length * denom);
            // The entrance's velocity head, as a lower level at the upstream end.
            let drop_term = entrance.map_or(0.0, |en| {
                let sign = if q > 0.0 { 1.0 } else { -1.0 };
                sign * g * dt * area_p / k.length * en.drop
            });
            big_g[j] = (carried
                - adv
                - drop_term
                - g * dt * (1.0 - theta) * area_p / k.length * (eta_t - eta_f))
                / denom;
            // An entrance passes no more than critical flow for its node's energy: where the
            // flow at time-n levels would exceed it, the tangent of `Q_c` at the upstream level.
            if let Some(en) = entrance {
                let q_dyn = big_g[j] - theta * dt * c[j] * (eta_t - eta_f);
                if q_dyn * q > 0.0 && q_dyn.abs() > en.q_cap {
                    let sign = q_dyn.signum();
                    th[j] = 1.0;
                    // Q = ±Q_c(E) + dQ_c/dE (η_up^{n+1} − η_up^n), in the symmetric form.
                    big_g[j] = sign * en.q_cap - en.dq_cap * (eta_f - eta_t);
                    c[j] = en.dq_cap / dt;
                    // No pressure term: the pass test has no area to refresh.
                    pressure_area[j] = None;
                }
            }
        }
        if let (Some(rule), true, None) =
            (opts.normal_flow_limit, swmm_subcritical, &k.inlet_control)
        {
            // EPA SWMM 5's normal flow limit (spec 8), decided at time n against the dynamic
            // flow at time-n levels; never at a critical end, and never on a culvert, whose
            // inlet control takes its place, as in EPA SWMM (`dwflow.c`).
            let q_dyn = big_g[j] - theta * dt * c[j] * (eta_t - eta_f);
            if let Some((q_n, dq_n)) = swmm5::normal_flow_limit(k, rule, q_dyn, h_from, h_to, g) {
                th[j] = 1.0;
                big_g[j] = q_n - dq_n * (eta_f - eta_t);
                c[j] = dq_n / dt;
            }
        }
    }
    for st in &net.structures {
        st.validate().map_err(SolveError::BadInput)?;
    }
    // 2D faces: the flow area is taken at the higher of the two levels (Bates et al.), or at
    // the upwind cell's level (`upwind_face_depth`); a face is dry when its upwind cell's level
    // does not reach it.
    let nf0 = nc + net.structures.len();
    let face_level_k =
        |k: usize, f: &Face| face_flow_level(level(f.from), level(f.to), state.q[nf0 + k], opts);
    let face_area: Vec<f64> = net
        .faces
        .iter()
        .enumerate()
        .map(|(k, f)| f.section.volume(face_level_k(k, f)))
        .collect();
    let sd = opts.face_advection == FaceAdvection::StellingDuinmeijer;
    // A face's velocity at time n (spec 4.3). Under the damped scheme it is the discharge over
    // the current area, as in Stage 2a; under Stelling-Duinmeijer the velocity is the state.
    let velocity = |k: usize| {
        if sd {
            face_velocity(state, nf0, k, face_area[k])
        } else if face_area[k] > 0.0 {
            state.q[nf0 + k] / face_area[k]
        } else {
            0.0
        }
    };
    // A face's velocity for advection: zero where advection is switched off (dry; under the
    // damped scheme also Fr ≥ 1, which includes the thin films at a moving shoreline).
    let face_u = |k: usize| {
        let f = &net.faces[k];
        let (a, w) = (face_area[k], f.section.slope(face_level_k(k, f)));
        let u = velocity(k);
        if face_advects(opts.face_advection, u, a, w, g) {
            u
        } else {
            0.0
        }
    };
    // The cross-section of the cell at a face's end, along the face's axis: its volume over
    // the face's length (the distance between cell centres). A fixed head has none of its
    // own; the face's area stands in.
    let cross_section = |e: End, length: f64, area: f64| match e {
        End::Volume(i) => vol_n[i] / length,
        End::Head(_) => area,
    };
    let mut new_face_area = vec![0.0; net.faces.len()];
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
        new_face_area[f_idx] = area;
        let width = f.section.slope(face_level_k(f_idx, f));
        q_old[j] = q;
        let r = area / width;
        let u = velocity(f_idx);
        let gamma = friction_rate(g, f.n, u, r);
        let denom = 1.0 + dt * gamma;
        c[j] = g * area / (f.length * denom);
        // The explicit discharge before advection: Q^n, or A^n u^n with the velocity as state.
        let mut explicit = if sd { area * u } else { q };
        let sigma = if sd {
            if face_advects(opts.face_advection, u, area, width, g) {
                1.0
            } else {
                0.0
            }
        } else {
            inertial_damping(u, area, width, g)
        };
        if opts.momentum == Momentum::Full && sigma > 0.0 {
            max_courant = max_courant.max(u.abs() * dt / f.length);
            if let End::Volume(i) = if q > 0.0 { f.from } else { f.to } {
                cell_courant[i] += u.abs() * dt / f.length;
            }
            // Momentum-conservative upwind advection along the face normal (spec 4.3): the
            // difference of cell-centre fluxes Q̄ u, with Q̄ the mean of a cell's two faces on
            // this axis and u from the upwind one. For steady flow (equal discharges) this is
            // the conduit form Q² (1/A_to − 1/A_from) / L.
            // Beyond the last face: a fixed head continues this face's flow (zero gradient);
            // a known edge inflow enters at this face's area; a wall carries nothing.
            let beyond = |side: usize, end: End| match (end, f.beyond[side]) {
                (End::Head(_), _) => (q, u),
                (End::Volume(_), Some(b)) => (b, f.beyond_speed[side].unwrap_or(b / area)),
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
                // Stelling & Duinmeijer (2003) for the face velocity. Where the speed rises
                // towards this face from upstream (a contraction), the energy-head form
                // u Δu / L; elsewhere the momentum-conservative form, whose flux difference
                // is divided by h̄, the mean cross-section of the two cells: the mass of the
                // momentum control volume (Zijlema 2019, eqs. 23-25).
                let (u_up, accelerating) = if q >= 0.0 {
                    (u_prev, u > u_prev)
                } else {
                    (u_next, u < u_next)
                };
                let adv_u = if accelerating {
                    // u ∂u/∂x, upwind: ∂u/∂x from the upstream face to this one.
                    if q >= 0.0 {
                        u * (u - u_up) / f.length
                    } else {
                        u * (u_up - u) / f.length
                    }
                } else {
                    let hbar = 0.5
                        * (cross_section(f.from, f.length, area)
                            + cross_section(f.to, f.length, area));
                    if hbar > 0.0 {
                        ((flux_to - flux_from) - u * (qbar_to - qbar_from)) / (f.length * hbar)
                    } else {
                        0.0
                    }
                };
                // The cross terms: transverse advection of u through the two sides of the
                // momentum control volume, in the same conservative upwind form (spec 4.3).
                let corner_q = |s: usize| {
                    f.corner[s]
                        .iter()
                        .flatten()
                        .map(|&c| 0.5 * state.q[nf0 + c])
                        .sum::<f64>()
                };
                let side_u = |s: usize| f.side[s].map_or(0.0, face_u);
                let (q_lo, q_hi) = (corner_q(0), corner_q(1));
                let cross = if q_lo == 0.0 && q_hi == 0.0 {
                    0.0
                } else {
                    let u_lo = if q_lo > 0.0 { side_u(0) } else { u };
                    let u_hi = if q_hi >= 0.0 { u } else { side_u(1) };
                    let hbar = 0.5
                        * (cross_section(f.from, f.length, area)
                            + cross_section(f.to, f.length, area));
                    if hbar > 0.0 {
                        ((q_hi * u_hi - q_lo * u_lo) - u * (q_hi - q_lo)) / (f.length * hbar)
                    } else {
                        0.0
                    }
                };
                explicit -= dt * area * (adv_u + cross);
            } else {
                explicit -= sigma * dt * (flux_to - flux_from) / f.length;
            }
        }
        big_g[j] = (explicit - g * dt * (1.0 - theta) * area / f.length * (eta_t - eta_f)) / denom;
    }

    // Explicit advection is stable only for |u| Δt / L ≤ 1 (spec 4.3, option 1).
    // In 2D the bound is on the sum over a cell's outflowing faces (spec 4.4).
    max_courant = cell_courant.iter().fold(max_courant, |m, &c| m.max(c));
    if opts.momentum == Momentum::Full && max_courant > 1.0 {
        return Err(SolveError::BadInput(format!(
            "advective Courant number {max_courant:.3} exceeds 1: reduce dt (spec 4.4)"
        )));
    }

    // Structures: tangent linearization at time n with the non-oscillatory weight (spec 6.1),
    // a linearly implicit trapezoidal scheme. One pass: there is no structure iteration.
    let v_old: f64 = vol_n.iter().sum();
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
        let theta_j = stiff_weight(k, dt, inv_area(st.from) + inv_area(st.to), ts);
        // Linearly implicit: Q^{n+1} = Q^n + k Δ(η_from − η_to), i.e. G = Q^n − k (η_f^n − η_t^n).
        th[j] = theta_j;
        big_g[j] = q_now - k * (lev(st.from) - lev(st.to));
        c[j] = k / (theta_j * dt);
        q_old[j] = q_now;
    }
    let solve = |lazy: bool, culverts: &mut CulvertPasses| {
        solve_links(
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
            guess,
            culverts,
            vol_n,
            bed,
            full,
            lazy,
        )
    };
    // Surface cells are limited only where the solve needs it (spec 4.2). If that solve
    // fails, the step is solved again with every volume limited as before.
    let sol = {
        let mut tried = culverts.clone();
        match solve(true, &mut tried) {
            Ok(s) => {
                *culverts = tried;
                s
            }
            Err(_) => solve(false, culverts)?,
        }
    };
    let v_new: f64 = (0..nv).map(|i| net.volumes[i].volume(sol.eta[i])).sum();
    let mass_error = v_new - v_old - dt * sources.iter().sum::<f64>() - sol.boundary_inflow;
    state.eta = sol.eta;
    state.q = sol.q;
    state.face_area = new_face_area;
    state.conduit_area = new_conduit_area;
    let used = (0..nc)
        .map(|j| pressure_area[j].filter(|_| !sol.closed[j]))
        .collect();
    Ok((
        StepReport {
            newton: sol.newton,
            boundary_inflow: sol.boundary_inflow,
            boundary_outflow: sol.boundary_outflow,
            mass_error,
            max_courant,
            limited_links: sol.limited,
            limited_volumes: sol.limited_volumes,
            one_way_resolves: sol.resolves,
            pressure_resolves: 0,
            work: sol.work,
        },
        used,
    ))
}

/// The outcome of one solve of the step's water-level system.
struct Solved {
    eta: Vec<f64>,
    q: Vec<f64>,
    boundary_inflow: f64,
    boundary_outflow: f64,
    newton: NewtonStats,
    work: SolverWork,
    limited: usize,
    limited_volumes: Vec<usize>,
    resolves: usize,
    /// Links closed in the final solve: by the user, or one-way links that reversed.
    closed: Vec<bool>,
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
    guess: Option<&[f64]>,
    culverts: &mut CulvertPasses,
    vol_n: &[f64],
    bed: &[f64],
    full: &[f64],
    lazy: bool,
) -> Result<Solved, SolveError> {
    // One-way links (outlets and pumps, spec 6.1) whose new flow comes out negative are closed
    // and the step is solved again. Structures between two volumes whose regime changes within
    // the step are solved again too. All re-solves share the budget MAX_ONE_WAY_RESOLVES.
    let (nv, nl) = (net.volumes.len(), ends.len());
    // Conduits closed by a control rule (spec 6.2) carry no flow.
    let mut closed: Vec<bool> = (0..nl).map(|j| j < nc && net.conduits[j].closed).collect();
    // All re-solves, and those that closed one-way links (bounded by MAX_ONE_WAY_RESOLVES).
    // Regime changes need no budget: each link only moves forward through Tangent → Free →
    // Free on the chord → Secant, so they end after at most three per link.
    let mut resolves = 0;
    let mut work = SolverWork::default();
    let mut closings = 0;
    let vol_ends = |j: usize| match ends[j] {
        (End::Volume(f), End::Volume(t)) => Some((f, t)),
        _ => None,
    };
    // Outlets and exchanges, the links whose regime is chosen here.
    let law = |j: usize| {
        let st = (nc..nc + ns)
            .contains(&j)
            .then(|| &net.structures[j - nc])?;
        st.control_level().is_some().then_some(st)
    };
    // Structures in their free regime (spec 6.1, 7): the flow depends on the upstream level
    // only. Pass A solves each as a clipped outflow of its upstream volume, exact inside the
    // Newton solve; pass B moves the volumes pass A found, as fixed transfers, so the water
    // arrives downstream and the step conserves mass exactly.
    // A depth pump's outflow from a volume is solved exactly (`Regime::Exact`): pass A adds
    // `Δt R(η − inlet)` to its inlet's volume function, and a pump between two volumes moves
    // what pass A found as a transfer in pass B, as a free structure does.
    let depth_pump = |j: usize| match (nc..nc + ns).contains(&j).then(|| &net.structures[j - nc]) {
        Some(Structure {
            from: End::Volume(u),
            kind:
                StructureKind::DepthPump {
                    inlet,
                    curve,
                    setting,
                },
            ..
        }) => Some((*u, *inlet, curve.as_slice(), *setting)),
        _ => None,
    };
    // A culvert conduit from a volume, with its inlet invert and inlet-control rating
    // (spec 6.1). Under inlet control it is solved as a depth pump is.
    let culvert = |j: usize| {
        let k = net.conduits.get(j)?;
        match (k.from, k.inlet_control.as_ref()) {
            (End::Volume(u), Some(ic)) if !k.closed => Some((u, k.z_from, ic)),
            _ => None,
        }
    };
    let hinge_cells = culverts
        .hinges
        .get_or_insert_with(|| (0..nl).map(|_| std::cell::OnceCell::new()).collect());
    let hinge = |j: usize| -> Option<&VolumeFn> {
        hinge_cells[j]
            .get_or_init(|| {
                if let Some((_, inlet, ic)) = culvert(j) {
                    return Some(VolumeFn::Hinges(ic.hinges(inlet, dt)));
                }
                let (_, inlet, curve, setting) = depth_pump(j)?;
                (setting > 0.0)
                    .then(|| VolumeFn::Hinges(depth_pump_hinges(curve, inlet, dt * setting)))
            })
            .as_ref()
    };
    // Whether a culvert stands full at both ends at these levels: EPA SWMM then applies no
    // inlet control (`dwflow.c`, `isFull`).
    let full_both = |j: usize, eta: &[f64]| {
        let k = &net.conduits[j];
        let lev = |e: End| match e {
            End::Volume(i) => eta[i],
            End::Head(h) => h,
        };
        let d = k.section.depth();
        lev(k.from) - k.z_from >= d && lev(k.to) - k.z_to >= d
    };
    // Culverts that left inlet control in this step, in this pass or an earlier one: each may
    // leave it once (spec 6.1).
    let mut culvert_left = if culverts.left.len() == nc {
        culverts.left.clone()
    } else {
        vec![false; nc]
    };
    // The momentum coefficients as the step built them, for the culverts' regime test.
    let (g_mom, c_mom, th_mom) = (big_g, c, th);
    // Whether link j moves water between two volumes as a transfer in pass B, and from which
    // end: free structures and depth pumps between volumes.
    let transfer_from_up = |r: Regime, j: usize| match r {
        Regime::Free { from_up, .. } => Some(from_up),
        Regime::Exact => vol_ends(j).map(|_| true),
        _ => None,
    };
    let mut regime: Vec<Regime> = (0..nl)
        .map(|j| {
            if depth_pump(j).is_some() {
                return Regime::Exact;
            }
            // A culvert starts the step under inlet control if it ended the last step there:
            // its flow is then its inlet's rating at the time-n level.
            if let Some((u, inlet, ic)) = culvert(j) {
                // A later pass of the step starts it where the last pass ended it.
                if let Some(&inlet_control) = culverts.inlet_control.get(j) {
                    return if inlet_control && c[j] > 0.0 {
                        Regime::Exact
                    } else {
                        Regime::Tangent
                    };
                }
                let q = state.q[j];
                let on_rating = q > 0.0 && q >= (1.0 - 1e-9) * ic.rate(state.eta[u] - inlet).0;
                return if on_rating && c[j] > 0.0 && !full_both(j, &state.eta) {
                    Regime::Exact
                } else {
                    Regime::Tangent
                };
            }
            law(j)
                .and_then(|st| {
                    let (f, t) = vol_ends(j)?;
                    free_regime(st, state.eta[f], state.eta[t])
                })
                .map_or(Regime::Tangent, |(from_up, q, k)| Regime::Free {
                    from_up,
                    q0: q,
                    g: q,
                    k,
                    w: th[j],
                    chord: false,
                })
        })
        .collect();
    // The chord through zero for link j (spec 6.1): k_s = |Q^n| / h^n, h^n the time-n head
    // above the control level. Below its time-n head the law (concave in the head) lies above
    // this chord, so the chord never carries water past the level of its source.
    let inv_area = |i: usize| {
        let area = net.volumes[i].slope(state.eta[i]);
        if area > 0.0 {
            1.0 / area
        } else {
            f64::INFINITY
        }
    };
    // The chord of a clipped outflow from volume u, discharging above `control` (spec 6.1):
    // Q^{n+1} = k_s max(0, η_u − control), with k_s = Q^n / (η_u^n − control). The law
    // (concave in the head) lies above it, so it never drains the source below the control
    // level. As a clipped term about the level `H`, G = k_s (H − control).
    let chord = |q0: f64, u: usize, control: f64, h_ref: f64| {
        let head = state.eta[u] - control;
        let ks = if head > 0.0 { q0.abs() / head } else { 0.0 };
        let w = stiff_weight(ks, dt, inv_area(u), opts.structure_theta);
        (ks * (h_ref - control), ks, w)
    };
    let secant = |j: usize| {
        let st = law(j).expect("outlet or exchange");
        let (f, t) = vol_ends(j).expect("between volumes");
        let (lf, lt) = (state.eta[f], state.eta[t]);
        let (up, down) = (lf.max(lt), lf.min(lt));
        let head = up - down.max(st.control_level().expect("has a control level"));
        let ks = if head > 0.0 {
            q_old[j].abs() / head
        } else {
            0.0
        };
        let w = stiff_weight(ks, dt, inv_area(f) + inv_area(t), opts.structure_theta);
        Regime::Secant(ks, w)
    };
    // Each structure's law at time n, before the limiter scales the explicit parts.
    let q_law = q_old;
    // The links that can carry or hold water in this call: every conduit and structure, and
    // each face with a time-n flow, an explicit term or a conductance. A face with none of
    // these (+0.0 each, by bit pattern) and a tangent regime, which every face has, adds
    // exact zeros to the limiter, the right-hand side and the flows, and a dead edge, which
    // the solve ignores; so the loops below pass it by. On Exton_2D about one face in twenty
    // is live (`docs/results/still-volumes.md`).
    let mut live: Vec<usize> = Vec::with_capacity(nl);
    live.extend((0..nl).filter(|&j| {
        j < nc + ns || big_g[j].to_bits() != 0 || c[j].to_bits() != 0 || q_old[j].to_bits() != 0
    }));
    let mut transfers: Option<Vec<(usize, f64, f64)>> = None;
    // Levels of the last solve in this step: pass A, or a solve before a one-way re-solve.
    let mut last: Option<Vec<f64>> = None;
    // Only surface cells (pixel volumes) wait for the solve: their faces' explicit parts
    // leave out gravity, which the solve adds (spec 4.2).
    let mut limit_on: Vec<bool> = net
        .volumes
        .iter()
        .map(|v| !(lazy && matches!(v, VolumeFn::Pixels(_))))
        .collect();
    let mut cand: Vec<f64> = Vec::new();
    loop {
        let mut big_g = big_g.to_vec();
        let mut c = c.to_vec();
        let mut q_old = q_old.to_vec();
        let mut th = th.to_vec();
        let mut ends_eff = ends.to_vec();
        for j in 0..nc + ns {
            match regime[j] {
                Regime::Tangent => {}
                Regime::Exact => {
                    // Fully implicit, and nothing explicit: the hinges carry the flow.
                    th[j] = 1.0;
                    big_g[j] = 0.0;
                    c[j] = 0.0;
                    q_old[j] = 0.0;
                }
                Regime::Secant(ks, w) => {
                    // Q^{n+1} = k_s (η_from − η_to); Q^n stays the law at time n.
                    th[j] = w;
                    big_g[j] = 0.0;
                    c[j] = ks / (w * dt);
                }
                Regime::Free {
                    from_up,
                    q0,
                    g,
                    k,
                    w,
                    ..
                } => {
                    let (f, t) = vol_ends(j).expect("between volumes");
                    if transfers.is_some() {
                        big_g[j] = 0.0;
                        c[j] = 0.0;
                        q_old[j] = 0.0;
                    } else {
                        let u = if from_up { f } else { t };
                        ends_eff[j] = (End::Volume(u), End::Head(state.eta[u]));
                        th[j] = w;
                        big_g[j] = g;
                        c[j] = k / (w * dt);
                        q_old[j] = q0;
                    }
                }
                Regime::HeadChord(g, k, w) => {
                    th[j] = w;
                    big_g[j] = g;
                    c[j] = k / (w * dt);
                }
            }
        }
        for j in (0..nc + ns).filter(|&j| closed[j]) {
            big_g[j] = 0.0;
            c[j] = 0.0;
            q_old[j] = 0.0;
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
                    && (one_way(j) || matches!(regime[j], Regime::Free { .. }))
                    && c[j] > 0.0
                    && matches!(ends[j], (End::Volume(_), End::Head(_)))
            })
            .collect();
        let explicit_of = |j: usize, g: &[f64], q: &[f64]| {
            let implicit_part = if clipped[j] { 0.0 } else { th[j] * dt * g[j] };
            implicit_part + (1.0 - th[j]) * dt * q[j]
        };
        // A structure in its tangent regime is G + k (η_from − η_to) with
        // G = Q^n − k (η_from^n − η_to^n): G alone may be far larger than the flow and of the
        // other sign (a law convex in its head). Its explicit outflow is Q^n, which the limiter
        // scales, keeping the restoring part k Δ(η_from − η_to) (spec 6.1).
        let tangent_structure = |j: usize| {
            (nc..nc + ns).contains(&j) && matches!(regime[j], Regime::Tangent) && !clipped[j]
        };
        let outflow_of = |j: usize, g: &[f64], q: &[f64]| {
            if tangent_structure(j) {
                dt * q[j]
            } else {
                explicit_of(j, g, q)
            }
        };
        let mut out = vec![0.0; nv];
        for (j, &(from, to)) in live.iter().map(|&j| (j, &ends[j])) {
            let e = outflow_of(j, &big_g, &q_old);
            match (from, to) {
                (End::Volume(a), _) if e > 0.0 => out[a] += e,
                (_, End::Volume(bb)) if e < 0.0 => out[bb] -= e,
                _ => {}
            }
        }
        let mut factor: Vec<f64> = (0..nv)
            .map(|i| {
                let avail = (vol_n[i] + dt * sources[i]).max(0.0);
                if out[i] > avail { avail / out[i] } else { 1.0 }
            })
            .collect();
        // Water arriving through links in the step counts as available too (spec 4.2), each
        // inflow scaled by the factor of the volume it leaves: the largest factors that satisfy
        // every volume at once, by Jacobi iteration down from the factors above, which they can
        // only raise. Without it a manhole fed only by a pipe and drained each step could pass
        // none of its outflow's carried momentum, and stayed empty for hours on Drexel. If the
        // iteration does not settle exactly, the factors above stand.
        if factor.iter().any(|&f| f < 1.0) {
            let mut f = vec![1.0; nv];
            let mut inflow = vec![0.0; nv];
            for _ in 0..MAX_LIMITER_SWEEPS {
                inflow.fill(0.0);
                for (j, &(from, to)) in live.iter().map(|&j| (j, &ends[j])) {
                    let e = outflow_of(j, &big_g, &q_old);
                    match (from, to) {
                        (End::Volume(a), End::Volume(bb)) if e > 0.0 => inflow[bb] += f[a] * e,
                        (End::Volume(a), End::Volume(bb)) if e < 0.0 => inflow[a] -= f[bb] * e,
                        (End::Head(_), End::Volume(bb)) if e > 0.0 => inflow[bb] += e,
                        (End::Volume(a), End::Head(_)) if e < 0.0 => inflow[a] -= e,
                        _ => {}
                    }
                }
                let mut settled = true;
                for i in 0..nv {
                    let avail = (vol_n[i] + dt * sources[i]).max(0.0) + inflow[i];
                    let next = if out[i] > avail { avail / out[i] } else { 1.0 };
                    if next != f[i] {
                        settled = false;
                        f[i] = next;
                    }
                }
                if settled {
                    factor = f;
                    break;
                }
            }
        }
        if lazy {
            cand.clone_from(&factor);
            for i in 0..nv {
                if !limit_on[i] {
                    factor[i] = 1.0;
                }
            }
        }
        let limited_volumes: Vec<usize> = (0..nv).filter(|&i| factor[i] < 1.0).collect();
        let mut limited = 0;
        for (j, &(from, to)) in live.iter().map(|&j| (j, &ends[j])) {
            let e = outflow_of(j, &big_g, &q_old);
            let f = match (from, to) {
                (End::Volume(a), _) if e > 0.0 => factor[a],
                (_, End::Volume(bb)) if e < 0.0 => factor[bb],
                _ => 1.0,
            };
            if f < 1.0 {
                if tangent_structure(j) {
                    big_g[j] -= (1.0 - f) * q_old[j];
                } else if !clipped[j] {
                    big_g[j] *= f;
                }
                q_old[j] *= f;
                limited += 1;
            }
        }

        // The water-level system V(η) + T η = b.
        let mut b: Vec<f64> = (0..nv).map(|i| vol_n[i] + dt * sources[i]).collect();
        for &(j, moved, _) in transfers.iter().flatten() {
            let (f, t) = vol_ends(j).expect("free");
            let from_up = transfer_from_up(regime[j], j).expect("transfers are free links");
            let (u, d) = if from_up { (f, t) } else { (t, f) };
            b[u] -= moved;
            b[d] += moved;
        }
        let mut anchors = Vec::with_capacity(live.len());
        let mut edges = Vec::with_capacity(live.len());
        let mut extra: Vec<Vec<VolumeFn>> = vec![Vec::new(); nv];
        for (j, &(from, to)) in live.iter().map(|&j| (j, &ends[j])) {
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

        for j in 0..nc + ns {
            if !matches!(regime[j], Regime::Exact) {
                continue; // a culvert under its momentum equation, or not a culvert or pump
            }
            let Some(h) = hinge(j) else { continue };
            // Pass B moves a pump's or culvert's water between volumes as a transfer; to a
            // fixed head it stays an outflow solved in every pass.
            if transfers.is_none() || vol_ends(j).is_none() {
                let u = culvert(j).map_or_else(|| depth_pump(j).expect("depth pump").0, |c| c.0);
                extra[u].push(h.clone());
            }
        }
        let mut eta = state.eta.clone();
        // A re-solve's Newton iteration starts from the previous solve's levels where that
        // solve left water: the last solve of this step (pass A before pass B, or the solve
        // before a one-way re-solve), else the previous pressure pass. An empty volume keeps its
        // time-n level, which an isolated empty volume keeps as its solution (spec 4.2, 5.2).
        let start = last.as_deref().or(guess);
        if let Some(g) = start {
            for (i, e) in eta.iter_mut().enumerate() {
                if g[i] > bed[i] {
                    *e = g[i];
                }
            }
        }
        // Volumes with clipped outflows solve with their outflow term added (spec 6.1); the
        // mass account below uses the real volumes.
        let augmented: Vec<std::borrow::Cow<VolumeFn>>;
        let solved = if extra.iter().all(Vec::is_empty) {
            solve_with_known(
                &net.volumes,
                bed,
                bed,
                full,
                &edges,
                &anchors,
                &b,
                &mut eta,
                &opts.newton,
            )
        } else {
            // An added outflow term can reach below the volume's own bed: such a volume is
            // never left out.
            let beds: Vec<f64> = extra
                .iter()
                .zip(bed)
                .map(|(x, &z)| if x.is_empty() { z } else { f64::NEG_INFINITY })
                .collect();
            // Borrowed where nothing is added: cloning every volume (a surface cell's pixels
            // included) on each solve cost a quarter of a coupled run's time.
            augmented = net
                .volumes
                .iter()
                .zip(extra)
                .map(|(v, x)| {
                    if x.is_empty() {
                        std::borrow::Cow::Borrowed(v)
                    } else {
                        std::borrow::Cow::Owned(VolumeFn::Sum(
                            std::iter::once(v.clone()).chain(x).collect(),
                        ))
                    }
                })
                .collect();
            // Their own bottoms and full areas where something is added; the step's where not.
            let (bottoms, fulls): (Vec<f64>, Vec<f64>) = augmented
                .iter()
                .enumerate()
                .map(|(i, v)| match v {
                    std::borrow::Cow::Borrowed(_) => (bed[i], full[i]),
                    std::borrow::Cow::Owned(v) => (v.bottom(), v.full_area()),
                })
                .unzip();
            solve_with_known(
                &augmented,
                &beds,
                &bottoms,
                &fulls,
                &edges,
                &anchors,
                &b,
                &mut eta,
                &opts.newton,
            )
        };
        let newton = match solved {
            Ok(n) => n,
            // An unlimited explicit part asked a volume for water it cannot give: limit it
            // and solve again.
            Err(SolveError::Infeasible { index, .. }) if lazy && !limit_on[index] => {
                limit_on[index] = true;
                transfers = None;
                continue;
            }
            // Any other failure of the unlimited solve: limit every volume the limiter
            // would, as without the lazy check, and solve again.
            Err(_) if lazy && (0..nv).any(|i| !limit_on[i] && cand[i] < 1.0) => {
                for i in 0..nv {
                    limit_on[i] |= cand[i] < 1.0;
                }
                transfers = None;
                continue;
            }
            Err(e) => return Err(e),
        };
        last = Some(eta.clone());
        work.add(&newton);

        // New flows, and the volume exchanged with boundaries.
        let mut q_new = vec![0.0; nl];
        let mut boundary_inflow = 0.0;
        let mut boundary_outflow = 0.0;
        for (j, &(from, to)) in live.iter().map(|&j| (j, &ends[j])) {
            let lev = |e: End| match e {
                End::Volume(i) => eta[i],
                End::Head(h) => h,
            };
            q_new[j] = big_g[j] - th[j] * dt * c[j] * (lev(to) - lev(from));
            if clipped[j] {
                q_new[j] = q_new[j].max(0.0);
            }
            if let (Some((u, inlet, curve, setting)), Regime::Exact) = (depth_pump(j), regime[j])
                && setting > 0.0
            {
                q_new[j] = setting * depth_pump_rate(curve, eta[u] - inlet);
            }
            if let (Some((u, inlet, ic)), Regime::Exact) = (culvert(j), regime[j]) {
                q_new[j] = ic.rate(eta[u] - inlet).0;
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
            if closings == MAX_ONE_WAY_RESOLVES {
                return Err(SolveError::BadInput(format!(
                    "one-way links {reversed:?} still reverse after {closings} re-solves"
                )));
            }
            for j in reversed {
                closed[j] = true;
            }
            closings += 1;
            resolves += 1;
            work.reversal_resolves += 1;
            continue;
        }

        // Regime checks on outlets and exchanges (spec 6.1, 7).
        let mut switched = Vec::new();
        for j in (nc..nc + ns).filter(|&j| !closed[j]) {
            let Some(st) = law(j) else { continue };
            let control = st.control_level().expect("has a control level");
            let Some((f, t)) = vol_ends(j) else {
                // A clipped outflow to a fixed head H discharges above max(control, H). Its
                // tangent's root lies below that level for a law concave in the head: if the
                // source fell below it, past the level where the law stops, solve again on
                // the chord. (Other links may also drain it below; that needs no chord.)
                if let (true, Regime::Tangent, (End::Volume(u), End::Head(hh))) =
                    (clipped[j], regime[j], ends[j])
                {
                    // A pump discharges above its inlet's floor, whatever the head it lifts to.
                    let control = if st.kind.lifts() {
                        control
                    } else {
                        control.max(hh)
                    };
                    let root = state.eta[u] - q_law[j] / (c[j] * th[j] * dt);
                    if state.eta[u] > control
                        && eta[u] < control - LEVEL_TOL
                        && root < control - LEVEL_TOL
                    {
                        let (g, k, w) = chord(q_law[j], u, control, hh);
                        regime[j] = Regime::HeadChord(g, k, w);
                        switched.push(j);
                    }
                }
                continue;
            };
            match regime[j] {
                Regime::Secant(..) | Regime::HeadChord(..) | Regime::Exact => {}
                Regime::Free {
                    from_up,
                    q0,
                    k: k0,
                    chord: c0,
                    ..
                } => {
                    let (u, d) = if from_up { (f, t) } else { (t, f) };
                    if transfers.is_none() {
                        // Pass A: the source fell below the control level, past the tangent's
                        // root. Solve again on the chord.
                        let root = state.eta[u] - q0 / k0;
                        if !c0 && eta[u] < control - LEVEL_TOL && root < control - LEVEL_TOL {
                            let (g, k, w) = chord(q0, u, control, state.eta[u]);
                            regime[j] = Regime::Free {
                                from_up,
                                q0,
                                g,
                                k,
                                w,
                                chord: true,
                            };
                            switched.push(j);
                        }
                    } else if eta[d] > control && !st.kind.lifts() {
                        // Free → submerged: once pass B has delivered the water, a receiving
                        // level above the control level means the free law overstated the
                        // flow, and could have carried water past the source's level. Solve
                        // again with the chord between the two levels.
                        regime[j] = secant(j);
                        switched.push(j);
                    }
                }
                Regime::Tangent if st.kind.lifts() => {
                    // A pump's tangent drained its inlet below its floor: solve again with the
                    // chord from the floor to the time-n flow, as a clipped outflow of the inlet
                    // (pass A) and a transfer (pass B), as for a free structure (spec 6.1).
                    if state.eta[f] > control && eta[f] < control - LEVEL_TOL {
                        let (g, k, w) = chord(q_law[j], f, control, state.eta[f]);
                        regime[j] = Regime::Free {
                            from_up: true,
                            q0: q_law[j],
                            g,
                            k,
                            w,
                            chord: true,
                        };
                        switched.push(j);
                    }
                }
                Regime::Tangent => {
                    let d0 = state.eta[f] - state.eta[t];
                    let d1 = eta[f] - eta[t];
                    let moved = th[j] * q_new[j] + (1.0 - th[j]) * q_old[j];
                    if moved * d0 > 0.0 && d1 * d0.signum() < -LEVEL_TOL {
                        // The tangent carried water past the level of its source: the levels
                        // move by Q^n / k at most, the tangent's root, which lies beyond equal
                        // levels for a law concave in the head (spec 6.1). Use the chord.
                        regime[j] = secant(j);
                        switched.push(j);
                    } else if free_regime(st, eta[f], eta[t]).is_some() {
                        // Submerged → free: the lower side fell below the control level
                        // during the step, so the tangent was in the wrong regime.
                        let from_up = st.kind.one_way() || state.eta[f] >= state.eta[t];
                        let up = if from_up { state.eta[f] } else { state.eta[t] };
                        let k = st.free_slope(up, from_up);
                        if k > 0.0 {
                            let q = st.free_flow(up, from_up);
                            regime[j] = Regime::Free {
                                from_up,
                                q0: q,
                                g: q,
                                k,
                                w: th[j],
                                chord: false,
                            };
                            switched.push(j);
                        }
                    }
                }
            }
        }
        if !switched.is_empty() {
            resolves += 1;
            work.regime_resolves += 1;
            transfers = None;
            continue;
        }
        if transfers.is_none() && (0..nc + ns).any(|j| transfer_from_up(regime[j], j).is_some()) {
            let mut t: Vec<(usize, f64, f64)> = (0..nc + ns)
                .filter_map(|j| {
                    let from_up = transfer_from_up(regime[j], j)?;
                    let moved = dt * (th[j] * q_new[j] + (1.0 - th[j]) * q_old[j]);
                    Some((j, moved, if from_up { q_new[j] } else { -q_new[j] }))
                })
                .collect();
            // Pass A drains a volume only to within its solver tolerance, so what it moved can
            // exceed what the volume held at time n plus its own inflow by that much, which
            // pass B could not take from it. Such an excess, within twice the tolerance, is
            // removed; a larger one is water the volume received from other links.
            let upstream = |j: usize| {
                let (f, to) = vol_ends(j).expect("free");
                if transfer_from_up(regime[j], j) == Some(true) {
                    f
                } else {
                    to
                }
            };
            // Pass A's tolerance for the source is that of its equation there: a level
            // tolerance over its plan area plus the slopes of its clipped outflows (pass A's
            // `θ Δt k`, which can far exceed the area on a stiff chord), and round-off relative
            // to the volume and the flows it carries.
            let mut sent = vec![0.0; nv];
            let mut carried = vec![0.0; nv];
            let mut slope = vec![0.0; nv];
            for &(j, moved, _) in &t {
                let u = upstream(j);
                sent[u] += moved;
                carried[u] += dt * (q_law[j].abs() + q_new[j].abs());
                slope[u] += th[j] * dt * (c[j] * th[j] * dt);
                slope[u] += hinge(j).map_or(0.0, VolumeFn::full_area);
            }
            for (j, moved, _) in &mut t {
                let u = upstream(*j);
                let avail = (vol_n[u] + dt * sources[u]).max(0.0);
                let n_opts = &opts.newton;
                let tol = n_opts.atol_level * (net.volumes[u].full_area() + slope[u])
                    + n_opts.rtol * (avail + sent[u] + carried[u])
                    + ATOL_FLOOR;
                if sent[u] > avail && sent[u] <= avail + 2.0 * tol {
                    *moved *= avail / sent[u];
                }
            }
            transfers = Some(t);
            work.pass_b_resolves += 1;
            continue;
        }
        for &(j, _, q) in transfers.iter().flatten() {
            q_new[j] = q;
        }
        // Culvert inlet control (spec 6.1), once the step's water has arrived: a culvert's
        // flow is the lesser of its momentum equation's and its inlet's rating. Under its
        // momentum equation, a flow above the rating at the new inlet level switches it to
        // inlet control unless both ends are full (EPA SWMM's `isFull`); under inlet control, a
        // momentum flow below the rating switches it back, at most once in a step. Full ends
        // block entry, not exit. A step therefore solves again at most three times for a
        // culvert.
        let mut culverts_moved = false;
        for j in 0..nc {
            if closed[j] {
                continue;
            }
            let Some((u, inlet, ic)) = culvert(j) else {
                continue;
            };
            let rated = ic.rate(eta[u] - inlet).0;
            let full = full_both(j, &eta);
            let next = match regime[j] {
                Regime::Tangent => (c_mom[j] > 0.0 && !full && q_new[j] > 0.0 && q_new[j] > rated)
                    .then_some(Regime::Exact),
                Regime::Exact => {
                    let lev = |e: End| match e {
                        End::Volume(i) => eta[i],
                        End::Head(h) => h,
                    };
                    let (from, to) = ends[j];
                    let q_mom = g_mom[j] - th_mom[j] * dt * c_mom[j] * (lev(to) - lev(from));
                    (!culvert_left[j] && q_mom < q_new[j]).then_some(Regime::Tangent)
                }
                _ => None,
            };
            if let Some(r) = next {
                culvert_left[j] |= matches!(r, Regime::Tangent);
                regime[j] = r;
                culverts_moved = true;
            }
        }
        if culverts_moved {
            resolves += 1;
            work.culvert_resolves += 1;
            transfers = None;
            continue;
        }
        if lazy {
            let tol = opts.newton.atol_level;
            let mut more = false;
            for i in 0..nv {
                if !limit_on[i] && cand[i] < 1.0 && eta[i] < bed[i] - tol {
                    limit_on[i] = true;
                    more = true;
                }
            }
            if more {
                work.limiter_resolves += 1;
                transfers = None;
                continue;
            }
        }
        culverts.inlet_control = (0..nc)
            .map(|j| culvert(j).is_some() && matches!(regime[j], Regime::Exact))
            .collect();
        culverts.left = culvert_left;
        return Ok(Solved {
            eta,
            q: q_new,
            boundary_inflow,
            boundary_outflow,
            newton,
            work,
            limited,
            limited_volumes,
            resolves,
            closed,
        });
    }
}

/// An outlet's regularized rating and its slope at head `h > 0` (spec 6.1): `c h^b` for
/// `h ≥ OUTLET_H_REG`, the line through zero and `(h_r, c h_r^b)` below, which keeps the slope
/// bounded as the head vanishes for `b < 1`. Zero for `h ≤ 0`.
fn outlet_rating(h: f64, c: f64, b: f64) -> (f64, f64) {
    if h <= 0.0 {
        (0.0, 0.0)
    } else if h >= OUTLET_H_REG {
        (c * h.powf(b), c * b * h.powf(b - 1.0))
    } else {
        let k_lin = c * OUTLET_H_REG.powf(b - 1.0);
        (k_lin * h, k_lin)
    }
}

/// The free regime of a structure between two volumes (spec 6.1, 7): the receiving level at
/// or below the control level, the source level above it, so the flow depends on the source
/// level only. An exchange or orifice receives on its lower side, strictly below the crest; an outlet
/// always discharges from `from`, and is free with `to` at or below `z_outlet` (its control
/// level is then `z* = z_outlet`). Returns whether `from` is the upstream end, and the law's
/// flow and slope at the upstream level.
fn free_regime(st: &Structure, l_from: f64, l_to: f64) -> Option<(bool, f64, f64)> {
    let (from_up, up) = match st.kind {
        StructureKind::Exchange { crest, .. }
        | StructureKind::Orifice { crest, .. }
        | StructureKind::Weir(Weir { crest, .. }) => {
            let (from_up, up, down) = if l_from >= l_to {
                (true, l_from, l_to)
            } else {
                (false, l_to, l_from)
            };
            if !(down < crest && up > crest) {
                return None;
            }
            (from_up, up)
        }
        StructureKind::Rating(Rating { crest, gated, .. }) => {
            let (from_up, up, down) = if l_from >= l_to {
                (true, l_from, l_to)
            } else {
                (false, l_to, l_from)
            };
            if !(down < crest && up > crest) || (gated && !from_up) {
                return None;
            }
            (from_up, up)
        }
        StructureKind::Outlet { z_outlet, .. } => {
            if !(l_to <= z_outlet && l_from > z_outlet) {
                return None;
            }
            (true, l_from)
        }
        StructureKind::Pump { .. } | StructureKind::DepthPump { .. } | StructureKind::Closed => {
            return None;
        }
    };
    let (q, k) = (st.free_flow(up, from_up), st.free_slope(up, from_up));
    (k > 0.0).then_some((from_up, q, k))
}

/// The non-oscillatory weight of a structure (spec 6.1): with stiffness
/// `z = k Δt (1/A_from + 1/A_to)`, `θ = max(least, 1 − 1/z)`; 1 when an end is dry
/// (`inv_area` infinite).
fn stiff_weight(k: f64, dt: f64, inv_area: f64, least: f64) -> f64 {
    let z = k * dt * inv_area;
    if z.is_nan() || z <= 0.0 {
        least
    } else if z.is_infinite() {
        1.0
    } else {
        least.max(1.0 - 1.0 / z)
    }
}

/// How an outlet or exchange is solved in a step (spec 6.1, 7).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Regime {
    /// The tangent at time `n`: an ordinary symmetric link between volumes, or a clipped
    /// outflow to a fixed head.
    Tangent,
    /// Free, between two volumes: the flow depends on the upstream level only. Pass A solves
    /// it as a clipped outflow `max(0, g + k (η_u − η_u^n))` of the upstream volume `u`, with
    /// weight `w`; pass B moves the volume found as a fixed transfer. `q0` is the law at time
    /// `n`. `chord` marks the chord (`g = k_s (η_u^n − control)`) in place of the tangent.
    Free {
        from_up: bool,
        q0: f64,
        g: f64,
        k: f64,
        w: f64,
        chord: bool,
    },
    /// A clipped outflow to a fixed head on the chord: `G`, `k_s` and the weight.
    HeadChord(f64, f64, f64),
    /// A depth pump from a volume, solved exactly and fully implicit: `Δt R(η_u − inlet)` in
    /// its inlet's volume function (pass A), and to a volume, a transfer in pass B.
    Exact,
    /// The chord through zero, `Q^{n+1} = k_s (η_from − η_to)`, with `k_s = |Q^n| / h^n`
    /// and the non-oscillatory weight `θ` for `k_s`. Used when the tangent or the free law
    /// would carry water past the level of its source within the step.
    Secant(f64, f64),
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

/// A conduit's depth for its flow area, friction and advection, and the weight `ρ` on the mean
/// (spec 3.1): the mean of its end depths, moved towards its upstream end's as the water arriving
/// at its upstream end turns supercritical (`ρ` from 1 to 0 as that Froude number rises from 1/2
/// to 1). `u_in` is that water's speed: the flow-weighted speed of the conduits feeding the
/// upstream volume (`approach_speeds`), `None` for no weighting. Supercritical flow is governed
/// from upstream; the centred mean made a steep chain's junction depths saw-tooth without end
/// (`docs/results/steep-conduits.md`). Still water (a pond, a manhole fed from the surface)
/// arrives at no speed, so a conduit it feeds keeps the mean: weighting there by the conduit's
/// own speed held a pond above a steep pipe near the pipe's normal depth, far below the critical
/// entrance energy (`docs/results/steep-entrance.md`).
fn conduit_depth(
    k: &Conduit,
    q: f64,
    h_from: f64,
    h_to: f64,
    g: f64,
    u_in: Option<f64>,
) -> (f64, f64) {
    let (hf, ht) = (h_from.max(0.0), h_to.max(0.0));
    let h = 0.5 * (hf + ht);
    let Some(u_in) = u_in else {
        return (h, 1.0);
    };
    if q == 0.0 || u_in <= 0.0 {
        return (h, 1.0);
    }
    let up = if q >= 0.0 { hf } else { ht };
    // A full upstream end is pressurized: it has no free surface, and no Froude number
    // governs it (as in EPA SWMM 5, `dwflow.c`, which weights only conduits not full).
    if up >= k.section.depth() {
        return (h, 1.0);
    }
    let a_up = k.section.area(up);
    if a_up <= 0.0 {
        // Water arriving at a dry upstream end is infinitely supercritical there: the limit of
        // the weight is 0, so the pressure area is the dry end's, zero (spec 3.1). The flow area
        // and friction keep the mean depth.
        return (h, 0.0);
    }
    // The arriving water's speed, at most the conduit's own at its upstream end.
    let u = u_in.min(q.abs() / a_up);
    let rho = inertial_damping(u, a_up, k.section.top_width(up), g);
    (up + (h - up) * rho, rho)
}

/// A conduit's entrance at time `n` (spec 3.1, entrance energy): how far its entrance depth
/// lies below its node's level, and the critical flow `Q_c(E)` for the node's energy `E` with
/// its slope `dQ_c/dE`.
#[derive(Clone, Copy, Debug)]
struct Entrance {
    drop: f64,
    q_cap: f64,
    dq_cap: f64,
}

/// The entrance of conduit `k` at flow `q` and end depths `depths`, where water arriving at its
/// upstream node slower than it leaves accelerates into it; `None` where it does not (no flow,
/// a fixed head or a culvert upstream, water arriving at least as fast, or a dry node). The node's energy is its depth above the conduit's invert plus the
/// velocity head of the water arriving, `u = F / Q_out` from the node's momentum flux (spec
/// 4.3). The entrance depth `y_e` has that energy for `q` on the subcritical branch,
/// `y_e + q² / (2 g A(y_e)²) = E`; below the critical energy there is none, and the entrance
/// stands at critical depth.
fn entrance_state(
    k: &Conduit,
    q: f64,
    depths: (f64, f64),
    node_flux: &[Option<NodeFlux>],
    g: f64,
) -> Option<Entrance> {
    if q == 0.0 || k.inlet_control.is_some() {
        return None;
    }
    let (up, h_up) = if q > 0.0 {
        (k.from, depths.0)
    } else {
        (k.to, depths.1)
    };
    let End::Volume(i) = up else {
        return None;
    };
    if h_up <= 0.0 {
        return None;
    }
    let qa = q.abs();
    let a_up = k.section.area(h_up);
    if a_up <= 0.0 {
        return None;
    }
    // Only still water: a node that conduits feed passes their momentum flux on (spec 4.3),
    // which carries a gradual acceleration; still water arrives with none.
    if node_flux[i].is_some() {
        return None;
    }
    let u_arr = 0.0;
    // The conduit's own speed at its upstream end, over no less than its critical area, as the
    // node fluxes take it (spec 4.3): supercritical water arriving at a supercritical end is not
    // accelerated.
    let a_c = k.section.area(critical_depth(&k.section, qa, g));
    if u_arr >= qa / a_up.max(a_c) {
        return None;
    }
    let e = h_up + u_arr * u_arr / (2.0 * g);
    // At or above full depth the velocity head is still lost, at the full area (areas are full
    // above the crown), so the drop is continuous through it.
    let (q_cap, dq_cap) = crate::section::entrance_capacity(&k.section, e, g)?;
    let energy = |y: f64| {
        let a = k.section.area(y);
        y + qa * qa / (2.0 * g * a * a)
    };
    let yc = critical_depth(&k.section, qa, g).min(e);
    let y_e = if energy(yc) >= e {
        yc
    } else {
        // Specific energy rises with depth above critical: bisect on [y_c, E].
        let (mut lo, mut hi) = (yc, e);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if energy(mid) < e {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    Some(Entrance {
        drop: (h_up - y_e).max(0.0),
        q_cap,
        dq_cap,
    })
}

/// The speed of the water arriving at the upstream end of conduit `k` for flow `q`
/// (`conduit_depth`): `None` when the weighting is off (`approach` empty), zero at a fixed head.
fn arrival_speed(approach: &[f64], k: &Conduit, q: f64) -> Option<f64> {
    if approach.is_empty() {
        return None;
    }
    let up = if q >= 0.0 { k.from } else { k.to };
    Some(match up {
        End::Volume(i) => approach[i],
        End::Head(_) => 0.0,
    })
}

/// Each volume's arrival speed at time `n` (spec 3.1): the speed of the conduits that flow into
/// it, weighted by their flows, each over its area at the mean of its end depths; zero where no
/// conduit flows in.
fn approach_speeds(net: &Network, state: &State) -> Vec<f64> {
    let nv = net.volumes.len();
    let (mut q_in, mut qu_in) = (vec![0.0; nv], vec![0.0; nv]);
    let depth = |e: End, z: f64| match e {
        End::Volume(v) => (state.eta[v] - z).max(0.0),
        End::Head(hh) => (hh - z).max(0.0),
    };
    for (j, k) in net.conduits.iter().enumerate() {
        let q = state.q[j];
        let down = if q > 0.0 {
            k.to
        } else if q < 0.0 {
            k.from
        } else {
            continue;
        };
        if let End::Volume(i) = down {
            let a = k
                .section
                .area(0.5 * (depth(k.from, k.z_from) + depth(k.to, k.z_to)));
            if a > 0.0 {
                q_in[i] += q.abs();
                qu_in[i] += q * q / a;
            }
        }
    }
    (0..nv)
        .map(|i| {
            if q_in[i] > 0.0 {
                qu_in[i] / q_in[i]
            } else {
                0.0
            }
        })
        .collect()
}

/// Each conduit's pressure area in a pass and how it was weighted, `None` for a conduit without
/// a pressure term.
type PressureAreas = Vec<Option<(f64, AreaWeight)>>;

/// How a conduit's pressure area is weighted over a step: `rho` on the mean of its end areas and
/// `1 − rho` on its upstream end's, upstream by the direction of its time-`n` flow (spec 3.1),
/// with the upstream end lowered by its entrance's `drop`. Fixed from time `n`, so every pass
/// of a step weights the same way.
#[derive(Clone, Copy, Debug)]
struct AreaWeight {
    rho: f64,
    forward: bool,
    drop: f64,
}

impl AreaWeight {
    /// The pressure area at its nodes' depths `h_from` and `h_to` above the conduit's ends
    /// (negative depths count as dry).
    fn pressure_area(self, k: &Conduit, h_from: f64, h_to: f64) -> f64 {
        let (h_from, h_to) = if self.forward {
            (h_from - self.drop, h_to)
        } else {
            (h_from, h_to - self.drop)
        };
        let (hf, ht) = (h_from.max(0.0), h_to.max(0.0));
        let mean = k.section.mean_area(hf, ht);
        if self.rho >= 1.0 {
            return mean;
        }
        let up = k.section.area(if self.forward { hf } else { ht });
        up + (mean - up) * self.rho
    }
}

/// Each conduit's depth at time `n` as its update takes it (spec 3.1): its end depths, the
/// upstream end lowered by an entrance's drop, weighted toward the upstream end by the Froude
/// number of the water arriving. The depth its flow area, friction and Courant limit use, and
/// the depth a conduit reports. Not EPA SWMM 5's under [`StepOptions::swmm_momentum`].
#[must_use]
pub fn conduit_depths(net: &Network, state: &State, opts: &StepOptions) -> Vec<f64> {
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    let approach = if opts.upwind_area && !opts.swmm_momentum {
        approach_speeds(net, state)
    } else {
        Vec::new()
    };
    let entrances = if opts.entrance_energy {
        node_flux_and_entrances(net, state, &[], opts, &mut vec![None; net.conduits.len()]).1
    } else {
        Vec::new()
    };
    net.conduits
        .iter()
        .enumerate()
        .map(|(j, k)| {
            let q = state.q[j];
            let (h_from, h_to) = (level(k.from) - k.z_from, level(k.to) - k.z_to);
            // As in `step`: an entrance lowers the conduit's upstream end, and past it the
            // water moves at the conduit's own speed.
            let entrance = entrances.get(j).copied().flatten();
            let (h_from, h_to) = match entrance {
                Some(en) if q > 0.0 => (h_from - en.drop, h_to),
                Some(en) => (h_from, h_to - en.drop),
                None => (h_from, h_to),
            };
            let u_in = arrival_speed(&approach, k, q)
                .map(|u| if entrance.is_some() { f64::INFINITY } else { u });
            conduit_depth(k, q, h_from, h_to, opts.g, u_in).0
        })
        .collect()
}

/// The level a 2D face's flow area is taken at (spec 3.2): the higher of its two ends', or
/// with [`StepOptions::upwind_face_depth`] the upwind end's by the direction of its flow `q`.
fn face_flow_level(from: f64, to: f64, q: f64, opts: &StepOptions) -> f64 {
    match (opts.upwind_face_depth, q) {
        (true, q) if q > 0.0 => from,
        (true, q) if q < 0.0 => to,
        _ => from.max(to),
    }
}

/// The largest step that keeps every wet link's advective Courant number `|u| Δt / L` at most
/// `courant`, from the state at time `n` (spec 4.4). Infinite for the local-inertial model or
/// when nothing flows.
#[must_use]
pub fn stable_dt(net: &Network, state: &State, opts: &StepOptions, courant: f64) -> f64 {
    let level = |e: End| match e {
        End::Volume(i) => state.eta[i],
        End::Head(h) => h,
    };
    let nf0 = net.conduits.len() + net.structures.len();
    let mut dt = f64::INFINITY;
    // The optional gravity-wave limit on wet faces (spec 4.4), for every momentum model.
    if let Some(cw) = opts.wave_courant {
        for (k, f) in net.faces.iter().enumerate() {
            let lev = face_flow_level(level(f.from), level(f.to), state.q[nf0 + k], opts);
            let (area, width) = (f.section.volume(lev), f.section.slope(lev));
            if area > 0.0 && width > 0.0 {
                let u = match opts.face_advection {
                    FaceAdvection::Damped => state.q[nf0 + k] / area,
                    FaceAdvection::StellingDuinmeijer => face_velocity(state, nf0, k, area),
                };
                let speed = u.abs() + (opts.g * area / width).sqrt();
                dt = dt.min(cw * f.length / speed);
            }
        }
    }
    if opts.momentum == Momentum::LocalInertial {
        return dt;
    }
    let depths = if opts.swmm_momentum {
        Vec::new()
    } else {
        conduit_depths(net, state, opts)
    };
    for (j, k) in net.conduits.iter().enumerate() {
        if opts.swmm_momentum {
            // EPA SWMM 5 compatibility mode: the velocity its own update uses, `Q / aMid` with
            // its end depths (spec 8), so that a step this limit allows passes the step's check.
            let q = state.q[j].abs();
            if q > 0.0 {
                let levels = (level(k.from), level(k.to));
                if let Some(a) = swmm5::velocity_area(net, k, state.q[j], levels, opts.g) {
                    dt = dt.min(courant * k.length * a / q);
                }
            }
            continue;
        }
        let h = depths[j];
        let area = k.section.area(h);
        // A still conduit with water at its higher end (spec 4.4, reachable flow): within the
        // step that water can start to run in at critical depth, `2/3` of its depth over the
        // inlet, so its speed bounds the step as a running conduit's would. Without it a
        // conduit that a step left dry set no limit, the next step was long enough to drain
        // its upstream junction past empty, and the two alternated (`docs/results/rtc-parity.md`).
        let still = state.q[j] == 0.0 || h < SD_FILM_DEPTH;
        if still && !k.closed && opts.reachable_courant {
            // A flow on a film (its ends drained by the last step) runs at least at its own
            // critical depth; a trickle whose critical depth is under `REACHABLE_TRICKLE_DEPTH`
            // sets none (the Bellinge film test in `tests/step.rs`).
            let q = state.q[j].abs();
            if q > 0.0 {
                let yc = critical_depth(&k.section, q, opts.g);
                let a = k.section.area(yc);
                if yc >= REACHABLE_TRICKLE_DEPTH && a > 0.0 {
                    dt = dt.min(courant * k.length * a / q);
                }
            }
            let (yf, yt) = (level(k.from) - k.z_from, level(k.to) - k.z_to);
            let y = yf.max(yt).min(k.section.depth());
            if y >= SD_FILM_DEPTH {
                let yc = 2.0 * y / 3.0;
                let (a, w) = (k.section.area(yc), k.section.top_width(yc));
                if a > 0.0 && w > 0.0 {
                    dt = dt.min(courant * k.length / (opts.g * a / w).sqrt());
                }
            }
        }
        // As in `step`: a film carries no advection and sets no limit (spec 4.4).
        if h >= SD_FILM_DEPTH && area > 0.0 && state.q[j] != 0.0 {
            // As in `step`, the speed is the flow over the larger of the area and the area at
            // critical depth (spec 4.4). That area is at least `area`, so it is computed only
            // where `area` alone would bind.
            let q = state.q[j].abs();
            if courant * k.length * area / q < dt {
                let a = area.max(k.section.area(critical_depth(&k.section, q, opts.g)));
                dt = dt.min(courant * k.length * a / q);
            } else {
                dt = dt.min(courant * k.length * area / q);
            }
        }
    }
    // Faces where advection is active, as in `step`. Explicit upwind advection
    // in 2D is bounded by the sum over each cell's outflowing faces, Δt Σ_out |u_f| / L_f
    // (spec 4.4); a single face's own number is the special case of a cell with one outflow.
    let mut rate = vec![0.0_f64; net.volumes.len()];
    for (k, f) in net.faces.iter().enumerate() {
        let lev = face_flow_level(level(f.from), level(f.to), state.q[nf0 + k], opts);
        let (area, width) = (f.section.volume(lev), f.section.slope(lev));
        let q = state.q[nf0 + k];
        let u = match opts.face_advection {
            FaceAdvection::Damped if area > 0.0 => q / area,
            FaceAdvection::Damped => 0.0,
            FaceAdvection::StellingDuinmeijer => face_velocity(state, nf0, k, area),
        };
        if u != 0.0 && face_advects(opts.face_advection, u, area, width, opts.g) {
            if let End::Volume(i) = if q > 0.0 { f.from } else { f.to } {
                rate[i] += u.abs() / f.length;
            }
            dt = dt.min(courant * f.length / u.abs());
        }
    }
    for r in rate {
        if r > 0.0 {
            dt = dt.min(courant / r);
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

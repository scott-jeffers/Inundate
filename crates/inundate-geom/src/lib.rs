//! Volume functions for Inundate (design spec, Sections 3.2–3.3 and 5.2.1).
//!
//! Every volume in the model (a node, a conduit segment, a 2D cell) stores water as a function
//! of its level `η`: `V(η)`. The nested Newton solver needs each `V` split as `V = P − Q`, with
//! `P` and `Q` both non-decreasing and convex, and zero below the volume's lowest point.
//! This crate builds those functions and their slopes `p = P'` and `q = Q'`.
//!
//! Slopes are **right derivatives**: at a breakpoint the slope of the segment above is used,
//! and every slope is exactly zero strictly below the volume's lowest point.

#![forbid(unsafe_code)]

use std::f64::consts::PI;
use std::sync::Arc;

mod shape;
mod storage;
mod swmm_tables;

pub use shape::{Shape, ShapeKind, ShapedVolume};
pub use storage::{AreaCurve, StorageVolume};

/// A volume function with its convex split `V = P − Q`.
#[derive(Debug, Clone, PartialEq)]
pub enum VolumeFn {
    /// Vertical-walled storage: `V = area · max(0, η − invert)`. `Q = 0`.
    Prismatic(Prismatic),
    /// Subgrid terrain: `V = Σ a_k · max(0, η − z_k)` over pixels. `Q = 0`.
    Pixels(Pixels),
    /// A closed circular conduit segment. Not convex; `Q ≠ 0` above half full.
    Circular(Circular),
    /// A trapezoidal (or rectangular) conduit segment, closed at its full depth as EPA SWMM
    /// treats a full open channel. Convex up to full; `Q ≠ 0` above.
    Trapezoid(Trapezoid),
    /// A conduit segment of any other EPA SWMM shape ([`Shape`]), closed at full depth, with
    /// the Jordan split of its width. `Q ≠ 0` wherever the width falls, and above full.
    Shaped(ShapedVolume),
    /// A storage unit whose plan area varies with depth ([`AreaCurve`]), with the Jordan
    /// split of its area. `Q ≠ 0` wherever the area falls.
    Storage(StorageVolume),
    /// A non-decreasing piecewise-linear function ([`Hinges`]), zero below its first level:
    /// not a store of water but an outflow solved inside the Newton, such as a pump's rating
    /// of its inlet depth times `Δt` (spec 6.1). `Q ≠ 0` wherever its slope falls.
    Hinges(Hinges),
    /// The sum of several volume functions, for example a manhole shaft plus the pipe ends.
    /// Its parts are shared on clone: a solve adds an outflow term to a manhole by summing a
    /// clone of it with that term, on every solve (`docs/results/solve-setup.md`).
    Sum(std::sync::Arc<[VolumeFn]>),
}

impl VolumeFn {
    /// The lowest level at which the volume can hold water. Below it `V = P = Q = 0`.
    #[must_use]
    pub fn bottom(&self) -> f64 {
        match self {
            Self::Prismatic(s) => s.invert,
            Self::Pixels(s) => s.bottom(),
            Self::Circular(s) => s.invert,
            Self::Trapezoid(s) => s.invert,
            Self::Shaped(s) => s.invert,
            Self::Storage(s) => s.invert,
            Self::Hinges(s) => s.bottom(),
            Self::Sum(v) => v.iter().map(Self::bottom).fold(f64::INFINITY, f64::min),
        }
    }

    /// `P(η)`, the convex non-decreasing part.
    #[must_use]
    pub fn p(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(s) => s.volume(eta),
            Self::Pixels(s) => s.volume(eta),
            Self::Circular(s) => s.p(eta),
            Self::Trapezoid(s) => s.p(eta),
            Self::Shaped(s) => s.p(eta),
            Self::Storage(s) => s.p(eta),
            Self::Hinges(s) => s.p(eta),
            Self::Sum(v) => v.iter().map(|f| f.p(eta)).sum(),
        }
    }

    /// `Q(η)`, the convex non-decreasing part that is subtracted.
    #[must_use]
    pub fn q(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(_) | Self::Pixels(_) => 0.0,
            Self::Circular(s) => s.q(eta),
            Self::Trapezoid(s) => s.q(eta),
            Self::Shaped(s) => s.q(eta),
            Self::Storage(s) => s.q(eta),
            Self::Hinges(s) => s.q(eta),
            Self::Sum(v) => v.iter().map(|f| f.q(eta)).sum(),
        }
    }

    /// `p(η) = P'(η)`, right derivative.
    #[must_use]
    pub fn p_slope(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(s) => s.slope(eta),
            Self::Pixels(s) => s.slope(eta),
            Self::Circular(s) => s.p_slope(eta),
            Self::Trapezoid(s) => s.p_slope(eta),
            Self::Shaped(s) => s.p_slope(eta),
            Self::Storage(s) => s.p_slope(eta),
            Self::Hinges(s) => s.p_slope(eta),
            Self::Sum(v) => v.iter().map(|f| f.p_slope(eta)).sum(),
        }
    }

    /// `q(η) = Q'(η)`, right derivative.
    #[must_use]
    pub fn q_slope(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(_) | Self::Pixels(_) => 0.0,
            Self::Circular(s) => s.q_slope(eta),
            Self::Trapezoid(s) => s.q_slope(eta),
            Self::Shaped(s) => s.q_slope(eta),
            Self::Storage(s) => s.q_slope(eta),
            Self::Hinges(s) => s.q_slope(eta),
            Self::Sum(v) => v.iter().map(|f| f.q_slope(eta)).sum(),
        }
    }

    /// `(p(η), q(η))` in one evaluation, each bit-identical to [`Self::p_slope`] and
    /// [`Self::q_slope`]: a shaped conduit or a storage unit finds its piece once for both, and
    /// a manhole walks its parts once.
    #[must_use]
    pub fn pq_slope(&self, eta: f64) -> (f64, f64) {
        match self {
            Self::Shaped(s) => s.pq_slope(eta),
            Self::Storage(s) => s.pq_slope(eta),
            Self::Hinges(s) => s.pq_slope(eta),
            // As `Iterator::sum` for `f64`, which starts from `-0.0`.
            Self::Sum(v) => v.iter().fold((-0.0, -0.0), |(a, b), f| {
                let (x, y) = f.pq_slope(eta);
                (a + x, b + y)
            }),
            _ => (self.p_slope(eta), self.q_slope(eta)),
        }
    }

    /// `(V(η), P(η), Q(η))` in one evaluation, each bit-identical to [`Self::volume`],
    /// [`Self::p`] and [`Self::q`]: a circular or shaped conduit computes its flow area once
    /// for all three, which is most of their cost.
    #[must_use]
    pub fn vpq(&self, eta: f64) -> (f64, f64, f64) {
        match self {
            Self::Circular(s) => s.vpq(eta),
            Self::Shaped(s) => s.vpq(eta),
            Self::Storage(s) => s.vpq(eta),
            // As `Iterator::sum` for `f64`, which starts from `-0.0`.
            Self::Sum(v) => v.iter().fold((-0.0, -0.0, -0.0), |(a, b, c), f| {
                let (x, y, z) = f.vpq(eta);
                (a + x, b + y, c + z)
            }),
            _ => (self.volume(eta), self.p(eta), self.q(eta)),
        }
    }

    /// `V(η)`, evaluated directly (not as `P − Q`) where a direct formula exists.
    #[must_use]
    pub fn volume(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(s) => s.volume(eta),
            Self::Pixels(s) => s.volume(eta),
            Self::Circular(s) => s.volume(eta),
            Self::Trapezoid(s) => s.volume(eta),
            Self::Shaped(s) => s.volume(eta),
            Self::Storage(s) => s.volume(eta),
            Self::Hinges(s) => s.volume(eta),
            Self::Sum(v) => v.iter().map(|f| f.volume(eta)).sum(),
        }
    }

    /// `V'(η) = p(η) − q(η)`, right derivative: the plan area of the free surface.
    #[must_use]
    pub fn slope(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(s) => s.slope(eta),
            Self::Pixels(s) => s.slope(eta),
            Self::Circular(s) => s.surface_width(eta) * s.length,
            Self::Trapezoid(s) => s.section.top_width(eta - s.invert) * s.length,
            Self::Shaped(s) => s.slope(eta),
            Self::Storage(s) => s.slope(eta),
            Self::Hinges(s) => s.slope(eta),
            Self::Sum(v) => v.iter().map(|f| f.slope(eta)).sum(),
        }
    }

    /// The volume's full plan area, which scales the solver's level tolerance (spec 5.2.1):
    /// `p` at the top of its range. That is `p` far above everything except for a storage
    /// unit, whose area curve goes on growing above its full depth: there, `p` at full depth.
    #[must_use]
    pub fn full_area(&self) -> f64 {
        match self {
            Self::Storage(s) => s.full_area(),
            Self::Sum(v) => v.iter().map(Self::full_area).sum(),
            _ => self.p_slope(1e300),
        }
    }

    /// Whether `Q ≡ 0`, so the volume function is convex and the outer iteration is not needed.
    #[must_use]
    pub fn is_convex(&self) -> bool {
        match self {
            Self::Prismatic(_) | Self::Pixels(_) => true,
            Self::Circular(_) | Self::Trapezoid(_) | Self::Shaped(_) => false,
            Self::Storage(s) => s.is_convex(),
            Self::Hinges(s) => s.is_convex(),
            Self::Sum(v) => v.iter().all(Self::is_convex),
        }
    }
}

/// Vertical-walled storage of constant plan area above an invert.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Prismatic {
    /// Lowest level, m.
    pub invert: f64,
    /// Plan area, m². Must be positive and finite.
    pub area: f64,
}

impl Prismatic {
    /// A prismatic storage. Panics unless `area > 0` and both values are finite.
    #[must_use]
    pub fn new(invert: f64, area: f64) -> Self {
        assert!(
            invert.is_finite() && area.is_finite() && area > 0.0,
            "invalid prismatic storage"
        );
        Self { invert, area }
    }

    fn volume(&self, eta: f64) -> f64 {
        self.area * (eta - self.invert).max(0.0)
    }

    fn slope(&self, eta: f64) -> f64 {
        if eta >= self.invert { self.area } else { 0.0 }
    }
}

/// Subgrid terrain: a set of pixels with bed levels `z_k` and plan areas `a_k`.
///
/// `V(η) = Σ a_k · max(0, η − z_k)`, convex and piecewise linear (spec Section 3.2).
///
/// Its tables are shared, not copied, when it is cloned: the solver adds outflow terms to a
/// cell's volume by cloning it into a [`VolumeFn::Sum`] on every solve.
#[derive(Debug, Clone, PartialEq)]
pub struct Pixels {
    z: Arc<[f64]>,
    /// `cum_a[k] = a_0 + … + a_{k−1}` over pixels sorted by level.
    cum_a: Arc<[f64]>,
    /// `cum_az[k] = a_0 z_0 + … + a_{k−1} z_{k−1}`.
    cum_az: Arc<[f64]>,
}

impl Pixels {
    /// Builds the function from `(level, area)` pairs. Panics if there are none, or if any level
    /// is not finite or any area is not positive and finite.
    #[must_use]
    pub fn new(pixels: &[(f64, f64)]) -> Self {
        assert!(
            !pixels.is_empty(),
            "a pixel volume needs at least one pixel"
        );
        let mut p: Vec<(f64, f64)> = pixels.to_vec();
        for &(z, a) in &p {
            assert!(
                z.is_finite() && a.is_finite() && a > 0.0,
                "invalid pixel ({z}, {a})"
            );
        }
        p.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut cum_a = Vec::with_capacity(p.len() + 1);
        let mut cum_az = Vec::with_capacity(p.len() + 1);
        let (mut sa, mut saz) = (0.0, 0.0);
        cum_a.push(0.0);
        cum_az.push(0.0);
        for &(z, a) in &p {
            sa += a;
            saz += a * z;
            cum_a.push(sa);
            cum_az.push(saz);
        }
        Self {
            z: p.into_iter().map(|(z, _)| z).collect(),
            cum_a: cum_a.into(),
            cum_az: cum_az.into(),
        }
    }

    /// The lowest pixel level.
    #[must_use]
    pub fn bottom(&self) -> f64 {
        self.z[0]
    }

    /// Number of pixels at or below `eta`.
    fn count(&self, eta: f64) -> usize {
        self.z.partition_point(|&z| z <= eta)
    }

    /// `Σ a_k max(0, η − z_k)`: a volume for cells, a flow area for faces (with `a_k` widths).
    #[must_use]
    pub fn volume(&self, eta: f64) -> f64 {
        let k = self.count(eta);
        // Σ_{z_i ≤ η} a_i (η − z_i), each term non-negative; guard the subtraction's rounding.
        (self.cum_a[k] * eta - self.cum_az[k]).max(0.0)
    }

    /// `Σ_{z_k ≤ η} a_k`: the wet plan area of a cell, or the wet width of a face.
    #[must_use]
    pub fn slope(&self, eta: f64) -> f64 {
        self.cum_a[self.count(eta)]
    }

    /// The level and area (or width) of the only pixel, if there is just one.
    #[must_use]
    pub fn single(&self) -> Option<(f64, f64)> {
        (self.z.len() == 1).then(|| (self.z[0], self.cum_a[1]))
    }

    /// The level that holds volume `v`: the inverse of [`Pixels::volume`], exact on each
    /// linear piece. `v ≤ 0` gives the lowest pixel level.
    #[must_use]
    pub fn level(&self, v: f64) -> f64 {
        if v <= 0.0 {
            return self.z[0];
        }
        // The number of wet pixels `k`: the most such that the volume at the k-th lowest
        // pixel's level (over the k − 1 pixels below it) does not exceed `v`.
        let n = self.z.len();
        let (mut lo, mut hi) = (1, n);
        while lo < hi {
            let mid = (lo + hi).div_ceil(2);
            let at = self.cum_a[mid - 1] * self.z[mid - 1] - self.cum_az[mid - 1];
            if at <= v { lo = mid } else { hi = mid - 1 }
        }
        (v + self.cum_az[lo]) / self.cum_a[lo]
    }
}

/// A non-decreasing piecewise-linear function, zero below its first level `z_0`:
/// `V(η) = v_k + s_k (η − z_k)` on `[z_k, z_{k+1})`, with slopes `s_k ≥ 0`, the last one
/// continuing above. As a sum of hinges `Σ a_k max(0, η − z_k)`, `a_k = s_k − s_{k−1}`, its
/// convex split (spec 5.2.1) puts the rising hinges in `P` and the falling ones in `Q`.
#[derive(Debug, Clone, PartialEq)]
pub struct Hinges {
    // Shared on clone, as for [`Pixels`].
    z: Arc<[f64]>,
    s: Arc<[f64]>,
    /// `v[k] = V(z_k)`.
    v: Arc<[f64]>,
    /// Cumulative sums over the hinges at or below a level, as for [`Pixels`]: the rising
    /// hinges' `a` and `a z`, then the falling hinges' `|a|` and `|a| z`.
    cum_p: Arc<[f64]>,
    cum_pz: Arc<[f64]>,
    cum_q: Arc<[f64]>,
    cum_qz: Arc<[f64]>,
    /// Every value and slope is this times the tabulated one (see [`Hinges::scaled`]).
    scale: f64,
}

impl Hinges {
    /// Builds the function from `(z_k, s_k)`: each level and the slope above it, up to the
    /// next level. Panics if there are none, if a value is not finite, if the levels do not
    /// increase, or if a slope is negative.
    #[must_use]
    pub fn new(segments: &[(f64, f64)]) -> Self {
        assert!(!segments.is_empty(), "hinges need at least one segment");
        for w in segments.windows(2) {
            assert!(w[1].0 > w[0].0, "hinge levels must increase: {segments:?}");
        }
        for &(z, s) in segments {
            assert!(
                z.is_finite() && s.is_finite() && s >= 0.0,
                "invalid hinge ({z}, {s})"
            );
        }
        let n = segments.len();
        let (mut z, mut s) = (Vec::with_capacity(n), Vec::with_capacity(n));
        // Sized once: each starts from zero and gains one value per segment.
        let start = || {
            let mut c = Vec::with_capacity(n + 1);
            c.push(0.0);
            c
        };
        let mut v = start();
        let mut cum = [start(), start(), start(), start()];
        let mut prev = 0.0;
        for (k, &(zk, sk)) in segments.iter().enumerate() {
            if k > 0 {
                let (z0, s0) = segments[k - 1];
                v.push(v[k - 1] + s0 * (zk - z0));
            }
            let a: f64 = sk - prev;
            let (ip, iq) = if a >= 0.0 { (a, 0.0) } else { (0.0, -a) };
            let last = |c: &Vec<f64>| c[c.len() - 1];
            let next = [
                last(&cum[0]) + ip,
                last(&cum[1]) + ip * zk,
                last(&cum[2]) + iq,
                last(&cum[3]) + iq * zk,
            ];
            for (c, x) in cum.iter_mut().zip(next) {
                c.push(x);
            }
            z.push(zk);
            s.push(sk);
            prev = sk;
        }
        let [cum_p, cum_pz, cum_q, cum_qz] = cum;
        Self {
            z: z.into(),
            s: s.into(),
            v: v.into(),
            cum_p: cum_p.into(),
            cum_pz: cum_pz.into(),
            cum_q: cum_q.into(),
            cum_qz: cum_qz.into(),
            scale: 1.0,
        }
    }

    /// The same function times `scale > 0`, sharing the tables: a rating built once can
    /// serve every step's `Δt · Q(η)`.
    #[must_use]
    pub fn scaled(&self, scale: f64) -> Self {
        assert!(
            scale.is_finite() && scale > 0.0,
            "invalid hinge scale {scale}"
        );
        Self {
            scale: self.scale * scale,
            ..self.clone()
        }
    }

    /// The first level, below which the function is zero.
    #[must_use]
    pub fn bottom(&self) -> f64 {
        self.z[0]
    }

    /// Number of levels at or below `eta`.
    fn count(&self, eta: f64) -> usize {
        self.z.partition_point(|&z| z <= eta)
    }

    /// `P(η)`, the rising hinges.
    #[must_use]
    pub fn p(&self, eta: f64) -> f64 {
        let k = self.count(eta);
        self.scale * (self.cum_p[k] * eta - self.cum_pz[k]).max(0.0)
    }

    /// `Q(η)`, the falling hinges.
    #[must_use]
    pub fn q(&self, eta: f64) -> f64 {
        let k = self.count(eta);
        self.scale * (self.cum_q[k] * eta - self.cum_qz[k]).max(0.0)
    }

    /// `P'(η)`, right derivative.
    #[must_use]
    pub fn p_slope(&self, eta: f64) -> f64 {
        self.scale * self.cum_p[self.count(eta)]
    }

    /// `Q'(η)`, right derivative.
    #[must_use]
    pub fn q_slope(&self, eta: f64) -> f64 {
        self.scale * self.cum_q[self.count(eta)]
    }

    /// `(P'(η), Q'(η))`, as [`Self::p_slope`] and [`Self::q_slope`] compute them.
    #[must_use]
    pub fn pq_slope(&self, eta: f64) -> (f64, f64) {
        let k = self.count(eta);
        (self.scale * self.cum_p[k], self.scale * self.cum_q[k])
    }

    /// `V(η)`, evaluated on its segment.
    #[must_use]
    pub fn volume(&self, eta: f64) -> f64 {
        match self.count(eta) {
            0 => 0.0,
            k => self.scale * (self.v[k - 1] + self.s[k - 1] * (eta - self.z[k - 1])),
        }
    }

    /// `V'(η)`, right derivative: the slope of its segment.
    #[must_use]
    pub fn slope(&self, eta: f64) -> f64 {
        match self.count(eta) {
            0 => 0.0,
            k => self.scale * self.s[k - 1],
        }
    }

    /// Whether the slope never falls, so `Q ≡ 0`.
    #[must_use]
    pub fn is_convex(&self) -> bool {
        self.cum_q[self.cum_q.len() - 1] == 0.0
    }
}

/// A circular conduit segment of diameter `d` and length `length` above `invert`.
///
/// `V = length · A(h)`, `h = η − invert`, with `A` the exact circular-segment area, constant
/// above the crown. The convex split (spec Section 5.2.1): `p` is the running maximum of the
/// top width times length, so `p = length · W(h)` up to half full and `length · d` above;
/// `q = p − V'`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circular {
    /// Invert level, m.
    pub invert: f64,
    /// Diameter, m.
    pub d: f64,
    /// Length, m.
    pub length: f64,
}

impl Circular {
    /// A circular conduit segment. Panics unless `d > 0`, `length > 0` and all are finite.
    #[must_use]
    pub fn new(invert: f64, d: f64, length: f64) -> Self {
        assert!(
            invert.is_finite() && d.is_finite() && length.is_finite() && d > 0.0 && length > 0.0,
            "invalid circular conduit"
        );
        Self { invert, d, length }
    }

    /// Flow area at depth `h`, m², exact; clamped to `[0, π d² / 4]`.
    #[must_use]
    pub fn area_at_depth(&self, h: f64) -> f64 {
        circle_area(self.d, h)
    }

    /// Free-surface width at level `eta`, m: `2 √(h (d − h))` inside the pipe, `0` outside.
    #[must_use]
    pub fn surface_width(&self, eta: f64) -> f64 {
        let h = eta - self.invert;
        if h <= 0.0 || h >= self.d {
            0.0
        } else {
            2.0 * (h * (self.d - h)).sqrt()
        }
    }

    fn volume(&self, eta: f64) -> f64 {
        self.length * circle_area(self.d, eta - self.invert)
    }

    fn p(&self, eta: f64) -> f64 {
        let h = eta - self.invert;
        let half = 0.5 * self.d;
        if h <= half {
            self.length * circle_area(self.d, h)
        } else {
            self.length * (circle_half_area(self.d) + self.d * (h - half))
        }
    }

    fn q(&self, eta: f64) -> f64 {
        let h = eta - self.invert;
        let half = 0.5 * self.d;
        if h <= half {
            0.0
        } else {
            let lin = circle_half_area(self.d) + self.d * (h - half);
            // Non-negative in exact arithmetic (the tangent line lies above the concave half).
            (self.length * (lin - circle_area(self.d, h))).max(0.0)
        }
    }

    /// `(V, P, Q)`, as [`Self::volume`], [`Self::p`] and [`Self::q`] compute them.
    fn vpq(&self, eta: f64) -> (f64, f64, f64) {
        let h = eta - self.invert;
        let half = 0.5 * self.d;
        let a = circle_area(self.d, h);
        let v = self.length * a;
        if h <= half {
            (v, v, 0.0)
        } else {
            let lin = circle_half_area(self.d) + self.d * (h - half);
            (v, self.length * lin, (self.length * (lin - a)).max(0.0))
        }
    }

    fn p_slope(&self, eta: f64) -> f64 {
        let h = eta - self.invert;
        if h < 0.0 {
            0.0
        } else if h < 0.5 * self.d {
            self.length * self.surface_width(eta)
        } else {
            self.length * self.d
        }
    }

    fn q_slope(&self, eta: f64) -> f64 {
        let h = eta - self.invert;
        if h < 0.5 * self.d {
            0.0
        } else {
            self.length * (self.d - self.surface_width(eta))
        }
    }
}

/// A conduit cross-section: EPA SWMM's `[XSECTIONS]` shapes `CIRCULAR`, `TRAPEZOIDAL`,
/// `RECT_OPEN`, `RECT_CLOSED` and `TRIANGULAR` (a trapezoid with no bottom), and every other
/// closed or open SWMM shape as a [`Shape`]. Depth `h` is measured from the invert; every
/// function clamps `h` to `[0, depth]`, so a full section behaves as closed.
#[derive(Debug, Clone, PartialEq)]
pub enum Section {
    /// Circle of diameter `d`.
    Circular {
        /// Diameter, m.
        d: f64,
    },
    /// Trapezoid of bottom width `bottom` and side slopes `left`, `right` (horizontal per
    /// vertical), full at `depth`. A rectangle has zero side slopes. `closed` adds the lid's
    /// width to the full wetted perimeter.
    Trapezoid {
        /// Bottom width, m.
        bottom: f64,
        /// Left side slope, horizontal : vertical.
        left: f64,
        /// Right side slope, horizontal : vertical.
        right: f64,
        /// Full depth, m.
        depth: f64,
        /// Whether the section has a lid (`RECT_CLOSED`).
        closed: bool,
    },
    /// Any other EPA SWMM shape (design spec 3.3).
    Shaped(Shape),
    /// `count` identical barrels side by side, each of section `one` (EPA SWMM's barrels;
    /// spec 3.3). Areas, wetted perimeters, widths and volumes are `count` times those of one
    /// barrel, so the hydraulic radius, the velocity, the hydraulic depth and the critical
    /// depth of the flow are those of one barrel carrying its share.
    Barrels {
        /// Number of barrels, at least 2.
        count: u32,
        /// One barrel's section (not itself `Barrels`).
        one: Box<Section>,
    },
}

impl Section {
    /// A circle of diameter `d`.
    #[must_use]
    pub fn circular(d: f64) -> Self {
        Self::Circular { d }
    }

    /// Whether the dimensions are finite and positive (side slopes non-negative).
    #[must_use]
    pub fn is_valid(&self) -> bool {
        match *self {
            Self::Circular { d } => d.is_finite() && d > 0.0,
            Self::Trapezoid {
                bottom,
                left,
                right,
                depth,
                ..
            } => {
                [bottom, left, right, depth].iter().all(|v| v.is_finite())
                    && depth > 0.0
                    && left >= 0.0
                    && right >= 0.0
                    && (bottom > 0.0 || left + right > 0.0)
            }
            Self::Shaped(ref s) => s.depth() > 0.0 && s.full_area() > 0.0,
            Self::Barrels { count, ref one } => {
                count >= 2 && !matches!(**one, Self::Barrels { .. }) && one.is_valid()
            }
        }
    }

    /// One barrel's section, and the number of barrels (1 unless [`Section::Barrels`]).
    #[must_use]
    pub fn barrel(&self) -> (&Section, u32) {
        match self {
            Self::Barrels { count, one } => (one, *count),
            s => (s, 1),
        }
    }

    /// Full depth, m.
    #[must_use]
    pub fn depth(&self) -> f64 {
        match *self {
            Self::Circular { d } => d,
            Self::Trapezoid { depth, .. } => depth,
            Self::Shaped(ref s) => s.depth(),
            Self::Barrels { ref one, .. } => one.depth(),
        }
    }

    /// Flow area at depth `h`, m².
    #[must_use]
    pub fn area(&self, h: f64) -> f64 {
        match *self {
            Self::Circular { d } => circle_area(d, h),
            Self::Trapezoid {
                bottom,
                left,
                right,
                depth,
                ..
            } => {
                let h = h.clamp(0.0, depth);
                h * (bottom + 0.5 * (left + right) * h)
            }
            Self::Shaped(ref s) => s.area(h),
            Self::Barrels { count, ref one } => f64::from(count) * one.area(h),
        }
    }

    /// The mean flow area over depths from `a` to `b`, m²: `(I(b) − I(a)) / (b − a)`, with
    /// `I(h) = ∫₀ʰ A dy` the first moment of the wet area about the free surface (the
    /// hydrostatic pressure force over `ρ g`). Above full depth `A` is the full area. With equal
    /// depths, the area there. Spec 4.2: the conduit pressure term `g Ā Δη` is then the
    /// difference of the hydrostatic forces, and conserves momentum across a jump.
    #[must_use]
    pub fn mean_area(&self, a: f64, b: f64) -> f64 {
        let (lo, hi) = if a <= b {
            (a.max(0.0), b.max(0.0))
        } else {
            (b.max(0.0), a.max(0.0))
        };
        if let Self::Barrels { count, one } = self {
            return f64::from(*count) * one.mean_area(a, b);
        }
        let full = self.depth();
        if hi - lo <= 1e-12 * full {
            return self.area(0.5 * (lo + hi));
        }
        if let Self::Circular { d } = *self {
            // Closed form: I(h) = A (h − r) + (2/3) (h (d − h))^{3/2}, the segment's moment
            // about the chord plus `A (h − r)`; constant `A_full` above the crown. Short
            // intervals by quadrature, where the difference would cancel.
            if hi - lo > 1e-3 * d {
                let moment = |h: f64| {
                    let y = h.min(d);
                    circle_area(d, y) * (y - 0.5 * d)
                        + 2.0 / 3.0 * {
                            let w2 = (y * (d - y)).max(0.0);
                            w2 * w2.sqrt()
                        }
                        + circle_area(d, d) * (h - y)
                };
                return (moment(hi) - moment(lo)) / (hi - lo);
            }
            // A short interval clear of the invert and crown, where the width's square-root
            // ends do not reach: `A` is analytic there, with radius of convergence at least the
            // distance to the nearer rim, which is 50 times the interval at least. One 8-point
            // Gauss rule (error of order (interval / distance)^16) is exact to rounding.
            let rim = lo.min(d - hi);
            if rim >= 50.0 * (hi - lo) {
                return gauss8(&|h| circle_area(d, h), lo, hi) / (hi - lo);
            }
        }
        // A transect's area is piecewise quadratic: its integral in closed form, piece by piece.
        if let Self::Shaped(sh) = self
            && let Some(total) = sh.area_integral(lo, hi)
        {
            return total / (hi - lo);
        }
        // Gauss–Legendre on each smooth piece: between the shape's knots, and above full depth.
        // Adaptive, for the square-root ends of circular arcs (a segment's width at its rim).
        let tol = 1e-12 * self.area(full) * (hi - lo);
        let piece = |a: f64, b: f64| adaptive_gauss8(&|h| self.area(h), a, b, tol, 40);
        let total: f64 = if let Self::Shaped(s) = self {
            let mut edges = vec![lo];
            edges.extend(s.knots().into_iter().filter(|&k| k > lo && k < hi));
            edges.push(hi);
            edges.windows(2).map(|w| piece(w[0], w[1])).sum()
        } else if full > lo && full < hi {
            // The only cut of the other sections: full depth (`lo ≥ 0`, so never the invert).
            [(lo, full), (full, hi)]
                .into_iter()
                .map(|(a, b)| piece(a, b))
                .sum()
        } else {
            [(lo, hi)].into_iter().map(|(a, b)| piece(a, b)).sum()
        };
        total / (hi - lo)
    }

    /// Wetted perimeter at depth `h`, m.
    #[must_use]
    pub fn perimeter(&self, h: f64) -> f64 {
        match *self {
            Self::Circular { d } => circle_perimeter(d, h),
            Self::Trapezoid {
                bottom,
                left,
                right,
                depth,
                closed,
            } => {
                if h <= 0.0 {
                    return 0.0;
                }
                let hh = h.min(depth);
                let sides = hh * ((1.0 + left * left).sqrt() + (1.0 + right * right).sqrt());
                let lid = if closed && h >= depth {
                    bottom + (left + right) * depth
                } else {
                    0.0
                };
                bottom + sides + lid
            }
            Self::Shaped(ref s) => s.perimeter(h),
            Self::Barrels { count, ref one } => f64::from(count) * one.perimeter(h),
        }
    }

    /// Free-surface width at depth `h`, m: zero when dry or full.
    #[must_use]
    pub fn top_width(&self, h: f64) -> f64 {
        match *self {
            Self::Circular { d } => {
                if h <= 0.0 || h >= d {
                    0.0
                } else {
                    2.0 * (h * (d - h)).sqrt()
                }
            }
            Self::Trapezoid {
                bottom,
                left,
                right,
                depth,
                ..
            } => {
                if h < 0.0 || h >= depth {
                    0.0
                } else {
                    bottom + (left + right) * h
                }
            }
            Self::Shaped(ref s) => s.top_width(h),
            Self::Barrels { count, ref one } => f64::from(count) * one.top_width(h),
        }
    }

    /// The volume function of a segment of this section, `length` long, with its invert at
    /// `invert`.
    #[must_use]
    pub fn volume_fn(&self, invert: f64, length: f64) -> VolumeFn {
        match *self {
            Self::Circular { d } => VolumeFn::Circular(Circular::new(invert, d, length)),
            Self::Trapezoid { .. } => {
                VolumeFn::Trapezoid(Trapezoid::new(invert, self.clone(), length))
            }
            Self::Shaped(ref s) => s.volume_fn(invert, length),
            // Volume is length times area: `count` barrels hold what one `count` times as
            // long would.
            Self::Barrels { count, ref one } => one.volume_fn(invert, f64::from(count) * length),
        }
    }
}

/// A trapezoidal conduit segment, closed at full depth (no storage above it). The convex
/// split: `p` is the running maximum of the top width times length, which is the top width
/// itself below full (it only widens) and the full top width above; `q = p − V'` is zero below
/// full and the full top width (times length) above.
#[derive(Debug, Clone, PartialEq)]
pub struct Trapezoid {
    /// Invert level, m.
    pub invert: f64,
    /// The section (a `Section::Trapezoid`).
    pub section: Section,
    /// Length, m.
    pub length: f64,
}

impl Trapezoid {
    /// A trapezoidal segment. Panics unless the section is a valid trapezoid and `length > 0`.
    #[must_use]
    pub fn new(invert: f64, section: Section, length: f64) -> Self {
        assert!(
            matches!(section, Section::Trapezoid { .. })
                && section.is_valid()
                && invert.is_finite()
                && length.is_finite()
                && length > 0.0,
            "invalid trapezoidal conduit"
        );
        Self {
            invert,
            section,
            length,
        }
    }

    fn full_width(&self) -> f64 {
        let Section::Trapezoid {
            bottom,
            left,
            right,
            depth,
            ..
        } = self.section
        else {
            unreachable!("checked in new")
        };
        bottom + (left + right) * depth
    }

    fn volume(&self, eta: f64) -> f64 {
        self.length * self.section.area(eta - self.invert)
    }

    fn p(&self, eta: f64) -> f64 {
        let (h, dep) = (eta - self.invert, self.section.depth());
        if h <= dep {
            self.length * self.section.area(h)
        } else {
            self.length * (self.section.area(dep) + self.full_width() * (h - dep))
        }
    }

    fn q(&self, eta: f64) -> f64 {
        let (h, dep) = (eta - self.invert, self.section.depth());
        if h <= dep {
            0.0
        } else {
            self.length * self.full_width() * (h - dep)
        }
    }

    fn p_slope(&self, eta: f64) -> f64 {
        let (h, dep) = (eta - self.invert, self.section.depth());
        if h < 0.0 {
            0.0
        } else if h < dep {
            self.length * self.section.top_width(h)
        } else {
            self.length * self.full_width()
        }
    }

    fn q_slope(&self, eta: f64) -> f64 {
        if eta - self.invert < self.section.depth() {
            0.0
        } else {
            self.length * self.full_width()
        }
    }
}

/// Wetted perimeter of a circular segment of depth `h` in a circle of diameter `d`:
/// `d θ / 2 = 2 d asin(√(h/d))`, clamped to `[0, π d]`, with [`asin_unit`].
#[must_use]
pub fn circle_perimeter(d: f64, h: f64) -> f64 {
    if h <= 0.0 {
        0.0
    } else if h >= d {
        PI * d
    } else {
        2.0 * d * asin_unit((h / d).sqrt())
    }
}

/// `∫ f` over `[a, b]` by 8-point Gauss–Legendre (exact for polynomials of degree 15).
fn gauss8(f: &impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let (m, r) = (0.5 * (a + b), 0.5 * (b - a));
    r * X
        .iter()
        .zip(W)
        .map(|(&x, w)| w * (f(m - r * x) + f(m + r * x)))
        .sum::<f64>()
}

/// `∫ f` over `[a, b]` by 8-point Gauss–Legendre, halving the interval until the two halves
/// agree with the whole within `tol` or `depth` halvings are spent.
fn adaptive_gauss8(f: &impl Fn(f64) -> f64, a: f64, b: f64, tol: f64, depth: u32) -> f64 {
    let whole = gauss8(f, a, b);
    let m = 0.5 * (a + b);
    let (left, right) = (gauss8(f, a, m), gauss8(f, m, b));
    if depth == 0 || (left + right - whole).abs() <= tol {
        left + right
    } else {
        adaptive_gauss8(f, a, m, 0.5 * tol, depth - 1)
            + adaptive_gauss8(f, m, b, 0.5 * tol, depth - 1)
    }
}

/// `circle_area(d, d / 2)`, bit for bit, without its `asin`: at half depth `h / d = 1/2`
/// exactly, `sin θ`'s factor `1 − 2 h / d` is zero, so the area is `d² θ / 8` with
/// `θ = 4 asin √(1/2)`, the same `θ` `circle_area` computes. Conduit volumes take it on every
/// evaluation above half full.
#[must_use]
pub fn circle_half_area(d: f64) -> f64 {
    static THETA: std::sync::LazyLock<f64> =
        std::sync::LazyLock::new(|| 4.0 * asin_unit(0.5f64.sqrt()));
    d * d * *THETA / 8.0
}

/// `asin(s)` for `0 ≤ s < 1`, the only arguments the circle's geometry passes.
///
/// Ported from the Rust `libm` crate (MIT; `src/math/asin.rs`), itself from FreeBSD's
/// `msun/src/e_asin.c`, under this notice:
///
/// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
/// Developed at SunSoft, a Sun Microsystems, Inc. business.
/// Permission to use, copy, modify, and distribute this software is freely granted,
/// provided that this notice is preserved.
///
/// The same algorithm as the platform's `asin` on Linux (glibc), without the sign, NaN,
/// `|s| ≥ 1` and errno handling, and the same on every platform.
#[inline]
fn asin_unit(s: f64) -> f64 {
    const PIO2_HI: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
    const PIO2_LO: f64 = f64::from_bits(0x3c91_a626_3314_5c07);
    const P_S0: f64 = f64::from_bits(0x3fc5_5555_5555_5555);
    const P_S1: f64 = f64::from_bits(0xbfd4_d612_03eb_6f7d);
    const P_S2: f64 = f64::from_bits(0x3fc9_c155_0e88_4455);
    const P_S3: f64 = f64::from_bits(0xbfa4_8228_b568_8f3b);
    const P_S4: f64 = f64::from_bits(0x3f49_efe0_7501_b288);
    const P_S5: f64 = f64::from_bits(0x3f02_3de1_0dfd_f709);
    const Q_S1: f64 = f64::from_bits(0xc003_3a27_1c8a_2d4b);
    const Q_S2: f64 = f64::from_bits(0x4000_2ae5_9c59_8ac8);
    const Q_S3: f64 = f64::from_bits(0xbfe6_066c_1b8d_0159);
    const Q_S4: f64 = f64::from_bits(0x3fb3_b8c5_b12e_9282);
    // The constants as bit patterns, as the source gives them in its comments.
    let r = |z: f64| {
        let p = z * (P_S0 + z * (P_S1 + z * (P_S2 + z * (P_S3 + z * (P_S4 + z * P_S5)))));
        let q = 1.0 + z * (Q_S1 + z * (Q_S2 + z * (Q_S3 + z * Q_S4)));
        p / q
    };
    if s < 0.5 {
        if s < f64::from_bits(0x3e50_0000_0000_0000) {
            return s;
        }
        return s + s * r(s * s);
    }
    let z = (1.0 - s) * 0.5;
    let sq = z.sqrt();
    let rz = r(z);
    if s >= f64::from_bits(0x3fef_3333_0000_0000) {
        PIO2_HI - (2.0 * (sq + sq * rz) - PIO2_LO)
    } else {
        let f = f64::from_bits(sq.to_bits() & 0xffff_ffff_0000_0000);
        let c = (z - f * f) / (sq + f);
        0.5 * PIO2_HI - (2.0 * sq * rz - (PIO2_LO - 2.0 * c) - (0.5 * PIO2_HI - 2.0 * f))
    }
}

/// Area of a circular segment of depth `h` in a circle of diameter `d`, clamped to `[0, d]`.
///
/// Uses `θ = 4 asin(√(h/d))` ([`asin_unit`]; equal to `2 acos(1 − 2h/d)`, but accurate for small `h`) and a
/// series for `θ − sin θ` when `θ` is small, to avoid cancellation.
#[must_use]
pub fn circle_area(d: f64, h: f64) -> f64 {
    circle_area_width(d, h).0
}

/// The flow area and free-surface width of a circle of diameter `d` at depth `h`, m² and m:
/// `A = d² (θ − sin θ) / 8` with `θ = 4 asin √(h/d)`, and `T = 2 √(h (d − h))`; zero width when
/// dry or full. With `s = √(h/d)` and `c = √((d − h)/d)`, `sin θ = 4 s c (1 − 2 s²)` and
/// `T = 2 d s c`, so one `asin` and two square roots give both.
#[must_use]
pub fn circle_area_width(d: f64, h: f64) -> (f64, f64) {
    if h <= 0.0 {
        return (0.0, 0.0);
    }
    if h >= d {
        return (0.25 * PI * d * d, 0.0);
    }
    let x = h / d;
    let s = x.sqrt();
    // From `d − h`, exact near the crown, rather than `1 − x`.
    let c = ((d - h) / d).sqrt();
    let theta = 4.0 * asin_unit(s);
    let t_minus_sin = if theta < 0.05 {
        // θ − sin θ = θ³/6 − θ⁵/120 + θ⁷/5040 − θ⁹/362880 + …; for θ < 0.05 the next term is
        // below 1e-17 of the sum.
        let t2 = theta * theta;
        theta * t2 * (1.0 / 6.0 - t2 * (1.0 / 120.0 - t2 * (1.0 / 5040.0 - t2 / 362_880.0)))
    } else {
        theta - 4.0 * s * c * (1.0 - 2.0 * x)
    };
    (d * d * t_minus_sin / 8.0, 2.0 * d * s * c)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `Pixels::level` inverts `Pixels::volume`, ties and a single pixel included.
    #[test]
    fn pixel_level_inverts_volume() {
        for px in [
            Pixels::new(&[(1.0, 4.0)]),
            Pixels::new(&[(1.0, 1.0), (0.2, 2.0), (1.0, 0.5), (3.0, 1.5), (-0.4, 1.0)]),
        ] {
            assert_eq!(px.level(0.0), px.bottom());
            for k in 1..400 {
                let eta = px.bottom() + 0.013 * f64::from(k);
                let back = px.level(px.volume(eta));
                assert!((back - eta).abs() < 1e-12, "{eta} -> {back}");
            }
        }
    }

    /// Spec 3.3: `N` barrels are `N` times one barrel's area, perimeter, width, pressure area
    /// and volume, so the hydraulic radius is one barrel's.
    #[test]
    fn barrels_are_copies_of_one_barrel() {
        for one in [
            Section::circular(0.9),
            Section::Trapezoid {
                bottom: 1.5,
                left: 0.0,
                right: 0.0,
                depth: 0.9,
                closed: true,
            },
        ] {
            let three = Section::Barrels {
                count: 3,
                one: Box::new(one.clone()),
            };
            assert!(three.is_valid());
            assert_eq!(three.barrel(), (&one, 3));
            assert!((three.depth() - one.depth()).abs() < 1e-15);
            let (vf1, vf3) = (one.volume_fn(10.0, 30.0), three.volume_fn(10.0, 10.0));
            for i in 0..=24 {
                let h = 1.2 * f64::from(i) / 20.0;
                assert!((three.area(h) - 3.0 * one.area(h)).abs() < 1e-12);
                assert!((three.perimeter(h) - 3.0 * one.perimeter(h)).abs() < 1e-12);
                assert!((three.top_width(h) - 3.0 * one.top_width(h)).abs() < 1e-12);
                assert!((three.mean_area(0.1, h) - 3.0 * one.mean_area(0.1, h)).abs() < 1e-12);
                assert!((vf3.volume(10.0 + h) - vf1.volume(10.0 + h)).abs() < 1e-9);
                assert!((vf3.slope(10.0 + h) - vf1.slope(10.0 + h)).abs() < 1e-9);
            }
        }
        let nested = Section::Barrels {
            count: 2,
            one: Box::new(Section::Barrels {
                count: 2,
                one: Box::new(Section::circular(1.0)),
            }),
        };
        assert!(!nested.is_valid());
    }

    /// The algebraic `sin θ` and width agree with `θ − sin θ` and `2 √(h (d − h))`, and the
    /// one-rule mean area with the adaptive quadrature, to rounding.
    #[test]
    fn circle_shortcuts_agree_with_direct_forms() {
        let d = 0.9;
        for i in 1..20_000 {
            let h = d * f64::from(i) / 20_000.0;
            let (a, t) = circle_area_width(d, h);
            let theta = 4.0 * (h / d).sqrt().asin();
            if theta >= 0.05 {
                let direct = d * d * (theta - theta.sin()) / 8.0;
                assert!((a - direct).abs() <= 1e-12 * direct, "area at {h}");
            }
            assert!(
                (t - 2.0 * (h * (d - h)).sqrt()).abs() <= 1e-15,
                "width at {h}"
            );
        }
        let s = Section::circular(d);
        for i in 1..200 {
            let lo = d * f64::from(i) / 200.0 * 0.9;
            let hi = lo + 2e-4 * d;
            let tol = 1e-12 * s.area(d) * (hi - lo);
            let adaptive = adaptive_gauss8(&|h| s.area(h), lo, hi, tol, 40) / (hi - lo);
            assert!(
                (s.mean_area(lo, hi) - adaptive).abs() <= 1e-13 * s.area(d),
                "at {lo}"
            );
        }
    }

    /// The ported `asin` is within 1 ulp of the platform's on `[0, 1)`, dense near both ends.
    /// Against 200-bit references (mpmath, 299,581 points) its largest error is 0.81 ulp
    /// (`docs/results/circle-asin.md`).
    #[test]
    fn asin_unit_matches_the_platform() {
        let mut worst: f64 = 0.0;
        let mut check = |s: f64| {
            let (a, b) = (asin_unit(s), s.asin());
            worst = worst.max((a - b).abs() / b.abs().max(f64::MIN_POSITIVE) / f64::EPSILON);
        };
        for i in 0..200_000 {
            let u = f64::from(i) / 200_000.0;
            check(u);
            check(u.powi(8));
            check(1.0 - u.powi(8).max(f64::EPSILON));
        }
        // Relative difference in units of ε: 1 ulp is at most 1 ε of the value.
        assert!(worst <= 2.0, "worst {worst} ε");
    }

    /// The half-full shortcut is `circle_area` at half depth, bit for bit.
    #[test]
    fn circle_half_area_is_bit_identical() {
        let mut d = 1e-3;
        while d < 20.0 {
            assert_eq!(
                circle_half_area(d).to_bits(),
                circle_area(d, 0.5 * d).to_bits(),
                "d = {d}"
            );
            d *= 1.000_37;
        }
    }

    #[test]
    fn circle_area_known_values() {
        let d = 1.3;
        assert!((circle_area(d, d / 2.0) - PI * d * d / 8.0).abs() < 1e-15);
        assert!((circle_area(d, d) - PI * d * d / 4.0).abs() < 1e-15);
        // y = d/4: θ = 2π/3, A = d² (2π/3 − √3/2) / 8.
        let expect = d * d * (2.0 * PI / 3.0 - 3f64.sqrt() / 2.0) / 8.0;
        assert!((circle_area(d, d / 4.0) - expect).abs() < 1e-14);
        assert_eq!(circle_area(d, -1.0), 0.0);
    }

    #[test]
    fn circle_area_series_matches_direct_at_switch() {
        // Just below θ = 0.05 the series is used; the direct formula, evaluated at the same θ,
        // loses about 2400 ulps to cancellation there, so agreement to 1e-11 is the check.
        let d = 1.0;
        let h = d * (0.049_999 / 4.0_f64).sin().powi(2);
        let theta = 4.0 * (h / d).sqrt().asin();
        assert!(theta < 0.05);
        let direct = d * d * (theta - theta.sin()) / 8.0;
        assert!((circle_area(d, h) - direct).abs() < 1e-11 * direct);
    }

    #[test]
    fn circle_perimeter_known_values() {
        let d = 0.8;
        assert!((circle_perimeter(d, d / 2.0) - PI * d / 2.0).abs() < 1e-15);
        assert!((circle_perimeter(d, d) - PI * d).abs() < 1e-15);
        assert!((circle_perimeter(d, d / 4.0) - d * PI / 3.0).abs() < 1e-15);
        assert_eq!(circle_perimeter(d, 0.0), 0.0);
    }

    #[test]
    fn pixel_volume_exact() {
        let v = Pixels::new(&[(1.0, 2.0), (0.0, 1.0), (2.0, 4.0)]);
        assert_eq!(v.bottom(), 0.0);
        assert_eq!(v.volume(-1.0), 0.0);
        assert_eq!(v.volume(0.5), 0.5);
        assert_eq!(v.volume(1.5), 1.5 + 1.0);
        assert_eq!(v.slope(1.0), 3.0);
        assert_eq!(v.slope(0.999), 1.0);
        assert_eq!(v.slope(-0.1), 0.0);
    }
}

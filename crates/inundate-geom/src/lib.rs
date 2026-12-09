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

/// A volume function with its convex split `V = P − Q`.
#[derive(Debug, Clone, PartialEq)]
pub enum VolumeFn {
    /// Vertical-walled storage: `V = area · max(0, η − invert)`. `Q = 0`.
    Prismatic(Prismatic),
    /// Subgrid terrain: `V = Σ a_k · max(0, η − z_k)` over pixels. `Q = 0`.
    Pixels(Pixels),
    /// A closed circular conduit segment. Not convex; `Q ≠ 0` above half full.
    Circular(Circular),
    /// The sum of several volume functions, for example a manhole shaft plus the pipe ends.
    Sum(Vec<VolumeFn>),
}

impl VolumeFn {
    /// The lowest level at which the volume can hold water. Below it `V = P = Q = 0`.
    #[must_use]
    pub fn bottom(&self) -> f64 {
        match self {
            Self::Prismatic(s) => s.invert,
            Self::Pixels(s) => s.bottom(),
            Self::Circular(s) => s.invert,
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
            Self::Sum(v) => v.iter().map(|f| f.p(eta)).sum(),
        }
    }

    /// `Q(η)`, the convex non-decreasing part that is subtracted.
    #[must_use]
    pub fn q(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(_) | Self::Pixels(_) => 0.0,
            Self::Circular(s) => s.q(eta),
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
            Self::Sum(v) => v.iter().map(|f| f.p_slope(eta)).sum(),
        }
    }

    /// `q(η) = Q'(η)`, right derivative.
    #[must_use]
    pub fn q_slope(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(_) | Self::Pixels(_) => 0.0,
            Self::Circular(s) => s.q_slope(eta),
            Self::Sum(v) => v.iter().map(|f| f.q_slope(eta)).sum(),
        }
    }

    /// `V(η)`, evaluated directly (not as `P − Q`) where a direct formula exists.
    #[must_use]
    pub fn volume(&self, eta: f64) -> f64 {
        match self {
            Self::Prismatic(s) => s.volume(eta),
            Self::Pixels(s) => s.volume(eta),
            Self::Circular(s) => s.volume(eta),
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
            Self::Sum(v) => v.iter().map(|f| f.slope(eta)).sum(),
        }
    }

    /// Whether `Q ≡ 0`, so the volume function is convex and the outer iteration is not needed.
    #[must_use]
    pub fn is_convex(&self) -> bool {
        match self {
            Self::Prismatic(_) | Self::Pixels(_) => true,
            Self::Circular(_) => false,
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
#[derive(Debug, Clone, PartialEq)]
pub struct Pixels {
    z: Vec<f64>,
    /// `cum_a[k] = a_0 + … + a_{k−1}` over pixels sorted by level.
    cum_a: Vec<f64>,
    /// `cum_az[k] = a_0 z_0 + … + a_{k−1} z_{k−1}`.
    cum_az: Vec<f64>,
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
            cum_a,
            cum_az,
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
            self.length * (circle_area(self.d, half) + self.d * (h - half))
        }
    }

    fn q(&self, eta: f64) -> f64 {
        let h = eta - self.invert;
        let half = 0.5 * self.d;
        if h <= half {
            0.0
        } else {
            let lin = circle_area(self.d, half) + self.d * (h - half);
            // Non-negative in exact arithmetic (the tangent line lies above the concave half).
            (self.length * (lin - circle_area(self.d, h))).max(0.0)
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

/// Wetted perimeter of a circular segment of depth `h` in a circle of diameter `d`:
/// `d θ / 2 = 2 d asin(√(h/d))`, clamped to `[0, π d]`.
#[must_use]
pub fn circle_perimeter(d: f64, h: f64) -> f64 {
    if h <= 0.0 {
        0.0
    } else if h >= d {
        PI * d
    } else {
        2.0 * d * (h / d).sqrt().asin()
    }
}

/// Area of a circular segment of depth `h` in a circle of diameter `d`, clamped to `[0, d]`.
///
/// Uses `θ = 4 asin(√(h/d))` (equal to `2 acos(1 − 2h/d)`, but accurate for small `h`) and a
/// series for `θ − sin θ` when `θ` is small, to avoid cancellation.
#[must_use]
pub fn circle_area(d: f64, h: f64) -> f64 {
    if h <= 0.0 {
        return 0.0;
    }
    if h >= d {
        return 0.25 * PI * d * d;
    }
    let theta = 4.0 * (h / d).sqrt().asin();
    let t_minus_sin = if theta < 0.05 {
        // θ − sin θ = θ³/6 − θ⁵/120 + θ⁷/5040 − θ⁹/362880 + …; for θ < 0.05 the next term is
        // below 1e-17 of the sum.
        let t2 = theta * theta;
        theta * t2 * (1.0 / 6.0 - t2 * (1.0 / 120.0 - t2 * (1.0 / 5040.0 - t2 / 362_880.0)))
    } else {
        theta - theta.sin()
    };
    d * d * t_minus_sin / 8.0
}

#[cfg(test)]
mod tests {
    use super::*;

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

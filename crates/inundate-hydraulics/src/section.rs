//! Uniform-flow and critical depths of a circular conduit, for outfall boundary conditions.

use inundate_geom::{circle_area, circle_perimeter};

/// Manning flow `A R^(2/3) S^(1/2) / n` at depth `h` in a circular conduit of diameter `d`.
#[must_use]
pub fn manning_flow(d: f64, n: f64, slope: f64, h: f64) -> f64 {
    let a = circle_area(d, h);
    if a <= 0.0 || slope <= 0.0 {
        return 0.0;
    }
    a * (a / circle_perimeter(d, h)).powf(2.0 / 3.0) * slope.sqrt() / n
}

/// Normal depth for flow `q` (m³/s) by bisection to `1e-13 d`, in `[0, 0.9381 d]`: the range in
/// which the Manning flow increases (it peaks near `0.938 d`). Returns `0` for `q ≤ 0`, and the
/// top of that range when `q` exceeds the open-channel capacity. Returns `d` for a flat or
/// adverse slope, where no normal depth exists (the outfall is then held at the crown).
#[must_use]
pub fn normal_depth(d: f64, n: f64, slope: f64, q: f64) -> f64 {
    if q <= 0.0 {
        return 0.0;
    }
    if slope <= 0.0 {
        return d;
    }
    let (mut lo, mut hi) = (0.0, 0.9381 * d);
    if manning_flow(d, n, slope, hi) <= q {
        return hi;
    }
    while hi - lo > 1e-13 * d {
        let mid = 0.5 * (lo + hi);
        if manning_flow(d, n, slope, mid) < q {
            lo = mid
        } else {
            hi = mid
        }
    }
    0.5 * (lo + hi)
}

/// Critical depth for flow `q` (Froude number 1: `q² T = g A³`) by bisection to `1e-13 d`.
/// Returns `0` for `q ≤ 0`.
#[must_use]
pub fn critical_depth(d: f64, q: f64, g: f64) -> f64 {
    if q <= 0.0 {
        return 0.0;
    }
    let froude_sq_minus_one = |h: f64| {
        let a = circle_area(d, h);
        let t = 2.0 * (h * (d - h)).max(0.0).sqrt();
        q * q * t / (g * a * a * a) - 1.0
    };
    let (mut lo, mut hi) = (1e-12 * d, (1.0 - 1e-12) * d);
    if froude_sq_minus_one(hi) > 0.0 {
        return hi;
    }
    while hi - lo > 1e-13 * d {
        let mid = 0.5 * (lo + hi);
        if froude_sq_minus_one(mid) > 0.0 {
            lo = mid
        } else {
            hi = mid
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn benchmark_normal_depths() {
        // Benchmark1D2D A1D-001 reference (drainage.py): 0.252670, 0.480043, 0.764989 m.
        for (q, y) in [(0.15, 0.252_670), (0.5, 0.480_043), (1.0, 0.764_989)] {
            assert!((normal_depth(1.0, 0.013, 0.002, q) - y).abs() < 1e-6);
        }
    }

    #[test]
    fn critical_depth_satisfies_froude_one() {
        let (d, q, g) = (1.2, 0.6, 9.806_65);
        let h = critical_depth(d, q, g);
        let a = circle_area(d, h);
        let t = 2.0 * (h * (d - h)).sqrt();
        assert!((q * q * t / (g * a.powi(3)) - 1.0).abs() < 1e-9);
        // A1D-005's README: normal depth 0.59 m, critical depth lower.
        assert!(h < normal_depth(d, 0.013, 0.001, q));
    }
}

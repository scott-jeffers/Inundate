//! Uniform-flow and critical depths of a conduit section, for outfall boundary conditions.

use inundate_geom::Section;

/// Manning flow `A R^(2/3) S^(1/2) / n` at depth `h`.
#[must_use]
pub fn manning_flow(section: &Section, n: f64, slope: f64, h: f64) -> f64 {
    let a = section.area(h);
    if a <= 0.0 || slope <= 0.0 {
        return 0.0;
    }
    a * (a / section.perimeter(h)).powf(2.0 / 3.0) * slope.sqrt() / n
}

/// Top of the depth range over which the Manning flow increases: `0.9381 d` for a circle
/// (the flow peaks near there), just below full for a trapezoid (it widens to the top). For
/// any other shape, the first depth of greatest section factor `A R^(2/3)` on a grid of 2000
/// depths below full, or just below full if that is greatest.
fn rising_limit(section: &Section) -> f64 {
    match *section {
        Section::Circular { d } => 0.9381 * d,
        Section::Trapezoid { depth, .. } => (1.0 - 1e-12) * depth,
        Section::Shaped(ref s) => {
            let d = s.depth();
            let factor = |h: f64| {
                let a = s.area(h);
                a * (a / s.perimeter(h)).powf(2.0 / 3.0)
            };
            let top = (1.0 - 1e-12) * d;
            let mut best = (top, factor(top));
            for i in 1..2000 {
                let h = d * f64::from(i) / 2000.0;
                let f = factor(h);
                if f > best.1 {
                    best = (h, f);
                }
            }
            best.0
        }
    }
}

/// Normal depth for flow `q` (m³/s) by bisection to `1e-13` of the full depth, over the range
/// in which the Manning flow increases. Returns `0` for `q ≤ 0`, and the top of that range when
/// `q` exceeds the open-channel capacity. Returns the full depth for a flat or adverse slope,
/// where no normal depth exists (the outfall is then held at the crown).
#[must_use]
pub fn normal_depth(section: &Section, n: f64, slope: f64, q: f64) -> f64 {
    let d = section.depth();
    if q <= 0.0 {
        return 0.0;
    }
    if slope <= 0.0 {
        return d;
    }
    let (mut lo, mut hi) = (0.0, rising_limit(section));
    if manning_flow(section, n, slope, hi) <= q {
        return hi;
    }
    while hi - lo > 1e-13 * d {
        let mid = 0.5 * (lo + hi);
        if manning_flow(section, n, slope, mid) < q {
            lo = mid
        } else {
            hi = mid
        }
    }
    0.5 * (lo + hi)
}

/// Critical depth for flow `q` (Froude number 1: `q² T = g A³`) by bisection to `1e-13` of
/// the full depth. Returns `0` for `q ≤ 0`.
#[must_use]
pub fn critical_depth(section: &Section, q: f64, g: f64) -> f64 {
    let d = section.depth();
    if q <= 0.0 {
        return 0.0;
    }
    let froude_sq_minus_one = |h: f64| {
        let a = section.area(h);
        let t = section.top_width(h);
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
            assert!((normal_depth(&Section::circular(1.0), 0.013, 0.002, q) - y).abs() < 1e-6);
        }
    }

    #[test]
    fn critical_depth_satisfies_froude_one() {
        let (d, q, g) = (1.2, 0.6, 9.806_65);
        let h = critical_depth(&Section::circular(d), q, g);
        let a = inundate_geom::circle_area(d, h);
        let t = 2.0 * (h * (d - h)).sqrt();
        assert!((q * q * t / (g * a.powi(3)) - 1.0).abs() < 1e-9);
        // A1D-005's README: normal depth 0.59 m, critical depth lower.
        assert!(h < normal_depth(&Section::circular(d), 0.013, 0.001, q));
    }
}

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
        // The section factor of `count` barrels is `count` times one barrel's.
        Section::Barrels { ref one, .. } => rising_limit(one),
        // Found once per shape and kept: the scan costs 2000 section evaluations.
        Section::Shaped(ref s) => s.section_factor_peak(),
    }
}

/// Normal depth for flow `q` (m³/s), to `5e-14` of the depth itself (Brent's method in
/// `u = ln h`, as for [`critical_depth`]), over the range in which the Manning flow increases.
/// Flows too small to lift it above `1e-12` of the full depth return that depth. Returns `0` for `q ≤ 0`, and the top of that range when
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
    let hi = rising_limit(section);
    let f_hi = manning_flow(section, n, slope, hi);
    if f_hi <= q {
        return hi;
    }
    let lo = 1e-12 * d;
    if manning_flow(section, n, slope, lo) >= q {
        return lo;
    }
    // In `u = ln h` the log of the Manning flow is close to linear near the invert, as for
    // critical depth, so Brent's interpolation needs far fewer evaluations than bisection.
    let excess = |u: f64| {
        let f = manning_flow(section, n, slope, u.exp());
        (f.ln() - q.ln()).clamp(-1e300, 1e300)
    };
    let (u_lo, u_hi) = (lo.ln(), hi.ln());
    brent_root(excess, u_lo, u_hi, excess(u_lo), f_hi.ln() - q.ln(), 5e-14).exp()
}

/// Critical depth for flow `q` (Froude number 1: `q² T = g A³`), to `5e-14` of the depth
/// itself. Returns `0` for `q ≤ 0`, and just below the crown if the flow is supercritical
/// there.
///
/// The root lies between just above the invert and just below the crown, as for bisection.
/// It is found by Brent's method (Brent 1973, *Algorithms for Minimization without
/// Derivatives*, ch. 4) on `ln(q² T) − ln(g A³)` in `u = ln h`. Near the invert `A³` and `T`
/// are close to powers of `h`, so in these variables the function is close to linear, and
/// Brent's interpolation needs about 11 evaluations of the section where bisection to the
/// same accuracy needed 45 (`docs/results/step-overhead.md`).
///
/// Circles (and barrels of circles) instead use `circle_critical_depth`, Newton's method on
/// the circle's closed forms (spec 3.3, `docs/results/drexel-circle-geometry.md`).
#[must_use]
pub fn critical_depth(section: &Section, q: f64, g: f64) -> f64 {
    let d = section.depth();
    if q <= 0.0 {
        return 0.0;
    }
    match *section {
        Section::Circular { d } => return circle_critical_depth(d, q, g),
        // `count` barrels pass `q / count` each: `(q/n)² T₁ = g A₁³`.
        Section::Barrels { count, ref one } => {
            if let Section::Circular { d } = **one {
                return circle_critical_depth(d, q / f64::from(count), g);
            }
        }
        _ => {}
    }
    let (lo, hi) = (1e-12 * d, (1.0 - 1e-12) * d);
    let excess = |u: f64| {
        let h = u.exp();
        let a = section.area(h);
        // A zero width or area gives an infinite log, which Brent's method cannot interpolate:
        // a large finite value of the same sign makes it bisect there.
        ((q * q * section.top_width(h)).ln() - (g * a * a * a).ln()).clamp(-1e300, 1e300)
    };
    let (u_lo, u_hi) = (lo.ln(), hi.ln());
    let f_hi = excess(u_hi);
    if f_hi > 0.0 {
        return hi;
    }
    let f_lo = excess(u_lo);
    if f_lo.is_nan() || f_lo <= 0.0 {
        return lo;
    }
    brent_root(excess, u_lo, u_hi, f_lo, f_hi, 5e-14).exp()
}

/// Critical depth in a circle of diameter `d`, as [`critical_depth`] defines it, by Newton's
/// method on `φ(h) = ln(q² T) − ln(g A³)` safeguarded by a bracket.
///
/// `φ' = T'/T − 3 T/A`, with `T = 2 w`, `w = √(h (d − h))` and `T' = (d − 2 h) / w`. `φ` is
/// nearly linear in `h` where `F = q² T − g A³` is not (`A³` grows as `h^{4.5}` near the
/// invert), so Newton converges from the first guess in about four evaluations of the circle,
/// where Newton on `F` took about twelve (`docs/results/bellinge-small.md`). The first guess is
/// Straub's (1978) fit `h = 1.01 d^{−0.26} (q²/g)^{1/4}`, in any consistent units, clamped into
/// the bracket. `φ > 0` below the root and `φ < 0` above it; a Newton step that leaves the
/// bracket known so far is replaced by its geometric midpoint, as the root may lie decades below
/// the crown. It stops when a step moves `h` by less than `1e-13` of itself, so the error is of
/// the order of that step squared: rounding. The bracket's ends, `10⁻¹² d` and `(1 − 10⁻¹²) d`,
/// are evaluated only when the iteration reaches them: a root outside them gives that end, as
/// before, and a root inside never reads them.
fn circle_critical_depth(d: f64, q: f64, g: f64) -> f64 {
    let (lo, hi) = (1e-12 * d, (1.0 - 1e-12) * d);
    let q2 = q * q;
    let ln_q2_g = q2.ln() - g.ln();
    // `(φ, φ')`; `φ` as `F`'s sign: NaN or infinite only at the bracket's ends.
    let phi = |h: f64| {
        let (a, t) = inundate_geom::circle_area_width(d, h);
        let dt = (d - 2.0 * h) / (0.5 * t);
        (ln_q2_g + t.ln() - 3.0 * a.ln(), dt / t - 3.0 * t / a)
    };
    // `F`'s sign at an end of the bracket, exactly as `F = q² T − g A³` gives it.
    let f_at = |h: f64| {
        let (a, t) = inundate_geom::circle_area_width(d, h);
        q2 * t - g * a * a * a
    };
    let (mut a, mut b) = (lo, hi);
    let mut h = (1.01 * d.powf(-0.26) * (q2 / g).sqrt().sqrt()).clamp(lo, hi);
    for _ in 0..100 {
        let (fv, dfv) = phi(h);
        if fv == 0.0 {
            return h;
        }
        if fv > 0.0 {
            a = h;
        } else {
            b = h;
        }
        let next = h - fv / dfv;
        if next > a && next < b {
            if (next - h).abs() <= 1e-13 * h {
                return next;
            }
            h = next;
            continue;
        }
        // The step left the bracket: past an end that is still the bracket's, the root may lie
        // outside it.
        if b == hi && next >= hi && f_at(hi) > 0.0 {
            return hi;
        }
        if a == lo && next <= lo {
            let f_lo = f_at(lo);
            if f_lo.is_nan() || f_lo <= 0.0 {
                return lo;
            }
        }
        if b - a <= 4.0 * f64::EPSILON * a {
            return h;
        }
        h = (a * b).sqrt();
    }
    h
}

/// A root of `f` in `[a, b]`, where `f(a)` and `f(b)` have opposite signs, to within `tol`
/// (plus rounding), by Brent's method: inverse quadratic interpolation or the secant where they
/// step well inside the bracket, bisection otherwise, so it never takes more steps than about
/// the square of bisection's count and usually far fewer.
pub(crate) fn brent_root(
    f: impl Fn(f64) -> f64,
    a: f64,
    b: f64,
    fa: f64,
    fb: f64,
    tol: f64,
) -> f64 {
    let (mut a, mut b, mut fa, mut fb) = (a, b, fa, fb);
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    for _ in 0..200 {
        if (fb > 0.0) == (fc > 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let t = 2.0 * f64::EPSILON * b.abs() + tol;
        let m = 0.5 * (c - b);
        if m.abs() <= t || fb == 0.0 {
            return b;
        }
        if e.abs() < t || fa.abs() <= fb.abs() {
            d = m;
            e = m;
        } else {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {
                let qa = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * m * qa * (qa - r) - (b - a) * (r - 1.0));
                q = (qa - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * m * q - (t * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        }
        a = b;
        fa = fb;
        b += if d.abs() > t { d } else { t.copysign(m) };
        fb = f(b);
    }
    b
}

/// The most a section can pass at specific energy `e` above its invert, and its slope:
/// `Q_c(e) = max_y A(y) √(2 g (e − y))`, reached at critical depth, and `dQ_c/de = g A_c / u_c`
/// (spec 3.1, entrance energy). Above full depth the area is full, so at energies past the
/// crown the maximum may lie at the crown, where the entrance runs just full; the slope holds
/// there too, the depth being fixed. `None` when `e ≤ 0`. The maximum is found by a scan of 64
/// depths up to the lesser of `e` and full depth, and a golden-section search around the best,
/// so a compound section's larger peak is found.
#[must_use]
pub fn entrance_capacity(section: &Section, e: f64, g: f64) -> Option<(f64, f64)> {
    if e.is_nan() || e <= 0.0 {
        return None;
    }
    let top = e.min(section.depth());
    // A² (e − y) is maximal where Q is.
    let f = |y: f64| {
        let a = section.area(y);
        a * a * (e - y)
    };
    const SCAN: usize = 64;
    let step = top / SCAN as f64;
    let mut best = 1;
    let mut f_best = f(step);
    for i in 2..=SCAN {
        let fy = f(step * i as f64);
        if fy > f_best {
            (best, f_best) = (i, fy);
        }
    }
    let (mut lo, mut hi) = (
        step * (best - 1) as f64,
        (step * (best + 1) as f64).min(top),
    );
    let r = 0.5 * (5f64.sqrt() - 1.0);
    let (mut x1, mut x2) = (hi - r * (hi - lo), lo + r * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..80 {
        if f1 < f2 {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + r * (hi - lo);
            f2 = f(x2);
        } else {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - r * (hi - lo);
            f1 = f(x1);
        }
    }
    let y = 0.5 * (lo + hi);
    let a = section.area(y);
    let u = (2.0 * g * (e - y)).sqrt();
    if a <= 0.0 || u <= 0.0 {
        return None;
    }
    Some((a * u, g * a / u))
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

    /// The bisection that `critical_depth` replaced, to `1e-13` of the full depth.
    fn critical_depth_by_bisection(section: &Section, q: f64, g: f64) -> f64 {
        let d = section.depth();
        let froude_sq_minus_one = |h: f64| {
            let a = section.area(h);
            q * q * section.top_width(h) / (g * a * a * a) - 1.0
        };
        let (mut lo, mut hi) = (1e-12 * d, (1.0 - 1e-12) * d);
        if froude_sq_minus_one(hi) > 0.0 {
            return hi;
        }
        while hi - lo > 1e-13 * d {
            let mid = 0.5 * (lo + hi);
            if froude_sq_minus_one(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Normal depth by Brent's method agrees with the bisection it replaced (to `1e-13` of the
    /// full depth) over flows from 1e-7 to 30 m³/s in circles, trapezoids and shaped sections.
    #[test]
    fn normal_depth_agrees_with_bisection() {
        let by_bisection = |section: &Section, n: f64, slope: f64, q: f64| {
            let (mut lo, mut hi) = (0.0, rising_limit(section));
            if manning_flow(section, n, slope, hi) <= q {
                return hi;
            }
            while hi - lo > 1e-14 * section.depth() {
                let mid = 0.5 * (lo + hi);
                if manning_flow(section, n, slope, mid) < q {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let mut rng = inundate_testkit::Rng::new(43);
        for _ in 0..3000 {
            let section = match rng.index(3) {
                0 => Section::circular(rng.range(0.1, 3.0)),
                1 => Section::Trapezoid {
                    bottom: rng.range(0.1, 5.0),
                    left: rng.range(0.0, 3.0),
                    right: rng.range(0.0, 3.0),
                    depth: rng.range(0.2, 4.0),
                    closed: rng.index(2) == 0,
                },
                _ => Section::Shaped(
                    inundate_geom::Shape::parabolic(rng.range(0.3, 3.0), rng.range(0.5, 6.0))
                        .expect("parabola"),
                ),
            };
            let (n, slope) = (rng.range(0.01, 0.05), 10f64.powf(rng.range(-4.0, -1.0)));
            let q = 10f64.powf(rng.range(-7.0, 1.5));
            let (a, b) = (
                normal_depth(&section, n, slope, q),
                by_bisection(&section, n, slope, q),
            );
            assert!(
                (a - b).abs() <= 1e-13 * section.depth(),
                "{section:?}, n {n}, slope {slope}, q {q}: {a} against {b}"
            );
        }
    }

    /// Brent's method finds the root bisection found, to within bisection's own tolerance,
    /// over flows from 1e-7 to 30 m³/s in circles and trapezoids.
    #[test]
    fn critical_depth_agrees_with_bisection() {
        let g = 9.806_65;
        let mut rng = inundate_testkit::Rng::new(41);
        for _ in 0..3000 {
            let section = if rng.index(2) == 0 {
                Section::circular(rng.range(0.1, 3.0))
            } else {
                Section::Trapezoid {
                    bottom: rng.range(0.1, 5.0),
                    left: rng.range(0.0, 3.0),
                    right: rng.range(0.0, 3.0),
                    depth: rng.range(0.2, 4.0),
                    closed: rng.index(2) == 0,
                }
            };
            let q = 10f64.powf(rng.range(-7.0, 1.5));
            let (a, b) = (
                critical_depth(&section, q, g),
                critical_depth_by_bisection(&section, q, g),
            );
            assert!(
                (a - b).abs() <= 1e-13 * section.depth(),
                "{section:?}, q {q}: {a} against {b}"
            );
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

    /// A rectangle's critical flow for specific energy `E` is `b √g (2E/3)^{3/2}`, with slope
    /// `(3/2) Q_c / E`; past a closed box's crown the entrance runs just full, and the
    /// capacity is the full area's `A √(2g(E − D))`.
    #[test]
    fn entrance_capacity_is_the_critical_flow() {
        let g = 9.80665;
        let (b, depth) = (2.0, 1.5);
        let open = Section::Trapezoid {
            bottom: b,
            left: 0.0,
            right: 0.0,
            depth,
            closed: false,
        };
        for e in [0.05, 0.4, 1.0, 1.4] {
            let (q, dq) = entrance_capacity(&open, e, g).expect("capacity");
            let exact = b * g.sqrt() * (2.0 * e / 3.0).powf(1.5);
            assert!((q - exact).abs() < 1e-9 * exact, "E {e}: {q} vs {exact}");
            assert!(
                (dq - 1.5 * exact / e).abs() < 1e-6 * dq,
                "E {e}: slope {dq}"
            );
        }
        let closed = Section::Trapezoid {
            bottom: b,
            left: 0.0,
            right: 0.0,
            depth,
            closed: true,
        };
        // Critical depth 2E/3 above the crown: E > 2.25 m.
        for e in [2.5, 4.0] {
            let (q, _) = entrance_capacity(&closed, e, g).expect("capacity");
            let exact = b * depth * (2.0 * g * (e - depth)).sqrt();
            assert!((q - exact).abs() < 1e-9 * exact, "E {e}: {q} vs {exact}");
        }
        assert!(entrance_capacity(&open, 0.0, g).is_none());
    }
}

//! Property tests for the volume functions: the hypotheses the nested Newton solver relies on
//! (design spec Section 5.2.1), checked on random instances.

use inundate_geom::{
    AreaCurve, Circular, Hinges, Pixels, Prismatic, Section, Shape, ShapeKind, StorageVolume,
    VolumeFn,
};
use inundate_testkit::Rng;

/// Random volume functions of every kind, including sums.
fn random_fn(rng: &mut Rng, depth: u32) -> VolumeFn {
    match rng.index(if depth == 0 { 7 } else { 8 }) {
        0 => VolumeFn::Prismatic(Prismatic::new(rng.range(-5.0, 5.0), rng.range(0.1, 50.0))),
        1 => {
            let n = 1 + rng.index(40);
            let px: Vec<(f64, f64)> = (0..n)
                .map(|_| (rng.range(-2.0, 3.0), rng.range(0.01, 4.0)))
                .collect();
            VolumeFn::Pixels(Pixels::new(&px))
        }
        2 => VolumeFn::Circular(Circular::new(
            rng.range(-3.0, 3.0),
            rng.range(0.1, 3.0),
            rng.range(1.0, 200.0),
        )),
        3 => {
            // Trapezoids, including rectangles (zero side slopes) and triangles (no bottom).
            let shape = rng.index(3);
            let bottom = if shape == 2 { 0.0 } else { rng.range(0.1, 5.0) };
            let (left, right) = if shape == 1 {
                (0.0, 0.0)
            } else {
                (rng.range(0.0, 3.0), rng.range(0.2, 3.0))
            };
            Section::Trapezoid {
                bottom,
                left,
                right,
                depth: rng.range(0.2, 4.0),
                closed: rng.index(2) == 0,
            }
            .volume_fn(rng.range(-3.0, 3.0), rng.range(1.0, 200.0))
        }
        4 => random_shape(rng).volume_fn(rng.range(-3.0, 3.0), rng.range(1.0, 200.0)),
        5 => VolumeFn::Storage(StorageVolume::new(
            rng.range(-3.0, 3.0),
            random_curve(rng),
            rng.range(0.5, 6.0),
        )),
        6 => {
            // Rising and flat segments, as a pump's rating of its inlet depth times Δt.
            let mut z = rng.range(-3.0, 3.0);
            let segs: Vec<(f64, f64)> = (0..1 + rng.index(8))
                .map(|_| {
                    let seg = (
                        z,
                        if rng.unit() < 0.3 {
                            0.0
                        } else {
                            rng.range(0.0, 500.0)
                        },
                    );
                    z += rng.range(1e-3, 2.0);
                    seg
                })
                .collect();
            let h = Hinges::new(&segs);
            // Scaled hinges (a culvert's rating times the step) must keep the hypotheses too.
            VolumeFn::Hinges(if rng.unit() < 0.5 {
                h.scaled(rng.range(0.01, 100.0))
            } else {
                h
            })
        }
        _ => VolumeFn::Sum(
            (0..2 + rng.index(3))
                .map(|_| random_fn(rng, depth - 1))
                .collect(),
        ),
    }
}

/// A random EPA SWMM shape of every kind (design spec 3.3).
fn random_shape(rng: &mut Rng) -> Shape {
    let h = rng.range(0.2, 4.0);
    let w = rng.range(0.2, 5.0);
    let kinds = [
        ShapeKind::Egg,
        ShapeKind::Horseshoe,
        ShapeKind::Gothic,
        ShapeKind::Catenary,
        ShapeKind::SemiElliptical,
        ShapeKind::BasketHandle,
        ShapeKind::SemiCircular,
    ];
    let s = match rng.index(14) {
        12 => {
            // CUSTOM: a random width polyline in relative depth, widening and narrowing,
            // possibly starting above the invert or ending below the crown.
            let n = 2 + rng.index(11);
            let mut y = if rng.unit() < 0.3 {
                rng.range(0.0, 0.5)
            } else {
                0.0
            };
            let mut pts = Vec::with_capacity(n);
            for _ in 0..n {
                pts.push((y, rng.range(0.0, 2.0)));
                y += rng.range(0.01, 0.4);
            }
            pts[1].1 = pts[1].1.max(0.1); // some area
            Shape::custom(h, &pts)
        }
        0 => Shape::rect_triangular(h, w, rng.range(0.01, 1.0) * h),
        1 => Shape::rect_round(h.max(w), w, rng.range(0.5, 3.0) * w),
        2 => Shape::mod_basket(h.max(w), w, rng.range(0.5, 3.0) * w),
        3 => Shape::filled_circular(h, rng.range(0.0, 0.95) * h),
        4 => Shape::parabolic(h, w),
        5 => Shape::power(h, w, rng.range(0.1, 10.0)),
        6 => Shape::ellipse_or_arch(ShapeKind::HorizEllipse, h, w),
        7 => Shape::ellipse_or_arch(ShapeKind::VertEllipse, h, w),
        8 => Shape::ellipse_or_arch(ShapeKind::Arch, h, w),
        9 => Shape::standard_size(ShapeKind::Arch, 1 + rng.index(102)),
        10 => Shape::standard_size(ShapeKind::HorizEllipse, 1 + rng.index(23)),
        _ => Shape::tabulated(kinds[rng.index(kinds.len())], h),
    };
    s.expect("valid random shape")
}

/// A random storage area curve of every kind (design spec 6.1), including tables that
/// narrow with depth and whose extended last segment reaches zero area.
fn random_curve(rng: &mut Rng) -> AreaCurve {
    match rng.index(3) {
        0 => {
            let n = 1 + rng.index(8);
            let mut d = if rng.index(2) == 0 {
                0.0
            } else {
                rng.range(0.05, 1.0)
            };
            let pts = (0..n)
                .map(|_| {
                    let p = (d, rng.range(0.5, 500.0));
                    d += rng.range(0.05, 1.5);
                    p
                })
                .collect();
            AreaCurve::Table(pts)
        }
        1 => AreaCurve::Power {
            a0: rng.range(0.0, 100.0),
            a1: rng.range(0.1, 100.0),
            a2: rng.range(0.0, 3.0),
        },
        _ => AreaCurve::Quadratic {
            a0: rng.range(0.1, 100.0),
            a1: rng.range(0.0, 50.0),
            a2: rng.range(0.0, 20.0),
        },
    }
}

/// Sample levels spanning below the bottom to well above any crown, plus the breakpoints.
fn levels(f: &VolumeFn, rng: &mut Rng) -> Vec<f64> {
    let b = f.bottom();
    let mut v: Vec<f64> = (0..400).map(|_| rng.range(b - 2.0, b + 8.0)).collect();
    v.push(b);
    v.sort_by(f64::total_cmp);
    v
}

#[test]
fn split_reproduces_volume() {
    let mut rng = Rng::new(1);
    for _ in 0..500 {
        let f = random_fn(&mut rng, 2);
        for eta in levels(&f, &mut rng) {
            let v = f.volume(eta);
            let pq = f.p(eta) - f.q(eta);
            let scale = 1.0 + f.p(eta).abs();
            assert!(
                (v - pq).abs() <= 1e-12 * scale,
                "V {v} vs P-Q {pq} at {eta}: {f:?}"
            );
            assert!(v >= 0.0 && f.q(eta) >= 0.0);
        }
    }
}

#[test]
fn zero_below_bottom() {
    let mut rng = Rng::new(2);
    for _ in 0..500 {
        let f = random_fn(&mut rng, 2);
        let below = f.bottom() - rng.range(1e-9, 3.0);
        for x in [
            f.volume(below),
            f.p(below),
            f.q(below),
            f.p_slope(below),
            f.q_slope(below),
        ] {
            assert_eq!(x, 0.0, "{f:?} at {below}");
        }
    }
}

#[test]
fn slopes_nondecreasing_and_ordered() {
    // p and q non-decreasing (P, Q convex), 0 <= q <= p (V non-decreasing).
    let mut rng = Rng::new(3);
    for _ in 0..500 {
        let f = random_fn(&mut rng, 2);
        let mut prev = (0.0_f64, 0.0_f64);
        for eta in levels(&f, &mut rng) {
            let (p, q) = (f.p_slope(eta), f.q_slope(eta));
            let tol = 1e-12 * (1.0 + p);
            assert!(
                q >= -tol && q <= p + tol,
                "q {q} not in [0, p {p}] at {eta}"
            );
            assert!(
                p >= prev.0 - tol && q >= prev.1 - tol,
                "slopes decreased at {eta}: {f:?}"
            );
            assert!((f.slope(eta) - (p - q)).abs() <= tol);
            prev = (p, q);
        }
    }
}

#[test]
fn slopes_are_right_derivatives() {
    let mut rng = Rng::new(4);
    let (mut checked, mut skipped) = (0_u32, 0_u32);
    for _ in 0..300 {
        let f = random_fn(&mut rng, 1);
        for eta in levels(&f, &mut rng) {
            let e = 1e-7;
            for (fun, der) in [
                (VolumeFn::p as fn(&VolumeFn, f64) -> f64, f.p_slope(eta)),
                (VolumeFn::q, f.q_slope(eta)),
            ] {
                let fd = (fun(&f, eta + e) - fun(&f, eta)) / e;
                // Exact for piecewise-linear parts unless a breakpoint lies within e; the circle's
                // curvature is bounded except at the invert and crown, so allow a loose bound
                // and skip points within e of a kink.
                let fd2 = (fun(&f, eta + 2.0 * e) - fun(&f, eta + e)) / e;
                if (fd - fd2).abs() > 1e-3 * (1.0 + der.abs()) {
                    skipped += 1;
                    continue;
                }
                checked += 1;
                assert!(
                    (fd - der).abs() <= 2e-3 * (1.0 + der.abs()),
                    "slope {der} vs difference {fd} at {eta}: {f:?}"
                );
            }
        }
    }
    // Guard against a vacuous test: kinks should be rare.
    assert!(
        checked > 20 * skipped,
        "checked {checked}, skipped {skipped}"
    );
}

#[test]
fn circular_volume_matches_integrated_width() {
    // Independent check: V(η) = L ∫ W dh by composite Simpson on the top width.
    let mut rng = Rng::new(5);
    for _ in 0..200 {
        let c = Circular::new(
            rng.range(-1.0, 1.0),
            rng.range(0.2, 2.5),
            rng.range(1.0, 50.0),
        );
        let h = rng.range(0.0, c.d);
        let n = 20_000;
        #[allow(clippy::cast_precision_loss)]
        let step = h / n as f64;
        let mut s = 0.0;
        for i in 0..=n {
            #[allow(clippy::cast_precision_loss)]
            let w = c.surface_width(c.invert + i as f64 * step);
            let k = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            s += k * w;
        }
        let integral = c.length * s * step / 3.0;
        let direct = VolumeFn::Circular(c).volume(c.invert + h);
        // √ endpoint singularities limit Simpson's accuracy; 1e-5 relative is ample here.
        assert!(
            (integral - direct).abs() <= 1e-5 * (1.0 + direct),
            "{integral} vs {direct}"
        );
    }
}

#[test]
fn circular_pressurized_is_flat_and_q_linear() {
    let c = Circular::new(0.0, 1.0, 10.0);
    let f = VolumeFn::Circular(c);
    let full = f.volume(1.0);
    assert!((full - 10.0 * std::f64::consts::PI / 4.0).abs() < 1e-12);
    for eta in [1.0, 1.5, 3.0, 100.0] {
        assert!((f.volume(eta) - full).abs() < 1e-9 * full);
        assert_eq!(f.slope(eta), 0.0);
        assert_eq!(f.p_slope(eta), 10.0);
        assert_eq!(f.q_slope(eta), 10.0);
    }
}

#[test]
fn trapezoid_section_known_values() {
    let s = Section::Trapezoid {
        bottom: 9.0,
        left: 3.0,
        right: 3.0,
        depth: 2.0,
        closed: false,
    };
    // h = 1: A = 9 + 3 = 12, T = 15, P = 9 + 2 √10.
    assert!((s.area(1.0) - 12.0).abs() < 1e-12);
    assert!((s.top_width(1.0) - 15.0).abs() < 1e-12);
    assert!((s.perimeter(1.0) - (9.0 + 2.0 * 10.0_f64.sqrt())).abs() < 1e-12);
    // Full and above: area capped, no free surface, open perimeter (no lid).
    assert!((s.area(5.0) - (18.0 + 12.0)).abs() < 1e-12);
    assert_eq!(s.top_width(2.0), 0.0);
    assert!((s.perimeter(5.0) - (9.0 + 4.0 * 10.0_f64.sqrt())).abs() < 1e-12);
    let closed = Section::Trapezoid {
        bottom: 2.0,
        left: 0.0,
        right: 0.0,
        depth: 1.0,
        closed: true,
    };
    assert!((closed.perimeter(0.5) - 3.0).abs() < 1e-12);
    assert!((closed.perimeter(1.0) - 6.0).abs() < 1e-12);
}

/// `∫ A dh` over `[a, b]` by the composite midpoint rule on `n` panels.
#[allow(clippy::cast_precision_loss)]
fn area_integral(s: &Section, a: f64, b: f64, n: usize) -> f64 {
    let w = (b - a) / n as f64;
    (0..n)
        .map(|i| s.area(a + (i as f64 + 0.5) * w))
        .sum::<f64>()
        * w
}

/// The pressure area of spec 4.2: the mean of `A` over a depth range, above full depth too.
/// It matches a fine numerical integral, lies between the areas at the two ends, adds up over
/// adjacent ranges (so the conduit pressure terms of a chain telescope), and is the area itself
/// on an empty range.
#[test]
fn mean_area_is_the_mean_of_the_area() {
    let mut rng = Rng::new(0x4d45_414e);
    for case in 0..400 {
        let s = match case % 4 {
            0 => Section::circular(rng.range(0.1, 5.0)),
            1 => Section::Trapezoid {
                bottom: rng.range(0.0, 5.0),
                left: rng.range(0.0, 4.0),
                right: rng.range(0.1, 4.0),
                depth: rng.range(0.2, 4.0),
                closed: rng.index(2) == 0,
            },
            _ => Section::Shaped(random_shape(&mut rng)),
        };
        let d = s.depth();
        let mut p = [
            rng.range(0.0, 1.6) * d,
            rng.range(0.0, 1.6) * d,
            rng.range(0.0, 1.6) * d,
        ];
        if case % 5 == 0 {
            p[1] = p[0] + rng.range(0.0, 1e-4) * d; // short ranges: the quadrature branch
        }
        p.sort_by(f64::total_cmp);
        let [a, b, c] = p;
        let scale = s.area(1.6 * d);
        let m = s.mean_area(a, c);
        if c - a > 1e-9 * d {
            let num = area_integral(&s, a, c, 200_000) / (c - a);
            assert!(
                (m - num).abs() <= 1e-6 * scale,
                "{s:?} [{a}, {c}]: {m} vs {num}"
            );
            let sum = s.mean_area(a, b) * (b - a) + s.mean_area(b, c) * (c - b);
            assert!(
                (m * (c - a) - sum).abs() <= 1e-9 * scale * (c - a).max(d),
                "{s:?}: [{a}, {b}, {c}] does not add up"
            );
        }
        assert!(
            m >= s.area(a) - 1e-12 * scale && m <= s.area(c) + 1e-12 * scale,
            "{s:?}"
        );
        assert_eq!(s.mean_area(c, a), m);
        assert_eq!(s.mean_area(b, b), s.area(b));
    }
}

/// Scaled hinges equal hinges built from scaled slopes, to round-off, for every quantity.
#[test]
fn scaled_hinges_match_scaled_slopes() {
    let mut rng = Rng::new(0x5ca1e);
    for _ in 0..500 {
        let n = 1 + rng.index(60);
        let mut z = rng.range(-3.0, 3.0);
        let segs: Vec<(f64, f64)> = (0..n)
            .map(|_| {
                let seg = (z, rng.range(0.0, 50.0));
                z += rng.range(1e-3, 2.0);
                seg
            })
            .collect();
        let c = rng.range(0.01, 100.0);
        let scaled: Vec<(f64, f64)> = segs.iter().map(|&(z, s)| (z, c * s)).collect();
        let (a, b) = (Hinges::new(&segs).scaled(c), Hinges::new(&scaled));
        for _ in 0..50 {
            let eta = rng.range(-4.0, z + 1.0);
            for (x, y) in [
                (a.volume(eta), b.volume(eta)),
                (a.slope(eta), b.slope(eta)),
                (a.p(eta), b.p(eta)),
                (a.q(eta), b.q(eta)),
                (a.p_slope(eta), b.p_slope(eta)),
                (a.q_slope(eta), b.q_slope(eta)),
            ] {
                assert!(
                    (x - y).abs() <= 1e-12 * (1.0 + x.abs().max(y.abs())),
                    "eta {eta}: {x} vs {y}"
                );
            }
        }
        assert_eq!(a.is_convex(), b.is_convex());
        assert_eq!(a.bottom(), b.bottom());
    }
}

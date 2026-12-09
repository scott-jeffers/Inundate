//! Cross-section shapes against EPA SWMM 5.2.4's own geometry routines (`xsect.c`).
//!
//! `tests/swmm/xsect_5.2.4.csv` holds EPA SWMM 5.2.4's area, hydraulic radius and top width at
//! 101 depths for 22 sections, written by `scripts/swmm_xsect_reference.c` (built against the
//! EPA SWMM 5.2.4 source) with the unit factor 1, so dimensions are read here as metres. Never
//! edit it by hand.

use inundate_geom::{Section, Shape, ShapeKind};

const FT: f64 = 0.3048;

/// Inundate's section for an EPA SWMM shape name and its four geometry fields (as the `.inp`
/// reader builds it), and the length scale of its dimensions relative to the fields (feet to
/// metres for standard ellipse and arch sizes, which EPA SWMM gives in inches).
fn section(shape: &str, g: [f64; 4]) -> (Section, f64) {
    let tab = |k| Section::Shaped(Shape::tabulated(k, g[0]).expect("valid"));
    let ell = |k| {
        // xsect_setParams: a zero width makes the first field the size code.
        let code = if g[1] == 0.0 { g[0] } else { g[2] };
        if code > 0.0 {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let s = Shape::standard_size(k, code.floor() as usize).expect("valid");
            (Section::Shaped(s), FT)
        } else {
            (
                Section::Shaped(Shape::ellipse_or_arch(k, g[0], g[1]).expect("valid")),
                1.0,
            )
        }
    };
    let s = |r: Result<Shape, String>| (Section::Shaped(r.expect("valid")), 1.0);
    match shape {
        "RECT_TRIANGULAR" => s(Shape::rect_triangular(g[0], g[1], g[2])),
        "RECT_ROUND" => s(Shape::rect_round(g[0], g[1], g[2])),
        "MODBASKETHANDLE" => s(Shape::mod_basket(g[0], g[1], g[2])),
        "FILLED_CIRCULAR" => s(Shape::filled_circular(g[0], g[1])),
        "PARABOLIC" => s(Shape::parabolic(g[0], g[1])),
        "POWER" => s(Shape::power(g[0], g[1], g[2])),
        "TRIANGULAR" => (
            Section::Trapezoid {
                bottom: 0.0,
                left: 0.5 * g[1] / g[0],
                right: 0.5 * g[1] / g[0],
                depth: g[0],
                closed: false,
            },
            1.0,
        ),
        "EGG" => (tab(ShapeKind::Egg), 1.0),
        "HORSESHOE" => (tab(ShapeKind::Horseshoe), 1.0),
        "GOTHIC" => (tab(ShapeKind::Gothic), 1.0),
        "CATENARY" => (tab(ShapeKind::Catenary), 1.0),
        "SEMIELLIPTICAL" => (tab(ShapeKind::SemiElliptical), 1.0),
        "BASKETHANDLE" => (tab(ShapeKind::BasketHandle), 1.0),
        "SEMICIRCULAR" => (tab(ShapeKind::SemiCircular), 1.0),
        "HORIZ_ELLIPSE" => ell(ShapeKind::HorizEllipse),
        "VERT_ELLIPSE" => ell(ShapeKind::VertEllipse),
        "ARCH" => ell(ShapeKind::Arch),
        s => panic!("unknown shape {s}"),
    }
}

struct Row {
    shape: String,
    g: [f64; 4],
    y: f64,
    a: f64,
    r: f64,
    w: f64,
}

fn rows() -> Vec<Row> {
    include_str!("swmm/xsect_5.2.4.csv")
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let n = |i: usize| f[i].parse::<f64>().expect("number");
            Row {
                shape: f[0].to_string(),
                g: [n(1), n(2), n(3), n(4)],
                y: n(5),
                a: n(6),
                r: n(7),
                w: n(8),
            }
        })
        .collect()
}

/// Worst differences from EPA SWMM per section: area relative to the full area, hydraulic
/// radius relative to the full one (over the depths where EPA SWMM's radius is geometric;
/// see `ramp`), and top width relative to the widest.
#[derive(Default, Debug)]
struct Worst {
    a: f64,
    r: f64,
    w: f64,
}

/// EPA SWMM widens the wetted perimeter of some closed shapes gradually above a fraction of
/// the full area so that the flow peaks below full (`xsect.c`, `RECT_TRIANG_ALFMAX`,
/// `RECT_ROUND_ALFMAX` = 0.98); Inundate counts the lid only when full, as for its closed
/// rectangle. Hydraulic radii are compared below that fraction.
fn ramp(shape: &str) -> f64 {
    match shape {
        "RECT_TRIANGULAR" | "RECT_ROUND" => 0.98,
        _ => 1.0,
    }
}

/// Depth of `RECT_ROUND`'s bottom arc.
fn arc(g: [f64; 4]) -> f64 {
    let r = g[2].max(0.5 * g[1]);
    r - (r * r - 0.25 * g[1] * g[1]).sqrt()
}

/// EPA SWMM 5.2.4's `rect_round_getRofY` (`xsect.c`) returns `r (1 − sin θ) / (2θ)` within the
/// bottom arc, where the circular segment's hydraulic radius is `r (1 − sin θ / θ) / 2`
/// (`θ` the wetted angle). Its radius therefore *falls* as the depth rises, from 1.14 ft at
/// 0.03 ft deep in the test section (the true value is 0.020 ft). Dynamic-wave friction uses
/// this function (`dwflow.c`, `getHydRad`). Inundate uses the geometric radius; this test
/// pins both, so a change on either side is noticed.
#[test]
fn rect_round_arc_radius_is_geometric_where_epa_swmm_is_not() {
    let g = [3.0, 2.0, 1.5, 0.0];
    let (sec, _) = section("RECT_ROUND", g);
    let r = 1.5_f64;
    let mut n = 0;
    for row in rows()
        .iter()
        .filter(|x| x.shape == "RECT_ROUND" && x.y > 0.0 && x.y <= arc(g))
    {
        let theta = 2.0 * (1.0 - row.y / r).acos();
        let swmm = 0.5 * r * (1.0 - theta.sin()) / theta;
        let exact = 0.5 * r * (1.0 - theta.sin() / theta);
        assert!(
            (row.r - swmm).abs() < 1e-12,
            "EPA SWMM at {}: {} vs {swmm}",
            row.y,
            row.r
        );
        let ours = sec.area(row.y) / sec.perimeter(row.y);
        assert!(
            (ours - exact).abs() < 1e-12,
            "Inundate at {}: {ours} vs {exact}",
            row.y
        );
        n += 1;
    }
    assert_eq!(n, 12);
}

/// EPA SWMM 5.2.4 sets the sediment surface's width for `FILLED_CIRCULAR` with
/// `xsect_getWofY(xsect, yBot)` after setting `yBot` (`xsect.c`, `xsect_setParams`), and that
/// function adds `yBot` again: the width is taken at `2 yBot / (D + yBot)` of the diameter, not
/// at `yBot / D`. Every wetted perimeter is off by the difference, +0.47 ft for a 3 ft pipe
/// filled 0.5 ft and −0.43 ft filled 2 ft (hydraulic radii 9 % low and 12 % high at mid
/// depth). Inundate uses the true chord. This test pins the offset: EPA SWMM's perimeter minus
/// Inundate's is that difference, to its circle tables' accuracy, up to 90 % of the diameter.
#[test]
fn filled_circular_perimeter_counts_the_sediment_chord_at_the_wrong_depth() {
    for fill in [0.5, 2.0] {
        let d = 3.0_f64;
        let g = [d, fill, 0.0, 0.0];
        let (sec, _) = section("FILLED_CIRCULAR", g);
        let chord = |h: f64| 2.0 * (h * (d - h)).sqrt();
        let wrong = d * chord(2.0 * fill / (d + fill) * d) / d;
        let offset = wrong - chord(fill);
        let mut n = 0;
        for row in rows()
            .iter()
            .filter(|x| x.shape == "FILLED_CIRCULAR" && x.g == g)
        {
            if row.y <= 0.0 || row.y + fill > 0.9 * d {
                continue;
            }
            let swmm = row.a / row.r;
            let resid = swmm - sec.perimeter(row.y) - offset;
            assert!(
                resid.abs() < 0.02,
                "fill {fill}, y {}: residual {resid}",
                row.y
            );
            n += 1;
        }
        assert!(n > 50);
        assert!(offset.abs() > 0.4, "{offset}");
    }
}

fn worst() -> Vec<(String, [f64; 4], Worst)> {
    let mut out: Vec<(String, [f64; 4], Worst)> = Vec::new();
    let all = rows();
    let full = |shape: &str, g: [f64; 4]| {
        all.iter()
            .filter(|r| r.shape == shape && r.g == g)
            .fold((0.0_f64, 0.0_f64, 0.0_f64), |m, r| {
                (m.0.max(r.a), m.1.max(r.r), m.2.max(r.w))
            })
    };
    for r in &all {
        if out.last().is_none_or(|o| o.0 != r.shape || o.1 != r.g) {
            out.push((r.shape.clone(), r.g, Worst::default()));
        }
        let (sec, scale) = section(&r.shape, r.g);
        let (a_max, r_max, w_max) = full(&r.shape, r.g);
        let h = r.y * scale;
        let w = &mut out.last_mut().expect("pushed").2;
        w.a =
            w.a.max((sec.area(h) - r.a * scale * scale).abs() / (a_max * scale * scale));
        let geometric = r.a < ramp(&r.shape) * a_max
            && !(r.shape == "RECT_ROUND" && h <= arc(r.g))
            && r.shape != "FILLED_CIRCULAR";
        if h > 0.0 && geometric {
            let rad = sec.area(h) / sec.perimeter(h);
            w.r = w.r.max((rad - r.r * scale).abs() / (r_max * scale));
        }
        if h > 0.0 && h < sec.depth() {
            w.w =
                w.w.max((sec.top_width(h) - r.w * scale).abs() / (w_max * scale));
        }
    }
    out
}

/// Tabulated shapes are EPA SWMM's own tables, interpolated as EPA SWMM interpolates them: the
/// areas and hydraulic radii agree to rounding. Closed-form shapes use exact geometry: the
/// same areas as EPA SWMM, and the same radii where EPA SWMM's formulas are exact.
#[test]
fn areas_and_radii_match_epa_swmm() {
    let mut report = String::new();
    let mut failed = Vec::new();
    for (shape, g, w) in worst() {
        report.push_str(&format!(
            "{shape:16} {g:?}: area {:.2e}, radius {:.2e}, width {:.2e}\n",
            w.a, w.r, w.w
        ));
        // (area, radius, width) bounds, relative to full: rounding, or EPA SWMM's own
        // approximation.
        let (ba, br, bw) = match shape.as_str() {
            // EPA SWMM interpolates its circle tables; Inundate's circles are exact. (Radii:
            // see filled_circular_perimeter_counts_the_sediment_chord_at_the_wrong_depth.)
            "FILLED_CIRCULAR" => (3e-3, 0.0, 0.08),
            // EPA SWMM sums 50 chords for the power-law perimeter.
            "POWER" => (1e-12, 1e-3, 1e-12),
            // EPA SWMM finds the depth from the area by its circle tables for the top arc.
            "MODBASKETHANDLE" => (1e-12, 1e-3, 1e-12),
            _ => (1e-12, 1e-12, 1e-12),
        };
        if !(w.a <= ba && w.r <= br && w.w <= bw) {
            failed.push(format!("{shape} {g:?}: {w:?}"));
        }
    }
    eprintln!("{report}");
    assert!(failed.is_empty(), "{failed:?}");
}

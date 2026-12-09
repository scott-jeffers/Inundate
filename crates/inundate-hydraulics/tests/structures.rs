//! Structure links (spec 6.1): the linearization, a tank draining through a power-law outlet
//! against its exact solution, a pumped wet well against its exact solution, and mass
//! conservation with structures in random networks.

use inundate_geom::{Prismatic, Section, VolumeFn};
use inundate_hydraulics::step::{
    Conduit, End, Network, State, StepOptions, Structure, StructureKind, step,
};
use inundate_testkit::Rng;

fn outlet(z: f64, c: f64, b: f64, from: End, to: End) -> Structure {
    Structure {
        from,
        to,
        kind: StructureKind::Outlet { z_outlet: z, c, b },
    }
}

fn pump(curve: &[(f64, f64)], from: End, to: End) -> Structure {
    Structure {
        from,
        to,
        kind: StructureKind::Pump {
            curve: curve.to_vec(),
        },
    }
}

#[test]
fn linearization_is_exact_at_its_point() {
    let mut rng = Rng::new(51);
    for _ in 0..2000 {
        let (z, c, b) = (
            rng.range(-1.0, 1.0),
            rng.range(0.01, 5.0),
            rng.range(0.0, 1.0),
        );
        let (l, r) = (rng.range(-2.0, 4.0), rng.range(-3.0, 3.0));
        let st = outlet(z, c, b, End::Volume(0), End::Volume(1));
        let (a, k) = st.linearize(l, r);
        let head = l - z.max(r);
        let exact = if head > 0.0 { c * head.powf(b) } else { 0.0 };
        assert!(k >= 0.0);
        assert!(
            (a + k * (l - r) - exact).abs() <= 1e-12 * (1.0 + exact),
            "{a} {k} {exact}"
        );
    }
    let curve = [(6.0, 0.15), (10.0, 0.08), (12.0, 0.0)];
    let st = pump(&curve, End::Volume(0), End::Volume(1));
    for (rise, q) in [
        (0.0, 0.15),
        (6.0, 0.15),
        (8.0, 0.115),
        (10.0, 0.08),
        (11.0, 0.04),
        (20.0, 0.0),
    ] {
        let (a, k) = st.linearize(0.0, rise);
        assert!(k >= 0.0);
        assert!(
            (a + k * (0.0 - rise) - q).abs() < 1e-12,
            "rise {rise}: {}",
            a - k * rise
        );
    }
}

#[test]
fn rejects_invalid_structures() {
    let bad_pump = pump(&[(6.0, 0.1), (10.0, 0.2)], End::Volume(0), End::Head(0.0));
    assert!(
        bad_pump.validate().is_err(),
        "a rising pump curve must be refused"
    );
    assert!(
        outlet(0.0, 1.0, 3.5, End::Volume(0), End::Head(0.0))
            .validate()
            .is_err()
    );
}

/// A tank of plan area `area` above invert 10 m draining through `Q = c h^b` to a free outfall
/// 5 m below, from depth `h0`. Returns the depth after `t_end` and the largest |mass error|.
fn tank(area: f64, c: f64, b: f64, h0: f64, dt: f64, t_end: f64) -> (f64, f64) {
    let net = Network {
        volumes: vec![VolumeFn::Prismatic(Prismatic::new(10.0, area))],
        conduits: Vec::<Conduit>::new(),
        structures: vec![outlet(10.0, c, b, End::Volume(0), End::Head(5.0))],
        faces: Vec::new(),
    };
    let mut s = State {
        eta: vec![10.0 + h0],
        q: vec![0.0],
        face_area: Vec::new(),
    };
    let (mut t, mut worst) = (0.0, 0.0_f64);
    while t < t_end - 1e-9 {
        let r = step(&net, &mut s, &[0.0], dt, &StepOptions::default()).expect("steps");
        worst = worst.max(r.mass_error.abs());
        assert!(s.eta[0] >= 10.0 - 1e-9 || net.volumes[0].volume(s.eta[0]) == 0.0);
        t += dt;
    }
    (s.eta[0] - 10.0, worst)
}

/// Exact depth of the draining tank: h^(1−b) = h0^(1−b) − (1−b) c t / A.
fn tank_exact(area: f64, c: f64, b: f64, h0: f64, t: f64) -> f64 {
    (h0.powf(1.0 - b) - (1.0 - b) * c * t / area)
        .max(0.0)
        .powf(1.0 / (1.0 - b))
}

#[test]
fn a1d003_tank_drain() {
    // Benchmark1D2D A1D-003: A = 100 m², h0 = 2 m, Q = 0.5 h^0.5; 0.44118 m at 300 s. The
    // gate is 5 mm. Measured with the linearly implicit trapezoidal scheme (spec 6.1):
    // 1.44 mm at 30 s steps, 0.16 mm at 10 s.
    let exact = tank_exact(100.0, 0.5, 0.5, 2.0, 300.0);
    for (dt, bound) in [(30.0, 2e-3), (10.0, 2e-4), (1.0, 3e-6)] {
        let (h, worst) = tank(100.0, 0.5, 0.5, 2.0, dt, 300.0);
        assert!((h - exact).abs() < bound, "dt {dt}: {h} vs {exact}");
        assert!(worst < 1e-9);
    }
}

#[test]
fn tank_drain_is_second_order() {
    // Second-order convergence for general exponents (measured ratio 4.0 per halving).
    for b in [0.5, 0.7, 1.0, 5.0 / 3.0, 2.5] {
        let (area, c, h0, t): (f64, f64, f64, f64) = (100.0, 0.5, 2.0, 300.0);
        let exact = if b == 1.0 {
            h0 * (-c * t / area).exp()
        } else {
            tank_exact(area, c, b, h0, t)
        };
        let errs: Vec<f64> = [10.0, 5.0, 2.5]
            .iter()
            .map(|&dt| (tank(area, c, b, h0, dt, t).0 - exact).abs())
            .collect();
        assert!(errs[0] < 2e-4, "b {b}: dt 10 s error {}", errs[0]);
        for w in errs.windows(2) {
            let ratio = w[0] / w[1];
            assert!(
                (3.7..4.3).contains(&ratio),
                "b {b}: convergence ratio {ratio}: {errs:?}"
            );
        }
    }
}

#[test]
fn stiff_tank_drains_without_oscillating() {
    // 1 m² tank behind a large outlet (it empties in under a second) with 60 s steps. The
    // clipped outflow is solved inside the nonlinear system (spec 6.1), so the tank empties in
    // the first step and stays empty, with no mass error. (An empty volume's level lies below
    // its bed; its volume is what is checked.) Pure trapezoidal weighting, and closing the
    // outlet when the tangent overshot, both left it full.
    let net = Network {
        volumes: vec![VolumeFn::Prismatic(Prismatic::new(10.0, 1.0))],
        conduits: Vec::<Conduit>::new(),
        structures: vec![outlet(10.0, 5.0, 0.5, End::Volume(0), End::Head(5.0))],
        faces: Vec::new(),
    };
    let mut s = State {
        eta: vec![11.0],
        q: vec![0.0],
        face_area: Vec::new(),
    };
    for k in 0..10 {
        let r = step(&net, &mut s, &[0.0], 60.0, &StepOptions::default()).expect("steps");
        assert!(r.mass_error.abs() < 1e-9);
        assert!(
            net.volumes[0].volume(s.eta[0]) < 1e-9,
            "step {k}: not empty"
        );
        assert!(s.q[0] >= 0.0);
    }
}

#[test]
fn pumped_wet_well_settles_on_the_curve() {
    // Benchmark1D2D A1D-004: 20 m² wet well (invert 0), 0.1 m³/s in, pump curve (12, 0),
    // (10, 0.08), (6, 0.15) into an outfall held at 10 m. Operating point: depth 8/7 m.
    // From 1 m the exact depth is 8/7 − (1/7) e^(−t/τ), τ = 8000/7 s (proved in FloodLean,
    // domains/benchmark1d2d, A1D004_Pump).
    let net = Network {
        volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, 20.0))],
        conduits: Vec::new(),
        structures: vec![pump(
            &[(6.0, 0.15), (10.0, 0.08), (12.0, 0.0)],
            End::Volume(0),
            End::Head(10.0),
        )],
        faces: Vec::new(),
    };
    let mut s = State {
        eta: vec![1.0],
        q: vec![0.0],
        face_area: Vec::new(),
    };
    let (dt, tau) = (10.0, 8000.0 / 7.0);
    // Trapezoidal weighting of the linear segment: h_n − h* = g^n (h_0 − h*),
    // g = (1 − z/2) / (1 + z/2), z = Δt / τ.
    let z = dt / tau;
    let g = (1.0 - z / 2.0) / (1.0 + z / 2.0);
    for n in 1..=2160 {
        step(&net, &mut s, &[0.1], dt, &StepOptions::default()).expect("steps");
        let discrete = 8.0 / 7.0 - (1.0 / 7.0) * g.powi(n);
        // Bounded by the solver tolerance accumulated over the steps (1e-9 m³ over 20 m²).
        let bound = f64::from(n) * 1e-9 / 20.0 + 1e-12;
        assert!(
            (s.eta[0] - discrete).abs() < bound,
            "step {n}: {} vs {discrete}",
            s.eta[0]
        );
        let exact = 8.0 / 7.0 - (1.0 / 7.0) * (-f64::from(n) * dt / tau).exp();
        assert!(
            (s.eta[0] - exact).abs() < 1e-6,
            "step {n}: second-order error too large"
        );
    }
    assert!((s.eta[0] - 8.0 / 7.0).abs() < 1e-8);
    assert!((s.q[0] - 0.1).abs() < 1e-9);
}

#[test]
fn random_networks_with_structures_conserve_mass() {
    let mut rng = Rng::new(52);
    for case in 0..100 {
        let n = 2 + rng.index(12);
        let volumes: Vec<VolumeFn> = (0..n)
            .map(|_| VolumeFn::Prismatic(Prismatic::new(rng.range(0.0, 2.0), rng.range(1.0, 50.0))))
            .collect();
        let mut structures = Vec::new();
        for i in 1..n {
            let j = rng.index(i);
            let (from, to) = (End::Volume(i), End::Volume(j));
            if rng.unit() < 0.5 {
                let z = volumes[i].bottom() + rng.range(0.0, 0.5);
                structures.push(outlet(
                    z,
                    rng.range(0.1, 2.0),
                    rng.range(0.0, 1.0),
                    from,
                    to,
                ));
            } else {
                structures.push(pump(&[(0.0, 0.2), (2.0, 0.1), (4.0, 0.0)], from, to));
            }
        }
        structures.push(outlet(-1.0, 0.3, 0.5, End::Volume(0), End::Head(-1.0)));
        let net = Network {
            volumes,
            conduits: Vec::new(),
            structures,
            faces: Vec::new(),
        };
        let mut s = State {
            eta: net
                .volumes
                .iter()
                .map(|f| f.bottom() + rng.range(0.0, 2.0))
                .collect(),
            q: vec![0.0; net.links()],
            face_area: Vec::new(),
        };
        let src: Vec<f64> = (0..n).map(|_| rng.range(0.0, 0.05)).collect();
        for _ in 0..200 {
            let r = step(
                &net,
                &mut s,
                &src,
                rng.range(1.0, 300.0),
                &StepOptions::default(),
            )
            .unwrap_or_else(|e| panic!("case {case}: {e}"));
            let total: f64 = net
                .volumes
                .iter()
                .zip(&s.eta)
                .map(|(f, x)| f.volume(*x))
                .sum();
            assert!(
                r.mass_error.abs() <= 1e-8 * (1.0 + total),
                "case {case}: {}",
                r.mass_error
            );
            assert!(
                net.volumes
                    .iter()
                    .zip(&s.eta)
                    .all(|(f, x)| f.volume(*x) >= 0.0)
            );
        }
    }
}

fn exchange(crest: f64) -> StructureKind {
    StructureKind::Exchange {
        crest,
        weir: 0.5 * 1.884_956 * (2.0 * 9.806_65_f64).sqrt(),
        orifice: 0.6 * 0.282_743 * (2.0 * 9.806_65_f64).sqrt(),
    }
}

/// The exchange law (spec 7) is antisymmetric, zero with both levels at or below the crest,
/// non-decreasing in the `from` level, continuous where it switches between weir and orifice,
/// and its tangent matches a central difference in the higher level away from the switch.
#[test]
fn exchange_law_is_antisymmetric_monotone_and_continuous() {
    let st = |a: f64, b: f64| Structure {
        from: End::Head(a),
        to: End::Head(b),
        kind: exchange(1.0),
    };
    assert!(st(0.0, 0.0).validate().is_ok());
    let q = |a: f64, b: f64| {
        let (c0, k) = st(a, b).linearize(a, b);
        c0 + k * (a - b)
    };
    let mut rng = Rng::new(17);
    for _ in 0..20_000 {
        let a = rng.range(0.5, 1.6);
        let b = rng.range(0.5, 1.6);
        assert!(
            (q(a, b) + q(b, a)).abs() <= 1e-14,
            "antisymmetric at {a} {b}"
        );
        if a <= 1.0 && b <= 1.0 {
            assert_eq!(q(a, b), 0.0);
        }
        let da = 1e-7;
        assert!(q(a + da, b) >= q(a, b) - 1e-15, "monotone at {a} {b}");
        // Continuity: a small move changes the flow by a small amount (no jump).
        assert!(
            (q(a + da, b) - q(a, b)).abs() < 1e-3,
            "continuous at {a} {b}"
        );
        let (_, k) = st(a, b).linearize(a, b);
        // The tangent is the slope with respect to the higher level (the conductance is
        // symmetric in the solver's matrix, spec 7).
        let fd = if a >= b {
            (q(a + 1e-8, b) - q(a - 1e-8, b)) / 2e-8
        } else {
            -(q(a, b + 1e-8) - q(a, b - 1e-8)) / 2e-8
        };
        if (fd - k).abs() > 1e-4 * k.max(1.0) {
            // Only allowed at the weir/orifice switch or the crest.
            let up = a.max(b);
            let down = a.min(b);
            let p = 0.5 * 1.884_956 * (2.0 * 9.806_65_f64).sqrt();
            let o = 0.6 * 0.282_743 * (2.0 * 9.806_65_f64).sqrt();
            let gap = p * (up - 1.0).powf(1.5) - o * (up - down.max(1.0)).sqrt();
            assert!(
                gap.abs() < 1e-5 || (up - 1.0).abs() < 1e-6 || (up - down.max(1.0)) < 2e-3,
                "tangent {k} vs difference {fd} at {a} {b}"
            );
        }
    }
}

/// Two tanks joined by an exchange settle at a common level, in either direction, with mass
/// conserved to round-off.
#[test]
fn exchange_equalizes_two_tanks_both_ways() {
    for (h0, h1) in [(2.0, 1.2), (1.1, 1.9)] {
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 4.0)),
                VolumeFn::Prismatic(Prismatic::new(0.0, 9.0)),
            ],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: End::Volume(1),
                kind: exchange(1.0),
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![h0, h1],
            q: vec![0.0],
            face_area: Vec::new(),
        };
        let v0 = 4.0 * h0 + 9.0 * h1;
        for _ in 0..2000 {
            step(&net, &mut s, &[0.0, 0.0], 1.0, &StepOptions::default()).expect("steps");
        }
        let v = 4.0 * s.eta[0] + 9.0 * s.eta[1];
        assert!((v - v0).abs() < 1e-9 * v0, "mass {v} vs {v0}");
        assert!((s.eta[0] - s.eta[1]).abs() < 1e-6, "levels {:?}", s.eta);
    }
}

/// A flap-gated conduit passes flow forwards and none backwards.
#[test]
fn flap_gate_blocks_reverse_flow() {
    for (gate, h_from, h_to) in [(true, 1.0, 2.0), (true, 2.0, 1.0), (false, 1.0, 2.0)] {
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 50.0)),
                VolumeFn::Prismatic(Prismatic::new(0.0, 50.0)),
            ],
            conduits: vec![Conduit {
                from: End::Volume(0),
                to: End::Volume(1),
                section: Section::circular(0.5),
                length: 10.0,
                n: 0.013,
                z_from: 0.0,
                z_to: 0.0,
                flap_gate: gate,
            }],
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![h_from, h_to],
            q: vec![0.0],
            face_area: Vec::new(),
        };
        for _ in 0..50 {
            step(&net, &mut s, &[0.0, 0.0], 1.0, &StepOptions::default()).expect("steps");
        }
        if gate && h_to > h_from {
            assert_eq!(s.q[0], 0.0);
            assert_eq!(s.eta, vec![h_from, h_to]);
        } else {
            assert!(s.eta[0] != h_from, "flow should move water: {:?}", s.eta);
        }
    }
}

/// Issue #10: a free outlet between two volumes discharges by its upstream level only. Into a
/// nearly empty downstream volume far below the outlet, one step moves no more than the rating
/// at the start level allows (0.1 m³/s here), however little the downstream volume holds.
#[test]
fn free_outlet_into_nearly_empty_volume_keeps_to_its_rating() {
    for (eta_b, dt) in [(-10.0, 1.0), (-9.999, 1.0), (-9.0, 1.0), (-10.0, 60.0)] {
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 100.0)),
                VolumeFn::Prismatic(Prismatic::new(-10.0, 1000.0)),
            ],
            conduits: Vec::new(),
            structures: vec![outlet(0.0, 1.0, 0.5, End::Volume(0), End::Volume(1))],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![0.01, eta_b],
            q: vec![0.0],
            face_area: Vec::new(),
        };
        let r = step(&net, &mut s, &[0.0, 0.0], dt, &StepOptions::default()).expect("steps");
        let moved = net.volumes[0].volume(0.01) - net.volumes[0].volume(s.eta[0]);
        assert!(
            moved <= 0.1 * dt + 1e-12 && moved > 0.0,
            "B at {eta_b}, dt {dt}: moved {moved} m³ (rating bound {})",
            0.1 * dt
        );
        assert!(s.q[0] >= 0.0 && s.q[0] <= 0.1 + 1e-12, "Q {}", s.q[0]);
        assert!(r.mass_error.abs() < 1e-10, "mass {}", r.mass_error);
    }
}

/// Issue #11: a surcharging manhole over a small surface cell. The exchange starts free (the
/// cell is at the crest) and becomes submerged within the step; the cell must not end above
/// the manhole.
#[test]
fn free_exchange_never_pushes_water_uphill() {
    for dt in [0.1, 1.0, 10.0, 60.0] {
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(-3.0, 1000.0)),
                VolumeFn::Prismatic(Prismatic::new(0.0, 1.0)),
            ],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: End::Volume(1),
                kind: StructureKind::Exchange {
                    crest: 0.0,
                    weir: 8.0,
                    orifice: 2.66,
                },
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![2.0, -1e-9],
            q: vec![0.0],
            face_area: Vec::new(),
        };
        let r = step(&net, &mut s, &[0.0, 0.0], dt, &StepOptions::default()).expect("steps");
        assert!(
            s.eta[1] <= s.eta[0] + 1e-9,
            "dt {dt}: cell {} above manhole {}",
            s.eta[1],
            s.eta[0]
        );
        assert!(s.q[0] >= 0.0, "dt {dt}: Q {}", s.q[0]);
        assert!(r.mass_error.abs() < 1e-9, "mass {}", r.mass_error);
    }
}

/// A clipped outlet to a fixed head never drains its tank below the level it discharges above,
/// `max(z_outlet, H)`, even with an offset outlet, a rating concave in the head (whose
/// tangent's root lies below that level) and long steps.
#[test]
fn outlet_to_a_fixed_head_never_drains_below_its_control_level() {
    let mut rng = Rng::new(54);
    for case in 0..5000 {
        let area = 10f64.powf(rng.range(-0.5, 3.0));
        let z_outlet = rng.range(0.0, 1.0);
        let head = rng.range(-1.0, 1.5);
        let b = rng.range(0.0, 2.5);
        let net = Network {
            volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, area))],
            conduits: Vec::new(),
            structures: vec![outlet(
                z_outlet,
                rng.range(0.05, 5.0),
                b,
                End::Volume(0),
                End::Head(head),
            )],
            faces: Vec::new(),
        };
        let eta0 = rng.range(0.0, 3.0);
        let control = z_outlet.max(head);
        let dt = 10f64.powf(rng.range(-1.0, 2.5));
        let mut s = State {
            eta: vec![eta0],
            q: vec![0.0],
            face_area: Vec::new(),
        };
        step(&net, &mut s, &[0.0], dt, &StepOptions::default())
            .unwrap_or_else(|e| panic!("case {case}: {e}"));
        assert!(
            s.eta[0] >= eta0.min(control) - 1e-9,
            "case {case}: {eta0} → {} with control {control} (b {b}, dt {dt})",
            s.eta[0]
        );
    }
}

/// Issue #14: the flow law, not only mass. Two volumes joined by a random outlet or exchange,
/// random sizes, levels and steps. Over one step a structure never moves more than its law at
/// the start levels allows (the upstream level only falls and the downstream only rises, so the
/// law only falls), and never leaves the receiving side above the source side.
#[test]
fn structures_keep_to_their_law_and_never_push_water_uphill() {
    let mut rng = Rng::new(53);
    for case in 0..20_000 {
        let (area_0, area_1) = (
            10f64.powf(rng.range(-0.5, 3.0)),
            10f64.powf(rng.range(-0.5, 3.0)),
        );
        let (bed_0, bed_1) = (rng.range(-3.0, 1.0), rng.range(-3.0, 1.0));
        let control = rng.range(-1.0, 1.0);
        let kind = if rng.unit() < 0.5 {
            StructureKind::Outlet {
                z_outlet: bed_0.max(control),
                c: rng.range(0.05, 5.0),
                b: rng.range(0.0, 2.5),
            }
        } else {
            let crest = bed_1.max(control);
            StructureKind::Exchange {
                crest,
                weir: rng.range(0.5, 20.0),
                orifice: rng.range(0.1, 5.0),
            }
        };
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(bed_0, area_0)),
                VolumeFn::Prismatic(Prismatic::new(bed_1, area_1)),
            ],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: End::Volume(1),
                kind,
            }],
            faces: Vec::new(),
        };
        let eta0 = vec![bed_0 + rng.range(0.0, 3.0), bed_1 + rng.range(0.0, 3.0)];
        let (a, k) = net.structures[0].linearize(eta0[0], eta0[1]);
        let q_law = a + k * (eta0[0] - eta0[1]);
        let dt = 10f64.powf(rng.range(-1.0, 2.5));
        let mut s = State {
            eta: eta0.clone(),
            q: vec![0.0],
            face_area: Vec::new(),
        };
        let r = step(&net, &mut s, &[0.0, 0.0], dt, &StepOptions::default())
            .unwrap_or_else(|e| panic!("case {case}: {e}"));
        let v_before = net.volumes[0].volume(eta0[0]);
        let moved = v_before - net.volumes[0].volume(s.eta[0]);
        let tol = 1e-9 * (1.0 + v_before + net.volumes[1].volume(eta0[1]));
        assert!(
            r.mass_error.abs() <= tol,
            "case {case}: mass {}",
            r.mass_error
        );
        assert!(
            moved.abs() <= dt * q_law.abs() + tol && moved * q_law >= -tol,
            "case {case}: moved {moved} m³ in {dt} s, law {q_law} m³/s at {eta0:?}"
        );
        let (d0, d1) = (eta0[0] - eta0[1], s.eta[0] - s.eta[1]);
        if q_law != 0.0 {
            assert!(
                d1 * d0.signum() >= -1e-9,
                "case {case}: levels {eta0:?} → {:?} (dt {dt}, areas {area_0} {area_1}, {:?})",
                s.eta,
                net.structures[0].kind,
            );
        }
    }
}

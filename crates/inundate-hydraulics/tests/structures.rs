//! Structure links (spec 6.1): the linearization, a tank draining through a power-law outlet
//! against its exact solution, a pumped wet well against its exact solution, and mass
//! conservation with structures in random networks.

use inundate_geom::{Prismatic, Section, VolumeFn};
use inundate_hydraulics::step::{
    Conduit, End, Network, Rating, RatingCurve, SolverWork, State, StepOptions, Structure,
    StructureKind, Weir, stable_dt, step,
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
    pump_from(curve, f64::NEG_INFINITY, from, to)
}

/// A head–flow pump drawing from an inlet whose bottom is `inlet`.
fn pump_from(curve: &[(f64, f64)], inlet: f64, from: End, to: End) -> Structure {
    Structure {
        from,
        to,
        kind: StructureKind::Pump {
            curve: curve.to_vec(),
            inlet,
            setting: 1.0,
            variable_speed: false,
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
        conduit_area: Vec::new(),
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
        conduit_area: Vec::new(),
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
        conduit_area: Vec::new(),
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
    let total_work = random_structure_networks(52);
    // The causes checked below occur: reversed pumps, outlets changing regime, and pass B.
    assert!(
        total_work.reversal_resolves > 0
            && total_work.regime_resolves > 0
            && total_work.pass_b_resolves > 0,
        "{total_work:?}"
    );
}

/// Seeds on which a group with no boundary went dry inside the nested Newton: every slope zero,
/// a singular matrix, and a failed step (spec 5.2.1, flat groups). Each failed before the fix.
#[test]
fn random_structure_networks_whose_groups_go_flat_converge() {
    for seed in [1, 7, 9, 10, 11, 14, 15, 22, 37] {
        random_structure_networks(seed);
    }
}

/// 100 random networks of prismatic volumes joined by outlets and pumps, each run for 200
/// steps: every step converges, counts its causes, conserves mass and keeps volumes
/// non-negative. Returns the summed work.
fn random_structure_networks(seed: u64) -> SolverWork {
    let mut rng = Rng::new(seed);
    let mut total_work = SolverWork::default();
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
                structures.push(pump_from(
                    &[(0.0, 0.2), (2.0, 0.1), (4.0, 0.0)],
                    volumes[i].bottom(),
                    from,
                    to,
                ));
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
            conduit_area: Vec::new(),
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
            .unwrap_or_else(|e| panic!("seed {seed}, case {case}: {e}"));
            // Every solve after the step's first has one counted cause.
            assert_eq!(
                r.work.solves,
                1 + r.work.resolves(),
                "case {case}: {:?}",
                r.work
            );
            assert_eq!(r.work.pressure_resolves, r.pressure_resolves, "case {case}");
            assert_eq!(
                r.work.reversal_resolves + r.work.regime_resolves + r.work.culvert_resolves,
                r.one_way_resolves,
                "case {case}"
            );
            total_work.add_work(&r.work);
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
    total_work
}

fn exchange(crest: f64) -> StructureKind {
    StructureKind::Exchange {
        crest,
        weir: 0.5 * 1.884_956 * (2.0 * 9.806_65_f64).sqrt(),
        orifice: 0.6 * 0.282_743 * (2.0 * 9.806_65_f64).sqrt(),
        capture: None,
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
            conduit_area: Vec::new(),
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
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            }],
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![h_from, h_to],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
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
            conduit_area: Vec::new(),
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
                    capture: None,
                },
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![2.0, -1e-9],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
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
            conduit_area: Vec::new(),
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
        let pick = rng.unit();
        let kind = if pick < 0.3 {
            StructureKind::Outlet {
                z_outlet: bed_0.max(control),
                c: rng.range(0.05, 5.0),
                b: rng.range(0.0, 2.5),
            }
        } else if pick < 0.45 {
            random_orifice(&mut rng, bed_0.max(control))
        } else if pick < 0.6 {
            StructureKind::Weir(random_weir(&mut rng, bed_0.max(control)))
        } else if pick < 0.8 {
            StructureKind::Rating(random_rating(&mut rng, bed_0.max(control)))
        } else {
            let crest = bed_1.max(control);
            StructureKind::Exchange {
                crest,
                weir: rng.range(0.5, 20.0),
                orifice: rng.range(0.1, 5.0),
                capture: (rng.unit() < 0.5).then(|| random_capture(&mut rng)),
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
            conduit_area: Vec::new(),
        };
        let r = step(&net, &mut s, &[0.0, 0.0], dt, &StepOptions::default()).unwrap_or_else(|e| {
            panic!(
                "case {case}: {e} at {eta0:?}, dt {dt}, beds {bed_0} {bed_1}, areas {area_0} \
{area_1}: {:?}",
                net.structures[0].kind
            )
        });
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
            "case {case}: moved {moved} m³ in {dt} s, law {q_law} m³/s at {eta0:?}, to {:?}, beds {bed_0} {bed_1}, areas {area_0} {area_1}: {:?}",
            s.eta,
            net.structures[0].kind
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

/// A random capture curve (spec 7): two to five points from `(0, 0)`, heads increasing and
/// flows non-decreasing, some of them flat.
fn random_capture(rng: &mut Rng) -> Vec<(f64, f64)> {
    let mut t = vec![(0.0, 0.0)];
    let n = 1 + (rng.unit() * 4.0) as usize;
    for _ in 0..n {
        let (h, q) = t[t.len() - 1];
        let dq = if rng.unit() < 0.2 {
            0.0
        } else {
            rng.range(0.0, 2.0)
        };
        t.push((h + rng.range(0.01, 1.0), q + dq));
    }
    if t[t.len() - 1].1 == 0.0 {
        t.push((t[t.len() - 1].0 + 0.1, 0.5));
    }
    t
}

/// An exchange's capture curve (spec 7) sets the flow into the manhole as the lesser of the
/// curve and the orifice; out of the manhole the weir applies; beyond its last point the curve
/// runs on along its last segment.
#[test]
fn a_capture_curve_takes_the_weirs_place_for_flow_into_the_manhole() {
    let root2g = (2.0 * 9.806_65_f64).sqrt();
    let orifice = 0.65 * root2g;
    let weir = 0.5 * 3.5 * root2g;
    let st = Structure {
        from: End::Volume(0),
        to: End::Volume(1),
        kind: StructureKind::Exchange {
            crest: 1.0,
            weir,
            orifice,
            capture: Some(vec![(0.0, 0.0), (0.02, 0.01), (0.1, 0.05)]),
        },
    };
    // Surface (to) at 1.01 m over a low manhole: half-way along the first segment.
    let q = st.free_flow(1.01, false);
    assert!((q - 0.005).abs() < 1e-15, "{q}");
    let (a, k) = st.linearize(0.5, 1.01);
    assert!((a + k * (0.5 - 1.01) + 0.005).abs() < 1e-15, "{a} {k}");
    // Beyond the last point, along the last segment (slope 0.5): 0.05 + 0.5 · 0.1.
    let q = st.free_flow(1.2, false);
    assert!((q - 0.1).abs() < 1e-12, "{q}");
    // Deep water: the orifice is the lesser.
    let q = st.free_flow(301.0, false);
    assert!((q - orifice * 300f64.sqrt()).abs() < 1e-12, "{q}");
    // Out of the manhole (from up): the weir, not the curve.
    let q = st.free_flow(1.01, true);
    let w = weir * 0.01f64.powf(1.5);
    assert!((q - w.min(orifice * 0.1)).abs() < 1e-15, "{q} {w}");
    // A curve that does not start at (0, 0) is refused.
    let mut bad = st.clone();
    bad.kind = StructureKind::Exchange {
        crest: 1.0,
        weir,
        orifice,
        capture: Some(vec![(0.01, 0.0), (0.1, 0.05)]),
    };
    assert!(bad.validate().is_err());
    assert!(st.validate().is_ok());
}

/// A random EPA SWMM orifice, side or bottom, with its crest at `crest`.
fn random_orifice(rng: &mut Rng, crest: f64) -> StructureKind {
    let height = rng.range(0.1, 2.0);
    let width = rng.range(0.1, 3.0);
    let cd = rng.range(0.3, 1.0);
    let area = height * width;
    StructureKind::Orifice {
        crest,
        height,
        c_orif: cd * area * (2.0 * 9.806_65_f64).sqrt(),
        h_crit: (rng.unit() < 0.5).then(|| cd / 0.414 * area / (2.0 * (height + width))),
    }
}

/// The orifice law (spec 6.1) against hand values from EPA SWMM 5.2.4's formulas, and its
/// shape: antisymmetric, zero with both levels at or below the crest, non-decreasing in the
/// higher level and non-increasing in the lower, continuous (where EPA SWMM's submerged law
/// jumps, the lesser of weir and orifice), with a tangent that matches finite differences.
#[test]
fn orifice_law_follows_epa_swmm_and_is_monotone() {
    let g2 = (2.0 * 9.806_65_f64).sqrt();
    // A side orifice 1 m high, crest at 1 m, C_d A √(2g) = 0.6 · 0.5 · √(2g).
    let c_orif = 0.6 * 0.5 * g2;
    let side = StructureKind::Orifice {
        crest: 1.0,
        height: 1.0,
        c_orif,
        h_crit: None,
    };
    // Bottom orifice: circular, 0.8 m, A/P = D/4.
    let hc = 0.6 / 0.414 * 0.2;
    let bottom = StructureKind::Orifice {
        crest: 1.0,
        height: 0.8,
        c_orif,
        h_crit: Some(hc),
    };
    let q = |kind: &StructureKind, a: f64, b: f64| {
        let st = Structure {
            from: End::Head(a),
            to: End::Head(b),
            kind: kind.clone(),
        };
        let (c0, k) = st.linearize(a, b);
        c0 + k * (a - b)
    };
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * (1.0 + y.abs());
    // Side: weir below the crown, cw = c_orif √(D/2).
    assert!(close(
        q(&side, 1.5, 0.0),
        c_orif * 0.5f64.sqrt() * 0.5f64.powf(1.5)
    ));
    // Free above the crown: orifice on the head over mid-opening.
    assert!(close(q(&side, 3.0, 0.0), c_orif * 1.5f64.sqrt()));
    // Submerged above mid-opening: head over `down`.
    assert!(close(q(&side, 3.0, 1.8), c_orif * 1.2f64.sqrt()));
    // Submerged weir: Villemonte's factor on (w/u)^1.5.
    let villemonte = (1.0 - (0.2f64 / 0.5).powf(1.5)).powf(0.385);
    assert!(close(
        q(&side, 1.5, 1.2),
        c_orif * 0.5f64.sqrt() * 0.5f64.powf(1.5) * villemonte
    ));
    // Submerged at the crown: the Villemonte weir continues above it until it meets the
    // orifice, where EPA SWMM jumps to the orifice.
    let at_crown = c_orif * 0.5f64.sqrt() * (1.0 - (0.5f64 / 1.0).powf(1.5)).powf(0.385);
    assert!(close(q(&side, 2.0, 1.5), at_crown));
    assert!(q(&side, 2.0 + 1e-9, 1.5) < c_orif * 0.5f64.sqrt() * 0.9);
    // Reverse flow is the same law from the other side.
    assert!(close(q(&side, 1.2, 1.5), -q(&side, 1.5, 1.2)));
    // Bottom: weir below the critical head, orifice above, on the head over max(crest, down).
    assert!(close(
        q(&bottom, 1.0 + 0.5 * hc, 0.0),
        c_orif * hc.sqrt() * 0.5f64.powf(1.5)
    ));
    assert!(close(q(&bottom, 2.0, 0.0), c_orif));
    assert!(close(q(&bottom, 2.5, 1.5), c_orif));

    let mut rng = Rng::new(61);
    for case in 0..40_000 {
        let crest = 1.0;
        let kind = if case % 4 == 0 {
            side.clone()
        } else if case % 4 == 1 {
            bottom.clone()
        } else {
            random_orifice(&mut rng, crest)
        };
        let a = rng.range(0.5, 3.5);
        let b = rng.range(0.5, 3.5);
        assert!(
            close(q(&kind, a, b), -q(&kind, b, a)),
            "antisymmetric at {a} {b}"
        );
        if a <= crest && b <= crest {
            assert_eq!(q(&kind, a, b), 0.0);
        }
        let d = 1e-7;
        let (up, down) = (a.max(b), a.min(b));
        let q0 = q(&kind, up, down);
        let tol = 1e-12 * (1.0 + q0.abs());
        assert!(
            q(&kind, up + d, down) >= q0 - tol,
            "{kind:?} rises in up at {up} {down}"
        );
        if down + d < up {
            assert!(
                q(&kind, up, down + d) <= q0 + tol,
                "{kind:?} falls in down at {up} {down}"
            );
        }
        assert!(
            (q(&kind, up + d, down) - q0).abs() < 1e-3,
            "{kind:?} continuous at {up} {down}"
        );
        // The tangent's slope: ∂Q/∂up when free, else the mean of ∂Q/∂up and −∂Q/∂down.
        // Checked away from kinks, where one-sided differences disagree.
        let st = Structure {
            from: End::Head(up),
            to: End::Head(down),
            kind: kind.clone(),
        };
        let (_, k) = st.linearize(up, down);
        let e = 1e-8;
        let one_sided = |f: &dyn Fn(f64) -> f64| ((f(e) - f(0.0)) / e, (f(0.0) - f(-e)) / e);
        let (up_r, up_l) = one_sided(&|x| q(&kind, up + x, down));
        let (dn_r, dn_l) = one_sided(&|x| q(&kind, up, down + x));
        let smooth = |r: f64, l: f64| (r - l).abs() <= 1e-4 * (1.0 + r.abs().max(l.abs()));
        if smooth(up_r, up_l) && smooth(dn_r, dn_l) && down + 2e-3 < up {
            let (du, dd) = (0.5 * (up_r + up_l), 0.5 * (dn_r + dn_l));
            let fd = if down <= crest { du } else { 0.5 * (du - dd) };
            assert!(
                (fd - k).abs() <= 1e-4 * k.max(1.0),
                "{kind:?}: tangent {k} vs {fd} at {up} {down}"
            );
        }
    }
}

/// Two tanks joined by an orifice, side or bottom, settle at a common level in either
/// direction without crossing it, with mass conserved to round-off. The bottom orifice settles
/// slowly: near equal levels its weir branch carries Villemonte's factor on top of a head that
/// is already the difference of levels, as EPA SWMM's law does.
#[test]
fn orifice_equalizes_two_tanks_both_ways() {
    let g2 = (2.0 * 9.806_65_f64).sqrt();
    for h_crit in [None, Some(0.3)] {
        for (h0, h1) in [(3.0, 1.2), (1.1, 2.9)] {
            let net = Network {
                volumes: vec![
                    VolumeFn::Prismatic(Prismatic::new(0.0, 40.0)),
                    VolumeFn::Prismatic(Prismatic::new(0.0, 90.0)),
                ],
                conduits: Vec::new(),
                structures: vec![Structure {
                    from: End::Volume(0),
                    to: End::Volume(1),
                    kind: StructureKind::Orifice {
                        crest: 1.0,
                        height: 0.5,
                        c_orif: 0.65 * 0.25 * g2,
                        h_crit,
                    },
                }],
                faces: Vec::new(),
            };
            let mut s = State {
                eta: vec![h0, h1],
                q: vec![0.0],
                face_area: Vec::new(),
                conduit_area: Vec::new(),
            };
            let v0 = 40.0 * h0 + 90.0 * h1;
            for _ in 0..4000 {
                step(&net, &mut s, &[0.0, 0.0], 5.0, &StepOptions::default()).expect("steps");
            }
            let v = 40.0 * s.eta[0] + 90.0 * s.eta[1];
            assert!((v - v0).abs() < 1e-9 * v0, "mass {v} vs {v0}");
            let gap = s.eta[0] - s.eta[1];
            let tol = if h_crit.is_some() { 1e-4 } else { 1e-6 };
            assert!(
                gap.abs() < tol && gap * (h0 - h1) >= 0.0,
                "{h_crit:?}: levels {:?}",
                s.eta
            );
        }
    }
}

/// A random EPA SWMM weir of every kind, with its crest at `crest`: transverse (with 0 to 2 end
/// contractions), side-flow, V-notch or trapezoidal, surcharging or not.
fn random_weir(rng: &mut Rng, crest: f64) -> Weir {
    let kind = rng.index(4);
    let length = rng.range(0.2, 5.0);
    let cd = rng.range(1.2, 2.0);
    Weir {
        crest,
        height: rng.range(0.2, 2.0),
        c1: if kind == 2 { 0.0 } else { cd },
        length,
        end_con: if kind == 0 { rng.index(3) as f64 } else { 0.0 },
        side_flow: kind == 1,
        villemonte: if kind == 1 { 5.0 / 3.0 } else { 1.5 },
        c2: if kind >= 2 {
            cd * rng.range(0.2, 3.0)
        } else {
            0.0
        },
        surcharge: rng.unit() < 0.5,
        roadway: None,
    }
}

/// The weir law (spec 6.1) against hand values from EPA SWMM 5.2.4's formulas, and its shape:
/// zero with both levels at or below the crest, non-decreasing in the higher level and
/// non-increasing in the lower, continuous, antisymmetric except for a side-flow weir (a
/// transverse weir backwards, as in EPA SWMM), with a tangent that matches finite
/// differences away from kinks.
#[test]
fn weir_law_follows_epa_swmm_and_is_monotone() {
    let transverse = Weir {
        crest: 1.0,
        height: 1.0,
        c1: 1.84,
        length: 3.0,
        end_con: 2.0,
        side_flow: false,
        villemonte: 1.5,
        c2: 0.0,
        surcharge: true,
        roadway: None,
    };
    let q = |w: &Weir, a: f64, b: f64| {
        let st = Structure {
            from: End::Head(a),
            to: End::Head(b),
            kind: StructureKind::Weir(*w),
        };
        let (c0, k) = st.linearize(a, b);
        c0 + k * (a - b)
    };
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * (1.0 + y.abs());
    // Transverse with two end contractions: c1 (L − 0.2 h) h^1.5.
    assert!(close(
        q(&transverse, 1.5, 0.0),
        1.84 * (3.0 - 0.1) * 0.5f64.powf(1.5)
    ));
    // Submerged: Villemonte on (w/u)^1.5.
    let v = (1.0 - (0.2f64 / 0.5).powf(1.5)).powf(0.385);
    assert!(close(
        q(&transverse, 1.5, 1.2),
        1.84 * (3.0 - 0.1) * 0.5f64.powf(1.5) * v
    ));
    // Surcharged and free: the equivalent orifice on the head over mid-opening, equal to the
    // weir at the crown.
    let at_crown = 1.84 * (3.0 - 0.2);
    let c_s = at_crown / 0.5f64.sqrt();
    assert!(close(q(&transverse, 2.0, 0.0), at_crown));
    assert!(close(q(&transverse, 3.0, 0.0), c_s * 1.5f64.sqrt()));
    // Not surcharging: the head is capped at the height.
    let capped = Weir {
        surcharge: false,
        ..transverse
    };
    assert!(close(q(&capped, 3.0, 0.0), at_crown));
    // Side flow: c1 L^0.83 h^1.67 forwards, transverse backwards.
    let side = Weir {
        end_con: 0.0,
        side_flow: true,
        villemonte: 5.0 / 3.0,
        ..transverse
    };
    assert!(close(
        q(&side, 1.5, 0.0),
        1.84 * 3f64.powf(0.83) * 0.5f64.powf(1.67)
    ));
    assert!(close(q(&side, 0.0, 1.5), -1.84 * 3.0 * 0.5f64.powf(1.5)));
    // V-notch and trapezoid: c2 h^2.5 for the sloping sides.
    let notch = Weir {
        c1: 0.0,
        end_con: 0.0,
        c2: 1.4 * 0.5,
        villemonte: 1.5,
        ..transverse
    };
    assert!(close(q(&notch, 1.5, 0.0), 0.7 * 0.5f64.powf(2.5)));
    let trap = Weir {
        end_con: 0.0,
        c2: 0.7,
        ..transverse
    };
    assert!(close(
        q(&trap, 1.5, 0.0),
        1.84 * 3.0 * 0.5f64.powf(1.5) + 0.7 * 0.5f64.powf(2.5)
    ));

    let mut rng = Rng::new(62);
    for _ in 0..40_000 {
        let w = random_weir(&mut rng, 1.0);
        let a = rng.range(0.5, 4.0);
        let b = rng.range(0.5, 4.0);
        if !w.side_flow {
            assert!(
                close(q(&w, a, b), -q(&w, b, a)),
                "antisymmetric at {a} {b}: {w:?}"
            );
        }
        if a <= 1.0 && b <= 1.0 {
            assert_eq!(q(&w, a, b), 0.0);
        }
        // Monotone and continuous, in both directions.
        for (hi, lo, s) in [(a.max(b), a.min(b), 1.0), (a.min(b), a.max(b), -1.0)] {
            let f = |x: f64, y: f64| s * q(&w, x, y);
            let (up, down) = (hi.max(lo), hi.min(lo));
            let g = |x: f64, y: f64| if s > 0.0 { f(x, y) } else { f(y, x) };
            let d = 1e-7;
            let q0 = g(up, down);
            let tol = 1e-12 * (1.0 + q0.abs());
            assert!(
                g(up + d, down) >= q0 - tol,
                "rises in up at {up} {down}: {w:?}"
            );
            if down + d < up {
                assert!(
                    g(up, down + d) <= q0 + tol,
                    "falls in down at {up} {down}: {w:?}"
                );
            }
            assert!(
                (g(up + d, down) - q0).abs() < 1e-3,
                "continuous at {up} {down}: {w:?}"
            );
        }
        let (up, down) = (a.max(b), a.min(b));
        let st = Structure {
            from: End::Head(up),
            to: End::Head(down),
            kind: StructureKind::Weir(w),
        };
        let (_, k) = st.linearize(up, down);
        let e = 1e-8;
        let one_sided = |f: &dyn Fn(f64) -> f64| ((f(e) - f(0.0)) / e, (f(0.0) - f(-e)) / e);
        let (up_r, up_l) = one_sided(&|x| q(&w, up + x, down));
        let (dn_r, dn_l) = one_sided(&|x| q(&w, up, down + x));
        let smooth = |r: f64, l: f64| (r - l).abs() <= 1e-4 * (1.0 + r.abs().max(l.abs()));
        if smooth(up_r, up_l) && smooth(dn_r, dn_l) && down + 2e-3 < up {
            let (du, dd) = (0.5 * (up_r + up_l), 0.5 * (dn_r + dn_l));
            let fd = if down <= 1.0 { du } else { 0.5 * (du - dd) };
            assert!(
                (fd - k).abs() <= 1e-4 * k.max(1.0),
                "{w:?}: tangent {k} vs {fd} at {up} {down}"
            );
        }
    }
}

/// Two tanks joined by a weir of each kind settle at a common level in either direction
/// without crossing it, with mass conserved to round-off.
#[test]
fn weir_equalizes_two_tanks_both_ways() {
    let mut rng = Rng::new(63);
    for case in 0..40 {
        let w = random_weir(&mut rng, 1.0);
        let (h0, h1) = if case % 2 == 0 {
            (3.0, 1.4)
        } else {
            (1.3, 2.8)
        };
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 40.0)),
                VolumeFn::Prismatic(Prismatic::new(0.0, 90.0)),
            ],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: End::Volume(1),
                kind: StructureKind::Weir(w),
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![h0, h1],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let v0 = 40.0 * h0 + 90.0 * h1;
        for _ in 0..4000 {
            step(&net, &mut s, &[0.0, 0.0], 5.0, &StepOptions::default()).expect("steps");
        }
        let v = 40.0 * s.eta[0] + 90.0 * s.eta[1];
        assert!((v - v0).abs() < 1e-9 * v0, "mass {v} vs {v0}");
        let gap = s.eta[0] - s.eta[1];
        // Settled levels may cross by round-off, never by more.
        assert!(
            gap.abs() < 1e-3 && gap * (h0 - h1).signum() >= -1e-12,
            "{w:?}: levels {:?}",
            s.eta
        );
    }
}

/// A random EPA SWMM outlet: a power law or a table (possibly flat at either end), on the
/// depth or the head, gated or not, with its crest at `crest`.
fn random_rating(rng: &mut Rng, crest: f64) -> Rating {
    let curve = if rng.unit() < 0.5 {
        RatingCurve::Power {
            c: rng.range(0.05, 5.0),
            b: rng.range(0.0, 2.5),
        }
    } else {
        let mut h = if rng.unit() < 0.3 {
            0.0
        } else {
            rng.range(0.0, 0.3)
        };
        let mut q = if rng.unit() < 0.3 {
            0.0
        } else {
            rng.range(0.0, 0.5)
        };
        let mut t = vec![(h, q)];
        for _ in 0..rng.index(5) + 1 {
            h += rng.range(0.05, 1.0);
            if rng.unit() < 0.8 {
                q += rng.range(0.0, 3.0);
            }
            t.push((h, q));
        }
        if t[t.len() - 1].1 == 0.0 {
            t.last_mut().expect("points").1 = 1.0;
        }
        RatingCurve::Table(t)
    };
    Rating {
        crest,
        curve,
        head: rng.unit() < 0.5,
        gated: rng.unit() < 0.3,
        // Partly open at times, as a control rule sets it (spec 6.2).
        setting: if rng.unit() < 0.2 {
            rng.range(0.0, 1.0)
        } else {
            1.0
        },
    }
}

/// The outlet law (spec 6.1) against EPA SWMM 5.2.4's (`outlet_getInflow`, `outlet_getFlow`,
/// `table_lookup`), and its shape: zero with both levels at or below the crest, non-decreasing
/// in the higher level and non-increasing in the lower, continuous, antisymmetric unless
/// gated, zero backwards when gated, with a tangent that matches finite differences away from
/// kinks.
#[test]
fn rating_law_follows_epa_swmm_and_is_monotone() {
    let q = |r: &Rating, a: f64, b: f64| {
        let st = Structure {
            from: End::Head(a),
            to: End::Head(b),
            kind: StructureKind::Rating(r.clone()),
        };
        let (c0, k) = st.linearize(a, b);
        c0 + k * (a - b)
    };
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * (1.0 + y.abs());
    let depth = Rating {
        crest: 1.0,
        curve: RatingCurve::Power { c: 2.0, b: 0.5 },
        head: false,
        gated: false,
        setting: 1.0,
    };
    // A depth rating: c (up − crest)^b, whatever the lower level, reversing with the levels.
    assert!(close(q(&depth, 1.5, 0.0), 2.0 * 0.5f64.sqrt()));
    assert!(close(q(&depth, 1.5, 1.2), 2.0 * 0.5f64.sqrt()));
    assert!(close(q(&depth, 1.2, 1.5), -2.0 * 0.5f64.sqrt()));
    // A head rating: c (up − max(crest, down))^b.
    let head = Rating {
        head: true,
        ..depth.clone()
    };
    assert!(close(q(&head, 1.5, 0.0), 2.0 * 0.5f64.sqrt()));
    assert!(close(q(&head, 1.5, 1.2), 2.0 * 0.3f64.sqrt()));
    // Gated: no flow backwards.
    let gated = Rating {
        gated: true,
        ..depth.clone()
    };
    assert_eq!(q(&gated, 1.2, 1.5), 0.0);
    assert!(close(q(&gated, 1.5, 1.2), 2.0 * 0.5f64.sqrt()));
    // A table: interpolated, and held at its last flow beyond it.
    let table = Rating {
        curve: RatingCurve::Table(vec![(0.0, 0.0), (0.4, 1.0), (1.0, 4.0)]),
        ..depth.clone()
    };
    assert!(close(q(&table, 1.2, 0.0), 0.5));
    assert!(close(q(&table, 1.7, 0.0), 1.0 + 3.0 * 0.3 / 0.6));
    assert!(close(q(&table, 3.0, 0.0), 4.0));
    // Within 1 mm of equal levels above the crest, the depth rating is scaled to zero.
    assert!(close(q(&depth, 1.5, 1.4995), 2.0 * 0.5f64.sqrt() * 0.5));

    let mut rng = Rng::new(71);
    for _ in 0..40_000 {
        let r = random_rating(&mut rng, 1.0);
        let a = rng.range(0.5, 4.0);
        let b = rng.range(0.5, 4.0);
        if r.gated {
            assert_eq!(q(&r, a.min(b), a.max(b)), 0.0, "{r:?}");
        } else {
            assert!(
                close(q(&r, a, b), -q(&r, b, a)),
                "antisymmetric at {a} {b}: {r:?}"
            );
        }
        if a <= 1.0 && b <= 1.0 {
            assert_eq!(q(&r, a, b), 0.0);
        }
        let (up, down) = (a.max(b), a.min(b));
        let d = 1e-7;
        let q0 = q(&r, up, down);
        let tol = 1e-12 * (1.0 + q0.abs());
        assert!(q(&r, up + d, down) >= q0 - tol, "rises in up: {r:?}");
        if down + d < up {
            assert!(q(&r, up, down + d) <= q0 + tol, "falls in down: {r:?}");
        }
        // Continuous: Lipschitz, with the steepest slope that of the 1 mm regularization.
        assert!(
            (q(&r, up + d, down) - q0).abs() <= d * 2e3 * (1.0 + q(&r, up, up - 1e-3).abs()),
            "continuous at {up} {down}: {r:?}"
        );
        let st = Structure {
            from: End::Head(up),
            to: End::Head(down),
            kind: StructureKind::Rating(r.clone()),
        };
        let (_, k) = st.linearize(up, down);
        let e = 1e-8;
        let one_sided = |f: &dyn Fn(f64) -> f64| ((f(e) - f(0.0)) / e, (f(0.0) - f(-e)) / e);
        let (up_r, up_l) = one_sided(&|x| q(&r, up + x, down));
        let (dn_r, dn_l) = one_sided(&|x| q(&r, up, down + x));
        let smooth = |a: f64, b: f64| (a - b).abs() <= 1e-4 * (1.0 + a.abs().max(b.abs()));
        if smooth(up_r, up_l) && smooth(dn_r, dn_l) && down + 2e-3 < up {
            let (du, dd) = (0.5 * (up_r + up_l), 0.5 * (dn_r + dn_l));
            let fd = if down <= 1.0 { du } else { 0.5 * (du - dd) };
            assert!(
                (fd - k).abs() <= 1e-4 * k.max(1.0),
                "{r:?}: tangent {k} vs {fd} at {up} {down}"
            );
        }
    }
}

/// Two tanks joined by an outlet of each kind settle towards a common level in either
/// direction without crossing it, unless gated, when water only ever moves forwards; mass is
/// conserved to round-off. A head rating convex in its head closes the gap only algebraically
/// (`h^b`, `b > 1`), so settled means equal within 1 mm or a flow below 10⁻⁴ m³/s.
#[test]
fn rating_equalizes_two_tanks_both_ways() {
    let mut rng = Rng::new(72);
    for case in 0..60 {
        let r = random_rating(&mut rng, 1.0);
        let (h0, h1) = if case % 2 == 0 {
            (3.0, 1.4)
        } else {
            (1.3, 2.8)
        };
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 40.0)),
                VolumeFn::Prismatic(Prismatic::new(0.0, 90.0)),
            ],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: End::Volume(1),
                kind: StructureKind::Rating(r.clone()),
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![h0, h1],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let v0 = 40.0 * h0 + 90.0 * h1;
        for _ in 0..4000 {
            step(&net, &mut s, &[0.0, 0.0], 5.0, &StepOptions::default()).expect("steps");
        }
        let v = 40.0 * s.eta[0] + 90.0 * s.eta[1];
        assert!((v - v0).abs() < 1e-9 * v0, "mass {v} vs {v0}");
        let gap = s.eta[0] - s.eta[1];
        if r.gated && h1 > h0 {
            assert_eq!(s.eta, vec![h0, h1], "{r:?}");
        } else {
            let st = &net.structures[0];
            let (a, k) = st.linearize(s.eta[0], s.eta[1]);
            let q = a + k * gap;
            assert!(
                (gap.abs() < 1e-3 || q.abs() < 1e-4) && gap * (h0 - h1).signum() >= -1e-12,
                "{r:?}: levels {:?}, flow {q}",
                s.eta
            );
        }
    }
}

/// A pump of either kind (head–flow, or a rating of its inlet depth), off, at full speed or
/// at another setting (spec 6.2).
fn random_pump(rng: &mut Rng, inlet: f64) -> StructureKind {
    let setting = match rng.index(10) {
        0 => 0.0,
        1..=3 => rng.range(0.2, 1.5),
        _ => 1.0,
    };
    if rng.unit() < 0.5 {
        let mut h = rng.range(0.0, 2.0);
        let mut q = rng.range(0.05, 3.0);
        let mut curve = vec![(h, q)];
        for _ in 0..rng.index(4) {
            h += rng.range(0.2, 3.0);
            q = (q - rng.range(0.0, 1.0)).max(0.0);
            curve.push((h, q));
        }
        StructureKind::Pump {
            curve,
            inlet,
            setting,
            variable_speed: rng.unit() < 0.5,
        }
    } else {
        // A rising table, with steps a millimetre wide as EPA SWMM's types 1 and 2 become.
        let mut d = rng.range(0.0, 0.5);
        let mut q = rng.range(0.0, 1.0);
        let mut curve = vec![(d, q)];
        for _ in 0..rng.index(5) + 1 {
            d += if rng.unit() < 0.3 {
                1e-3
            } else {
                rng.range(0.05, 1.5)
            };
            q += rng.range(0.0, 2.0);
            curve.push((d, q));
        }
        StructureKind::DepthPump {
            inlet,
            curve,
            setting,
        }
    }
}

/// The depth pump's law: its rating of the inlet depth whatever the outlet level, zero when
/// off, and scaled to zero within 1 mm of an empty inlet; the head–flow pump scaled the same
/// way near an empty inlet.
#[test]
fn pumps_follow_their_curves_and_stop_at_an_empty_inlet() {
    let q = |kind: &StructureKind, a: f64, b: f64| {
        let st = Structure {
            from: End::Head(a),
            to: End::Head(b),
            kind: kind.clone(),
        };
        let (c0, k) = st.linearize(a, b);
        c0 + k * (a - b)
    };
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * (1.0 + y.abs());
    let depth = StructureKind::DepthPump {
        inlet: 1.0,
        curve: vec![(0.0, 0.5), (1.0, 1.0), (2.0, 3.0)],
        setting: 1.0,
    };
    // A rating of the inlet depth, whatever the outlet level, even far above.
    assert!(close(q(&depth, 2.5, 0.0), 2.0));
    assert!(close(q(&depth, 2.5, 30.0), 2.0));
    assert!(close(q(&depth, 9.0, 30.0), 3.0));
    // Near an empty inlet: the line through zero and (1 mm, R(1 mm)).
    assert!(close(q(&depth, 1.0005, 30.0), 0.5 * (0.5 + 0.0005)));
    assert_eq!(q(&depth, 0.9, 30.0), 0.0);
    let off = StructureKind::DepthPump {
        inlet: 1.0,
        curve: vec![(0.0, 0.5), (1.0, 1.0)],
        setting: 0.0,
    };
    assert_eq!(q(&off, 2.5, 0.0), 0.0);
    let head = StructureKind::Pump {
        curve: vec![(6.0, 0.15), (10.0, 0.08), (12.0, 0.0)],
        inlet: 1.0,
        setting: 1.0,
        variable_speed: false,
    };
    assert!(close(q(&head, 2.0, 10.0), 0.15 - 0.07 * 2.0 / 4.0));
    assert!(close(
        q(&head, 1.0005, 10.0),
        0.5 * (0.15 - 0.07 * (8.9995 - 6.0) / 4.0)
    ));
    assert_eq!(q(&head, 1.0, 10.0), 0.0);
    // Non-decreasing in the inlet level, non-increasing in the outlet level.
    let mut rng = Rng::new(81);
    for _ in 0..20_000 {
        let kind = random_pump(&mut rng, 1.0);
        let (a, b) = (rng.range(0.5, 5.0), rng.range(0.0, 8.0));
        let d = 1e-7;
        let q0 = q(&kind, a, b);
        let tol = 1e-12 * (1.0 + q0.abs());
        assert!(q0 >= 0.0, "{kind:?}");
        assert!(
            q(&kind, a + d, b) >= q0 - tol,
            "rises with the inlet: {kind:?}"
        );
        assert!(
            q(&kind, a, b + d) <= q0 + tol,
            "falls with the outlet: {kind:?}"
        );
    }
}

/// A wet well drained by a pump of either kind, with an inflow below the pump's capacity,
/// never goes below its bottom, never pumps backwards, and conserves mass to round-off. At the
/// end it has settled within 1 mm of its bottom passing its inflow, or is still draining,
/// pumping more than its inflow (a convex rating near an empty inlet drains slowly). Random
/// steps, areas and curves.
#[test]
fn pumped_wet_well_empties_without_going_dry() {
    let mut rng = Rng::new(82);
    for case in 0..300 {
        let area = 10f64.powf(rng.range(0.0, 2.5));
        let kind = loop {
            let k = random_pump(&mut rng, 0.0);
            let on = match &k {
                StructureKind::Pump { setting, .. } | StructureKind::DepthPump { setting, .. } => {
                    *setting > 0.0
                }
                _ => unreachable!(),
            };
            if on {
                break k;
            }
        };
        // Capacity at 1 mm of depth, against an outlet 5 m up: the inflow is a fraction of it.
        let probe = Structure {
            from: End::Head(1e-3),
            to: End::Head(5.0),
            kind: kind.clone(),
        };
        let (a, k) = probe.linearize(1e-3, 5.0);
        let cap = a + k * (1e-3 - 5.0);
        if cap <= 1e-6 {
            continue;
        }
        let inflow = cap * rng.range(0.1, 0.9);
        let net = Network {
            volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, area))],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: End::Head(5.0),
                kind,
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![rng.range(0.0, 1.0)],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let dt = 10f64.powf(rng.range(-0.5, 2.0));
        for n in 0..3000 {
            let r = step(&net, &mut s, &[inflow], dt, &StepOptions::default())
                .unwrap_or_else(|e| panic!("case {case} step {n}: {e}: {:?}", net.structures[0]));
            assert!(
                r.mass_error.abs() < 1e-9 * (1.0 + area),
                "case {case}: mass"
            );
            assert!(s.eta[0] >= -1e-12, "case {case}: level {}", s.eta[0]);
            assert!(s.q[0] >= -1e-12, "case {case}: flow {}", s.q[0]);
        }
        let settled = s.eta[0] < 1e-3 + 1e-9 && (s.q[0] - inflow).abs() < 1e-6 * (1.0 + inflow);
        let draining = s.q[0] > inflow;
        assert!(
            settled || draining,
            "case {case}: level {} flow {} inflow {inflow}: {:?}",
            s.eta[0],
            s.q[0],
            net.structures[0]
        );
    }
}

/// A step curve (EPA SWMM types 1 and 2, each step a 1 mm ramp) with an inflow between two
/// steps: the wet well rises to the step and settles on it, the pump passing the inflow, with
/// no alternation between the steps on either side; to a fixed head or to another volume.
#[test]
fn a_step_pump_settles_on_its_step() {
    let mut rng = Rng::new(84);
    for case in 0..200 {
        let mut d = 0.0;
        let mut q = rng.range(0.0, 1.0);
        let mut steps = vec![(0.0, q)];
        for _ in 0..2 + rng.index(3) {
            d += rng.range(0.2, 1.0);
            let next = q + rng.range(0.5, 2.0);
            steps.push((d - 1e-3, q));
            steps.push((d, next));
            q = next;
        }
        // The inflow between the flows below and above step k.
        let k = 1 + rng.index(steps.len() / 2);
        let (below, above) = (steps[2 * k - 1].1, steps[2 * k].1);
        let inflow = below + rng.range(0.2, 0.8) * (above - below);
        let area = rng.range(1.0, 30.0);
        let to_volume = rng.unit() < 0.5;
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, area)),
                VolumeFn::Prismatic(Prismatic::new(-10.0, 1e6)),
            ],
            conduits: Vec::new(),
            structures: vec![Structure {
                from: End::Volume(0),
                to: if to_volume {
                    End::Volume(1)
                } else {
                    End::Head(5.0)
                },
                kind: StructureKind::DepthPump {
                    inlet: 0.0,
                    curve: steps.clone(),
                    setting: 1.0,
                },
            }],
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![0.0, 4.0],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let dt = rng.range(1.0, 30.0);
        let mut last = Vec::new();
        let mut t = 0.0;
        while t < 4000.0 {
            let r = step(&net, &mut s, &[inflow, 0.0], dt, &StepOptions::default())
                .unwrap_or_else(|e| panic!("case {case}: {e}"));
            assert!(r.mass_error.abs() < 1e-6, "case {case}: mass");
            t += dt;
            last.push((s.eta[0], s.q[0]));
            if last.len() > 10 {
                last.remove(0);
            }
        }
        let step_level = steps[2 * k].0;
        for &(eta, q) in &last {
            assert!(
                (q - inflow).abs() <= 1e-9 * (1.0 + inflow)
                    && (step_level - 1e-3..=step_level).contains(&eta),
                "case {case}: level {eta}, flow {q}, inflow {inflow}, step at {step_level}"
            );
        }
    }
}

/// A pump of either kind between two volumes, at random levels, areas and steps, never draws
/// its inlet below its bottom, never pumps backwards, and conserves mass to round-off.
#[test]
fn pumps_between_volumes_never_draw_below_the_inlet() {
    let mut rng = Rng::new(83);
    for case in 0..20_000 {
        let (area_0, area_1) = (
            10f64.powf(rng.range(-0.5, 3.0)),
            10f64.powf(rng.range(-0.5, 3.0)),
        );
        let (bed_0, bed_1) = (rng.range(-3.0, 1.0), rng.range(-3.0, 3.0));
        let kind = random_pump(&mut rng, bed_0);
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
        let eta0 = vec![
            bed_0 + 10f64.powf(rng.range(-5.0, 0.5)),
            bed_1 + rng.range(0.0, 3.0),
        ];
        let dt = 10f64.powf(rng.range(-1.0, 2.5));
        let mut s = State {
            eta: eta0.clone(),
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let r = step(&net, &mut s, &[0.0, 0.0], dt, &StepOptions::default()).unwrap_or_else(|e| {
            panic!(
                "case {case}: {e} at {eta0:?}, dt {dt}: {:?}",
                net.structures[0]
            )
        });
        let tol = 1e-9 * (1.0 + net.volumes[0].volume(eta0[0]) + net.volumes[1].volume(eta0[1]));
        assert!(
            r.mass_error.abs() <= tol,
            "case {case}: mass {}",
            r.mass_error
        );
        assert!(
            s.eta[0] >= bed_0 - 1e-9 && s.eta[0] <= eta0[0] + 1e-12 && s.q[0] >= -1e-12,
            "case {case}: {eta0:?} → {:?}, flow {} (dt {dt}): {:?}",
            s.eta,
            s.q[0],
            net.structures[0]
        );
    }
}

/// Spec 6.1: a roadway weir follows EPA SWMM 5.2.4's `roadway.c` (HDS-5 coefficients in feet),
/// and its law rises with the upstream level, falls with the downstream one, and is continuous,
/// including across the blend of EPA SWMM's two coefficient tables at `h/W = 0.15`.
#[test]
fn roadway_weir_follows_epa_swmm_and_is_monotone() {
    use inundate_hydraulics::step::Roadway;
    const FT: f64 = 0.3048;
    let road = |roadway: Roadway| Weir {
        crest: 1.0,
        height: 2.0,
        c1: 3.0 * FT.sqrt(),
        length: 200.0 * FT,
        end_con: 0.0,
        side_flow: false,
        villemonte: 1.5,
        c2: 0.0,
        surcharge: true,
        roadway: Some(roadway),
    };
    let q = |w: &Weir, a: f64, b: f64| {
        let st = Structure {
            from: End::Head(a),
            to: End::Head(b),
            kind: StructureKind::Weir(*w),
        };
        let (c0, k) = st.linearize(a, b);
        c0 + k * (a - b)
    };
    let cfs = FT * FT * FT;
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-9 * (1.0 + y.abs());
    let paved = road(Roadway::Hds5 {
        width: 50.0 * FT,
        gravel: false,
    });
    // Free, 1 ft over a paved road 50 ft wide: C_r = 3.03 + 0.02 (0.3/3.3), k_t = 1.
    let cr = 3.03 + 0.02 * 0.3 / 3.3;
    assert!(close(q(&paved, 1.0 + FT, 0.0), cr * 200.0 * cfs));
    // Submerged to 0.9 of the head: k_t = 0.92.
    assert!(close(
        q(&paved, 1.0 + FT, 1.0 + 0.9 * FT),
        0.92 * cr * 200.0 * cfs
    ));
    // A fixed coefficient: C L h^1.5 whatever the tailwater.
    let fixed = road(Roadway::Fixed);
    assert!(close(q(&fixed, 1.0 + FT, 0.0), 3.0 * 200.0 * cfs));
    assert!(close(
        q(&fixed, 1.0 + FT, 1.0 + 0.5 * FT),
        3.0 * 200.0 * cfs
    ));
    // Gravel, 10 ft wide, 2 ft over the road: h/W = 0.2 on the high table, 2.95 + 0.15 · 1/3.
    let gravel = road(Roadway::Hds5 {
        width: 10.0 * FT,
        gravel: true,
    });
    assert!(close(
        q(&gravel, 1.0 + 2.0 * FT, 0.0),
        (2.95 + 0.15 / 3.0) * 200.0 * 2f64.powf(1.5) * cfs
    ));

    let mut rng = Rng::new(63);
    for i in 0..40_000 {
        let w = road(match i % 3 {
            0 => Roadway::Fixed,
            k => Roadway::Hds5 {
                width: rng.range(1.0, 40.0),
                gravel: k == 2,
            },
        });
        let a = rng.range(0.5, 4.0);
        let b = rng.range(0.5, 4.0);
        assert!(
            close(q(&w, a, b), -q(&w, b, a)),
            "antisymmetric at {a} {b}: {w:?}"
        );
        if a <= 1.0 && b <= 1.0 {
            assert_eq!(q(&w, a, b), 0.0);
        }
        let (up, down) = (a.max(b), a.min(b));
        let d = 1e-7;
        let q0 = q(&w, up, down);
        let tol = 1e-12 * (1.0 + q0.abs());
        assert!(
            q(&w, up + d, down) >= q0 - tol,
            "rises in up at {up} {down}: {w:?}"
        );
        if down + d < up {
            assert!(
                q(&w, up, down + d) <= q0 + tol,
                "falls in down at {up} {down}: {w:?}"
            );
        }
        // Continuous: within 1 mm of equal levels the law is ramped to zero over that
        // millimetre (EPA SWMM's own jumps there), so its slope is then up to |Q| / 1 mm.
        let slope_bound = q(&w, up + 1e-3, up).abs() / 1e-3 + 1e4;
        assert!(
            (q(&w, up + d, down) - q0).abs() < d * slope_bound,
            "continuous at {up} {down}: {w:?}"
        );
    }
}

/// Spec 6.1: being full at both ends keeps a culvert from entering inlet control, but does not
/// force it out. The culvert here runs full at both ends under inlet control and not under its
/// momentum equation; a surcharging pipe downstream makes the steps take pressure passes. It
/// enters inlet control at most once in a step and never leaves it in the step. When full at
/// both ends forced it out, it left and re-entered in every pass: 3 re-solves a pass, and 6
/// to 12 a step before the regime carried from pass to pass, and 3 a step after.
///
/// With the mean of the end depths at every Froude number, the culvert cycles in and out of
/// inlet control (its flow swings from 0.28 to 0.93 m³/s under a steady 0.5), which enters it
/// often: those runs keep the rule exercised. With the conduit depths weighted upstream (spec
/// 3.1) the 5 and 20 m² cases no longer cycle: the culvert's flow rises to the inflow and never
/// overshoots it (`docs/results/steep-conduits.md`).
///
/// Since the pressure tolerance became 10⁻² of the full area (spec 4.2), a steady inflow gives
/// pressure passes only in the first steps, so the cases that exercise the rule change their
/// inflow every 10 steps, and the test counts the steps that both enter inlet control and have
/// pressure passes, not each separately.
#[test]
fn full_culverts_stay_under_inlet_control_in_a_step() {
    use inundate_hydraulics::culvert::InletControl;
    let cases = [
        (1.0, 2.0, false),
        (5.0, 0.5, false),
        (20.0, 0.5, false),
        (1.0, 2.0, true),
        (5.0, 0.5, true),
        (20.0, 0.5, true),
    ];
    for (area, inflow, upwind_area) in cases {
        let section = Section::circular(0.5);
        let culvert = Conduit {
            from: End::Volume(0),
            to: End::Volume(1),
            inlet_control: InletControl::new(1, &section, 0.1).expect("rises"),
            losses: Default::default(),
            friction: Default::default(),
            section,
            length: 10.0,
            n: 0.013,
            z_from: 0.0,
            z_to: -1.0,
            flap_gate: false,
            closed: false,
        };
        let pipe = Conduit {
            from: End::Volume(1),
            to: End::Head(-3.0),
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
            section: Section::circular(1.0),
            length: 50.0,
            n: 0.013,
            z_from: -1.0,
            z_to: -3.0,
            flap_gate: false,
            closed: false,
        };
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, area)),
                VolumeFn::Prismatic(Prismatic::new(-1.0, 30.0)),
            ],
            conduits: vec![culvert, pipe],
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![0.45, -0.45],
            q: vec![0.0, 0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let opts = StepOptions {
            upwind_area,
            ..StepOptions::default()
        };
        let (mut entered, mut with_passes, mut last_q) = (0, 0, 0.0);
        for k in 0..80 {
            let dt = 5.0_f64.min(stable_dt(&net, &s, &opts, 0.9));
            // Cases that only have to exercise the rule take an inflow that changes every 10
            // steps: each change sends the culvert back through a transient with pressure passes
            // (spec 4.2). Under a steady inflow, the passes stop once the levels settle.
            let inflow = if upwind_area && area > 1.0 {
                inflow
            } else {
                inflow * [1.0, 0.6, 1.4, 0.8][(k / 10) % 4]
            };
            let r = step(&net, &mut s, &[0.5, inflow], dt, &opts).expect("steps");
            assert!(
                r.work.culvert_resolves <= 1,
                "area {area}, upwind {upwind_area}, step {k}: {:?}",
                r.work
            );
            entered += r.work.culvert_resolves;
            // Steps in which the culvert entered inlet control and the step had pressure passes:
            // the case the rule is about.
            with_passes += usize::from(r.work.culvert_resolves > 0 && r.work.pressure_resolves > 0);
            if upwind_area && area > 1.0 {
                // Rises to the inflow, never overshooting it, and never falls back.
                assert!(
                    s.q[0] >= last_q && s.q[0] <= 0.5,
                    "area {area}, step {k}: {} after {last_q}",
                    s.q[0]
                );
                last_q = s.q[0];
                // The passes converge: each weights the pressure area as the step does, so
                // a settled culvert takes none (they ran to the limit when they compared it
                // with the unweighted mean).
                assert!(
                    k < 20 || r.pressure_resolves == 0,
                    "area {area}, step {k}: {r:?}"
                );
            }
        }
        if !upwind_area || area == 1.0 {
            // The case arises: the culvert enters inlet control in steps with pressure passes.
            assert!(
                entered > 5 && with_passes > 5,
                "area {area}, upwind {upwind_area}: {entered}, {with_passes}"
            );
        }
    }
}

/// With no weir (an infinite weir coefficient, spec 7), the exchange is the orifice alone,
/// `c_o A √(2g) (up − max(down, crest))^{1/2}`, free and submerged, with its slope as tangent,
/// and nothing below the crest.
#[test]
fn an_exchange_without_a_weir_is_the_orifice_alone() {
    let orifice = 0.65 * 1.0 * (2.0 * 9.806_65_f64).sqrt();
    let st = |a: f64, b: f64| Structure {
        from: End::Head(a),
        to: End::Head(b),
        kind: StructureKind::Exchange {
            crest: 1.0,
            weir: f64::INFINITY,
            orifice,
            capture: None,
        },
    };
    assert!(st(0.0, 0.0).validate().is_ok());
    for &(a, b) in &[(1.024, 0.0), (1.3, 0.5), (1.3, 1.1), (0.5, 1.2), (0.9, 0.5)] {
        let (up, down) = (f64::max(a, b), f64::min(a, b));
        let head = up - down.max(1.0);
        let want = if head > 0.0 {
            orifice * head.sqrt()
        } else {
            0.0
        };
        let (c, k) = st(a, b).linearize(a, b);
        let q = c + k * (a - b);
        assert!(
            (q.abs() - want).abs() <= 1e-12 * want.max(1.0),
            "{a} {b}: {q} vs {want}"
        );
        assert!(q * (a - b) >= 0.0, "{a} {b}: flows downhill");
    }
    // Free: the law of the upstream level, 0.44 m³/s at 2.4 cm (a weir of c_w 0.5 on a 1 m²
    // circle's perimeter would pass 0.029 m³/s).
    let free = st(1.024, 0.0).free_flow(1.024, true);
    assert!((free - orifice * 0.024f64.sqrt()).abs() < 1e-12);
    assert!((free - 0.446).abs() < 1e-3, "{free}");
    assert_eq!(st(0.9, 0.0).free_flow(0.9, true), 0.0);
    assert!(st(1.3, 0.0).free_slope(1.3, true).is_finite());
}

//! Tests of the semi-implicit time step (spec Sections 4.1–4.2): still water, mass
//! conservation over many steps, draining to a boundary, filling from dry, and the A1D-001
//! normal depths reached by time-stepping to steady state.

use inundate_geom::{Circular, Prismatic, Section, VolumeFn, circle_area, circle_perimeter};
use inundate_hydraulics::section::{critical_depth, normal_depth as section_normal_depth};
use inundate_hydraulics::step::{
    Conduit, ConduitAdvection, End, Losses, Momentum, Network, State, StepOptions, advance,
    stable_dt, step,
};
use inundate_testkit::Rng;

/// A junction: a shaft of plan area `shaft` plus half of each attached conduit's storage.
fn junction(invert: f64, shaft: f64, attached: &[(f64, f64, f64)]) -> VolumeFn {
    let mut parts = vec![VolumeFn::Prismatic(Prismatic::new(invert, shaft))];
    for &(z_end, d, len) in attached {
        parts.push(VolumeFn::Circular(Circular::new(z_end, d, 0.5 * len)));
    }
    VolumeFn::Sum(parts.into())
}

/// A random tree-plus-loops network of junctions and conduits, without boundaries.
fn random_network(rng: &mut Rng, n: usize) -> Network {
    let inverts: Vec<f64> = (0..n).map(|_| rng.range(0.0, 2.0)).collect();
    let mut conduits = Vec::new();
    let mut pairs: Vec<(usize, usize)> = (1..n).map(|i| (rng.index(i), i)).collect();
    for _ in 0..n / 3 {
        let (a, b) = (rng.index(n), rng.index(n));
        if a != b {
            pairs.push((a, b));
        }
    }
    for (a, b) in pairs {
        conduits.push(Conduit {
            from: End::Volume(a),
            to: End::Volume(b),
            section: Section::circular(rng.range(0.3, 1.5)),
            length: rng.range(20.0, 150.0),
            n: rng.range(0.011, 0.02),
            z_from: inverts[a],
            z_to: inverts[b],
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        });
    }
    let volumes = (0..n)
        .map(|i| {
            let attached: Vec<(f64, f64, f64)> = conduits
                .iter()
                .filter_map(|k| match (k.from, k.to) {
                    (End::Volume(a), _) if a == i => Some((k.z_from, k.section.depth(), k.length)),
                    (_, End::Volume(b)) if b == i => Some((k.z_to, k.section.depth(), k.length)),
                    _ => None,
                })
                .collect();
            junction(inverts[i], rng.range(0.8, 3.0), &attached)
        })
        .collect();
    Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    }
}

/// The engine with the entrance energy on (spec 3.1; off by default until it is implicit).
fn entrance() -> StepOptions {
    StepOptions {
        entrance_energy: true,
        ..StepOptions::default()
    }
}

#[test]
fn still_water_stays_still() {
    let mut rng = Rng::new(31);
    for _ in 0..50 {
        let n = 2 + rng.index(20);
        let net = random_network(&mut rng, n);
        let level = 2.0 + rng.range(0.0, 2.0); // above every invert: all wet
        let mut s = State {
            eta: vec![level; n],
            q: vec![0.0; net.conduits.len()],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        for _ in 0..20 {
            step(&net, &mut s, &vec![0.0; n], 30.0, &StepOptions::default()).expect("steps");
        }
        for x in &s.eta {
            assert!((x - level).abs() < 1e-9, "level moved to {x}");
        }
        for q in &s.q {
            assert!(q.abs() < 1e-9, "flow {q} in still water");
        }
    }
}

/// Total stored volume.
fn total(net: &Network, eta: &[f64]) -> f64 {
    net.volumes.iter().zip(eta).map(|(f, x)| f.volume(*x)).sum()
}

#[test]
fn closed_networks_conserve_mass_every_step() {
    // Both momentum models, θ = 1. Full momentum steps are shortened to the Courant limit.
    let mut rng = Rng::new(32);
    for momentum in [Momentum::Full, Momentum::LocalInertial] {
        for case in 0..150 {
            let n = 2 + rng.index(25);
            let net = random_network(&mut rng, n);
            // Uneven start, some volumes dry, some surcharged; rain-like point inflows.
            let mut s = State {
                eta: net
                    .volumes
                    .iter()
                    .map(|f| f.bottom() + rng.range(-0.2, 3.0))
                    .collect(),
                q: vec![0.0; net.conduits.len()],
                face_area: Vec::new(),
                conduit_area: Vec::new(),
            };
            let src: Vec<f64> = (0..n).map(|_| rng.range(0.0, 0.05)).collect();
            let opts = StepOptions {
                momentum,
                ..StepOptions::default()
            };
            let v0 = total(&net, &s.eta);
            let (mut t, mut worst) = (0.0, 0.0_f64);
            for _ in 0..200 {
                let dt = rng.range(1.0, 60.0).min(stable_dt(&net, &s, &opts, 0.9));
                let r = step(&net, &mut s, &src, dt, &opts)
                    .unwrap_or_else(|e| panic!("{momentum:?} case {case}: {e}"));
                assert!(
                    r.newton.outer_monotone && r.newton.inner_monotone,
                    "{:?}",
                    r.newton
                );
                worst = worst.max(r.mass_error.abs());
                t += dt;
            }
            let v1 = total(&net, &s.eta);
            let added = t * src.iter().sum::<f64>();
            // Each step's error is bounded by the solver tolerance summed over volumes:
            // 1e-12 m over each volume's plan area, plus rtol = 1e-12 of the terms' size.
            #[allow(clippy::cast_precision_loss)]
            let bound = 1e-9 * n as f64 + 1e-10 * (v0 + v1);
            assert!(
                worst <= bound,
                "{momentum:?} case {case}: step mass error {worst}"
            );
            assert!(
                (v1 - v0 - added).abs() <= 200.0 * bound,
                "{momentum:?} case {case}"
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

/// `θ` from 0.7 to 1 is supported (spec 4.1); below 0.7 only behind the research flag, and
/// never below 1/2 or above 1. A refused step leaves the state as it was.
#[test]
fn theta_is_admitted_from_0_7_to_1() {
    let mut rng = Rng::new(35);
    let net = random_network(&mut rng, 4);
    let s0 = State {
        eta: vec![1.0; 4],
        q: vec![0.0; net.conduits.len()],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    let try_step = |theta: f64, experimental_theta: bool| {
        let mut s = s0.clone();
        let opts = StepOptions {
            theta,
            experimental_theta,
            ..StepOptions::default()
        };
        let ok = step(&net, &mut s, &[0.0; 4], 10.0, &opts).is_ok();
        if !ok {
            assert_eq!(s, s0, "theta {theta}: a refused step changed the state");
        }
        ok
    };
    for theta in [0.7, 0.75, 0.9, 1.0] {
        assert!(try_step(theta, false), "theta {theta} should be admitted");
    }
    for theta in [0.5, 0.55, 0.69] {
        assert!(
            !try_step(theta, false),
            "theta {theta} needs the research flag"
        );
        assert!(
            try_step(theta, true),
            "theta {theta} with the research flag"
        );
    }
    for theta in [0.45, 1.05] {
        assert!(
            !try_step(theta, false) && !try_step(theta, true),
            "theta {theta}"
        );
    }
}

#[test]
fn large_steps_stay_conservative_and_bounded() {
    // θ = 1, local inertial, steps up to 30 minutes: no failures, every step conservative,
    // and no spurious flows (every flow below the largest physically possible here).
    let mut rng = Rng::new(36);
    for case in 0..80 {
        let n = 2 + rng.index(30);
        let net = random_network(&mut rng, n);
        let mut s = State {
            eta: net
                .volumes
                .iter()
                .map(|f| f.bottom() + rng.range(-0.5, 4.0))
                .collect(),
            q: vec![0.0; net.conduits.len()],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let src: Vec<f64> = (0..n)
            .map(|_| {
                if rng.unit() < 0.3 {
                    rng.range(0.0, 0.5)
                } else {
                    0.0
                }
            })
            .collect();
        // The solver at large steps: the local-inertial model, which has no advective limit.
        let opts = StepOptions {
            momentum: Momentum::LocalInertial,
            ..StepOptions::default()
        };
        for _ in 0..150 {
            let r = step(&net, &mut s, &src, rng.range(1.0, 1800.0), &opts)
                .unwrap_or_else(|e| panic!("case {case}: {e}"));
            assert!(
                r.mass_error.abs() <= 1e-8 * (1.0 + total(&net, &s.eta)),
                "case {case}"
            );
        }
        let qmax = s.q.iter().fold(0.0_f64, |m, q| m.max(q.abs()));
        assert!(qmax < 50.0, "case {case}: spurious flow {qmax} m³/s");
    }
}

/// The spec 4.1 measurement: run with
/// `cargo test --release -p inundate-hydraulics --test step -- --ignored --nocapture`.
#[test]
#[ignore = "research sweep for spec 4.1; slow"]
fn theta_sweep() {
    for momentum in [Momentum::LocalInertial, Momentum::Full] {
        for theta in [0.5, 0.55, 0.6, 0.75, 1.0] {
            for dtmax in [60.0, 600.0] {
                let mut rng = Rng::new(4242);
                let (mut fail, mut deep, mut maxq) = (0, 0, 0.0_f64);
                for _ in 0..200 {
                    let n = 2 + rng.index(30);
                    let net = random_network(&mut rng, n);
                    let mut s = State {
                        eta: net
                            .volumes
                            .iter()
                            .map(|f| f.bottom() + rng.range(-0.5, 4.0))
                            .collect(),
                        q: vec![0.0; net.conduits.len()],
                        face_area: Vec::new(),
                        conduit_area: Vec::new(),
                    };
                    let src: Vec<f64> = (0..n)
                        .map(|_| {
                            if rng.unit() < 0.3 {
                                rng.range(0.0, 0.5)
                            } else {
                                0.0
                            }
                        })
                        .collect();
                    let opts = StepOptions {
                        theta,
                        experimental_theta: true,
                        momentum,
                        ..StepOptions::default()
                    };
                    for _ in 0..300 {
                        let dt = rng.range(1.0, dtmax).min(stable_dt(&net, &s, &opts, 0.9));
                        if step(&net, &mut s, &src, dt, &opts).is_err() {
                            fail += 1;
                            break;
                        }
                    }
                    if net
                        .volumes
                        .iter()
                        .zip(&s.eta)
                        .any(|(f, x)| *x < f.bottom() - 100.0)
                    {
                        deep += 1;
                    }
                    maxq = maxq.max(s.q.iter().fold(0.0_f64, |m, q| m.max(q.abs())));
                }
                println!(
                    "{momentum:?} theta {theta} dtmax {dtmax}: failures {fail}/200, deep-dry {deep}, max|q| {maxq:.2}"
                );
            }
        }
    }
}

#[test]
fn draining_to_a_boundary_balances() {
    let mut rng = Rng::new(33);
    for _ in 0..30 {
        let n = 2 + rng.index(15);
        let mut net = random_network(&mut rng, n);
        net.conduits.push(Conduit {
            from: End::Volume(0),
            to: End::Head(-1.0),
            section: Section::circular(0.8),
            length: 50.0,
            n: 0.013,
            z_from: net.volumes[0].bottom(),
            z_to: -1.0,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        });
        let mut s = State {
            eta: net
                .volumes
                .iter()
                .map(|f| f.bottom() + rng.range(0.5, 2.5))
                .collect(),
            q: vec![0.0; net.conduits.len()],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let v0: f64 = net
            .volumes
            .iter()
            .zip(&s.eta)
            .map(|(f, x)| f.volume(*x))
            .sum();
        // Full momentum through the Courant-limited driver: 4000 s in steps of at most 20 s.
        let rep = advance(
            &net,
            &mut s,
            &vec![0.0; n],
            4000.0,
            20.0,
            0.9,
            &StepOptions::default(),
        )
        .expect("advances");
        let out = -rep.boundary_inflow;
        let v1: f64 = net
            .volumes
            .iter()
            .zip(&s.eta)
            .map(|(f, x)| f.volume(*x))
            .sum();
        assert!(out > 0.0, "nothing drained");
        assert!(
            (v0 - v1 - out).abs() <= 1e-7 * (1.0 + v0),
            "{v0} - {v1} vs outflow {out}"
        );
    }
}

/// Manning normal depth by bisection, independent of the solver.
fn normal_depth(q: f64, d: f64, n: f64, s: f64) -> f64 {
    let flow = |y: f64| {
        let a = circle_area(d, y);
        a * (a / circle_perimeter(d, y)).powf(2.0 / 3.0) * s.sqrt() / n
    };
    let (mut lo, mut hi) = (1e-9 * d, 0.938 * d);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if flow(mid) < q { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

#[test]
fn a1d001_normal_depth_by_time_stepping() {
    // Benchmark1D2D A1D-001: ten 100 m, 1.0 m pipes at slope 0.002, n = 0.013, inverts from
    // 10.0 m down in 0.2 m steps, normal-depth outfall. Reference depths (drainage.py):
    // 0.252670, 0.480043, 0.764989 m for 0.15, 0.5, 1.0 m³/s.
    let (d, n, len, slope) = (1.0, 0.013, 100.0, 0.002);
    for (qin, reference) in [(0.15, 0.252_670), (0.5, 0.480_043), (1.0, 0.764_989)] {
        let yn = normal_depth(qin, d, n, slope);
        assert!(
            (yn - reference).abs() < 2e-6,
            "bisection {yn} vs reference {reference}"
        );
        let inverts: Vec<f64> = (0..10).map(|i| 10.0 - 0.2 * f64::from(i)).collect();
        let mut conduits: Vec<Conduit> = (0..10)
            .map(|i| Conduit {
                from: End::Volume(i),
                to: if i == 9 {
                    End::Head(8.0 + yn)
                } else {
                    End::Volume(i + 1)
                },
                section: Section::circular(d),
                length: len,
                n,
                z_from: inverts[i],
                z_to: inverts[i] - 0.2,
                flap_gate: false,
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            })
            .collect();
        conduits.shrink_to_fit();
        let volumes: Vec<VolumeFn> = (0..10)
            .map(|i| {
                let mut att = vec![(inverts[i], d, len)];
                if i > 0 {
                    att.push((inverts[i], d, len));
                }
                junction(inverts[i], 1.167, &att)
            })
            .collect();
        let net = Network {
            volumes,
            conduits,
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut src = vec![0.0; 10];
        src[0] = qin;
        let mut s = State {
            eta: inverts.clone(),
            q: vec![0.0; 10],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let mut steps = 0;
        loop {
            let before = s.eta.clone();
            step(&net, &mut s, &src, 10.0, &entrance()).expect("steps");
            steps += 1;
            let change = s
                .eta
                .iter()
                .zip(&before)
                .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
            if change < 1e-12 || steps > 20_000 {
                break;
            }
        }
        // The inflow manhole holds still water, which loses its velocity head entering the
        // first pipe (spec 3.1, entrance energy): it stands at the normal-flow energy
        // `y_n + u_n² / 2g`. Benchmark1D2D leaves that node unscored for this reason.
        let un = qin / circle_area(d, yn);
        let en = yn + un * un / (2.0 * 9.80665);
        for (i, (x, z)) in s.eta.iter().zip(&inverts).enumerate() {
            let exact = if i == 0 { en } else { yn };
            assert!(
                (x - z - exact).abs() < 1e-6,
                "Q {qin}: node {i} depth {} vs {exact}",
                x - z
            );
        }
        for q in &s.q {
            assert!((q - qin).abs() < 1e-9, "Q {qin}: link flow {q}");
        }
    }
}

#[test]
fn a1d002_surcharged_grade_line_by_time_stepping() {
    // Benchmark1D2D A1D-002: five 0.6 m pipes, 100 m, n = 0.013, slope 0.001, 0.3 m³/s, to an
    // outfall held at 101.5 m (invert 100.0 m). All pipes run full. Reference manhole depths
    // (drainage.surcharged_pipe): S0..S4.
    let reference = [
        2.193_601_74,
        2.054_881_39,
        1.916_161_04,
        1.777_440_69,
        1.638_720_35,
    ];
    let (d, n, len, qin) = (0.6, 0.013, 100.0, 0.3);
    let inverts: Vec<f64> = (0..5).map(|i| 100.5 - 0.1 * f64::from(i)).collect();
    let conduits: Vec<Conduit> = (0..5)
        .map(|i| Conduit {
            from: End::Volume(i),
            to: if i == 4 {
                End::Head(101.5)
            } else {
                End::Volume(i + 1)
            },
            section: Section::circular(d),
            length: len,
            n,
            z_from: inverts[i],
            z_to: inverts[i] - 0.1,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        })
        .collect();
    let volumes: Vec<VolumeFn> = (0..5)
        .map(|i| {
            let mut att = vec![(inverts[i], d, len)];
            if i > 0 {
                att.push((inverts[i], d, len));
            }
            junction(inverts[i], 1.167, &att)
        })
        .collect();
    let net = Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut src = vec![0.0; 5];
    src[0] = qin;
    let mut s = State {
        eta: vec![101.5; 5],
        q: vec![0.0; 5],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    for _ in 0..20_000 {
        let before = s.eta.clone();
        step(&net, &mut s, &src, 5.0, &entrance()).expect("steps");
        let change = s
            .eta
            .iter()
            .zip(&before)
            .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        if change < 1e-13 {
            break;
        }
    }
    // The inflow manhole holds still water, which loses the full pipe's velocity head entering
    // it (spec 3.1, entrance energy): S0 stands that much above the pipe's head there.
    let u = qin / circle_area(d, d);
    for i in 0..5 {
        let depth = s.eta[i] - inverts[i];
        let exact = reference[i] + if i == 0 { u * u / (2.0 * 9.80665) } else { 0.0 };
        assert!((depth - exact).abs() < 1e-7, "S{i}: {depth} vs {exact}");
    }
    for q in &s.q {
        assert!((q - qin).abs() < 1e-9, "flow {q}");
    }
}

#[test]
fn local_losses_raise_a_surcharged_grade_line() {
    // Benchmark1D2D A1D-002 with local losses on every pipe.
    // Benchmark1D2D A1D-002: five 0.6 m pipes, 100 m, n = 0.013, slope 0.001, 0.3 m³/s, to an
    // outfall held at 101.5 m (invert 100.0 m). All pipes run full. Reference manhole depths
    // (drainage.surcharged_pipe): S0..S4.
    let reference = [
        2.193_601_74,
        2.054_881_39,
        1.916_161_04,
        1.777_440_69,
        1.638_720_35,
    ];
    let (d, n, len, qin) = (0.6, 0.013, 100.0, 0.3);
    let inverts: Vec<f64> = (0..5).map(|i| 100.5 - 0.1 * f64::from(i)).collect();
    let conduits: Vec<Conduit> = (0..5)
        .map(|i| Conduit {
            from: End::Volume(i),
            to: if i == 4 {
                End::Head(101.5)
            } else {
                End::Volume(i + 1)
            },
            section: Section::circular(d),
            length: len,
            n,
            z_from: inverts[i],
            z_to: inverts[i] - 0.1,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Losses {
                entry: 0.5,
                exit: 1.0,
                avg: 0.3,
            },
            friction: Default::default(),
        })
        .collect();
    let volumes: Vec<VolumeFn> = (0..5)
        .map(|i| {
            let mut att = vec![(inverts[i], d, len)];
            if i > 0 {
                att.push((inverts[i], d, len));
            }
            junction(inverts[i], 1.167, &att)
        })
        .collect();
    let net = Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut src = vec![0.0; 5];
    src[0] = qin;
    let mut s = State {
        eta: vec![101.5; 5],
        q: vec![0.0; 5],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    for _ in 0..20_000 {
        let before = s.eta.clone();
        step(&net, &mut s, &src, 5.0, &StepOptions::default()).expect("steps");
        let change = s
            .eta
            .iter()
            .zip(&before)
            .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        if change < 1e-13 {
            break;
        }
    }
    // Each full pipe loses `(K_entry + K_exit + K_avg) u²/2g` on top of its friction (spec 3.1;
    // EPA SWMM's dq5), the same at both ends and the middle of a full pipe: each manhole
    // stands that much higher for every pipe below it.
    let u = qin / circle_area(d, d);
    let loss = 1.8 * u * u / (2.0 * 9.80665);
    for i in 0..5 {
        let depth = s.eta[i] - inverts[i];
        #[allow(clippy::cast_precision_loss)]
        let exact = reference[i] + (5 - i) as f64 * loss;
        assert!((depth - exact).abs() < 1e-7, "S{i}: {depth} vs {exact}");
    }
    for q in &s.q {
        assert!((q - qin).abs() < 1e-9, "flow {q}");
    }
}

#[test]
fn a1d005_backwater_through_manholes() {
    // Benchmark1D2D A1D-005: twenty 1.2 m pipes, 50 m, n = 0.013, slope 0.001, 0.6 m³/s, to an
    // outfall held at 21.0 m (invert 20.0 m): an M1 profile. Reference manhole depths M0..M19
    // (drainage.backwater, DOP853 to 1e-11). Full momentum; spec 4.3 records the measured
    // errors of the alternatives (up to 24 mm).
    let reference = [
        0.593_287_66,
        0.594_561_87,
        0.596_408_15,
        0.599_060_56,
        0.602_826_41,
        0.608_089_33,
        0.615_295_88,
        0.624_918_51,
        0.637_395_11,
        0.653_058_42,
        0.672_079_92,
        0.694_449_47,
        0.719_995_53,
        0.748_432_24,
        0.779_413_06,
        0.812_575_49,
        0.847_570_92,
        0.884_080_15,
        0.921_818_47,
        0.960_533_68,
    ];
    let (d, n, len, qin) = (1.2, 0.013, 50.0, 0.6);
    let inverts: Vec<f64> = (0..20).map(|i| 21.0 - 0.05 * f64::from(i)).collect();
    let conduits: Vec<Conduit> = (0..20)
        .map(|i| Conduit {
            from: End::Volume(i),
            to: if i == 19 {
                End::Head(21.0)
            } else {
                End::Volume(i + 1)
            },
            section: Section::circular(d),
            length: len,
            n,
            z_from: inverts[i],
            z_to: inverts[i] - 0.05,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        })
        .collect();
    let volumes: Vec<VolumeFn> = (0..20)
        .map(|i| {
            let mut att = vec![(inverts[i], d, len)];
            if i > 0 {
                att.push((inverts[i], d, len));
            }
            junction(inverts[i], 1.167, &att)
        })
        .collect();
    let net = Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut src = vec![0.0; 20];
    src[0] = qin;
    // Measured 0.30 mm with the end-area form of Stage 1a and 0.59 mm with the upwind form of
    // Stage 1b, which takes each node's momentum flux from the conduit upstream of it, half a
    // segment back (first order); the case README expects a link-node model within a few
    // millimetres (docs/results/stage1b-conduit-upwind.md).
    for (advection, bound) in [
        (ConduitAdvection::EndAreas, 0.5e-3),
        (ConduitAdvection::Upwind, 0.6e-3),
    ] {
        let opts = StepOptions {
            conduit_advection: advection,
            entrance_energy: true,
            ..StepOptions::default()
        };
        let mut s = State {
            eta: inverts.iter().map(|z| z + 0.7).collect(),
            q: vec![0.0; 20],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        for _ in 0..4000 {
            let before = s.eta.clone();
            advance(&net, &mut s, &src, 50.0, 5.0, 0.9, &opts).expect("advances");
            let change = s
                .eta
                .iter()
                .zip(&before)
                .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
            if change < 1e-12 {
                break;
            }
        }
        // Under upwind advection the inflow manhole holds still water, which loses its
        // velocity head entering M0's pipe (spec 3.1, entrance energy): it stands at the
        // energy `y + u² / 2g` of the profile's first depth. Benchmark1D2D's reference is the
        // pipe's depth there, which the end-area form, with no entrance, takes for the node.
        let exact = |i: usize| {
            let y = reference[i];
            if i == 0 && advection == ConduitAdvection::Upwind {
                let u = qin / circle_area(d, y);
                y + u * u / (2.0 * 9.80665)
            } else {
                y
            }
        };
        let worst = (0..20).fold(0.0_f64, |m, i| {
            m.max((s.eta[i] - inverts[i] - exact(i)).abs())
        });
        assert!(
            worst < bound,
            "{advection:?}: worst manhole depth error {:.3} mm",
            1000.0 * worst
        );
        // Steady state is declared when levels change by under 1e-12 m per 50 s; flows are then
        // settled to about 1e-9 m³/s.
        for q in &s.q {
            assert!((q - qin).abs() < 1e-8, "flow {q}");
        }
    }
}

/// A conduit's advection at a nearly dry end (spec 4.3). A large storage, 1 mm deep, is
/// joined by a pipe to a fixed head 0.3 m above its floor. Backflow must fill it: an end below
/// critical depth passes the flow at critical depth. With `Q²/A` at the raw 1 mm depth, the
/// momentum flux held the flow out of the storage, uphill into the head, and the storage
/// stayed dry (found on an EPA SWMM deck with a 75 m² unit).
#[test]
fn backflow_fills_a_nearly_dry_storage() {
    let (head, z_out) = (0.3048, -0.3048);
    let net = Network {
        volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, 75.0))],
        conduits: vec![Conduit {
            from: End::Volume(0),
            to: End::Head(head),
            section: Section::circular(0.4572),
            length: 122.0,
            n: 0.013,
            z_from: 0.0,
            z_to: z_out,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        }],
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut s = State {
        eta: vec![0.001],
        q: vec![0.0],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    let opts = StepOptions::default();
    let mut highest = 0.0_f64;
    for _ in 0..360 {
        let below = s.eta[0] < head;
        step(&net, &mut s, &[0.0], 5.0, &opts).expect("steps");
        // While the storage is below the head, flow out of it would run uphill. Once it is
        // above, the inertia of the pipe's flow may carry it on (a U-tube swing).
        if below && highest < head {
            assert!(s.q[0] <= 0.0, "flow out of the storage, uphill: {}", s.q[0]);
        }
        highest = highest.max(s.eta[0]);
    }
    // It reached the head, and after 30 minutes it is within 5 cm of it.
    assert!(highest >= head, "highest storage level {highest}");
    assert!((s.eta[0] - head).abs() < 0.05, "storage level {}", s.eta[0]);
}

/// EPA SWMM's normal flow limit (spec 8, SWMM 5 compatibility mode). A steep pipe between two
/// large tanks, carrying twice its normal flow at the upstream depth, carries that normal flow
/// after one step when a test of the rule applies, and keeps more otherwise (dwflow.c,
/// checkNormalFlow).
#[test]
fn normal_flow_limit_caps_a_steep_pipe_at_its_upstream_normal_flow() {
    use inundate_hydraulics::step::NormalFlowLimit::{Both, Froude, Slope};
    let d = 0.6;
    let (n, len, drop, g): (f64, f64, f64, f64) = (0.013, 100.0, 2.0, 9.80665);
    let section = Section::circular(d);
    let h1 = 0.2;
    let a = section.area(h1);
    let q_norm = (drop / len).sqrt() / n * a * (a / section.perimeter(h1)).powf(2.0 / 3.0);
    let q0 = 2.0 * q_norm;
    // At twice the normal flow the upstream end is supercritical, so the Froude test applies.
    let froude = (q0 / a) / (g * a / section.top_width(h1)).sqrt();
    assert!(froude > 1.0, "Froude {froude}");
    let run = |h2: f64, rule| {
        let net = Network {
            volumes: vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 1.0e6)),
                VolumeFn::Prismatic(Prismatic::new(-drop, 1.0e6)),
            ],
            conduits: vec![Conduit {
                from: End::Volume(0),
                to: End::Volume(1),
                section: section.clone(),
                length: len,
                n,
                z_from: 0.0,
                z_to: -drop,
                flap_gate: false,
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            }],
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![h1, -drop + h2],
            q: vec![q0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        // The rule as `--swmm5` runs it, where EPA SWMM's conduit has no entrance energy
        // (spec 8): a still tank above a steep pipe would otherwise hold it at the
        // entrance's critical flow, below this normal flow (spec 3.1).
        let opts = StepOptions {
            normal_flow_limit: rule,
            entrance_energy: false,
            ..StepOptions::default()
        };
        step(&net, &mut s, &[0.0, 0.0], 0.1, &opts).expect("step");
        s.q[0]
    };
    let capped = |q: f64| (q - q_norm).abs() < 1e-6 * q_norm;
    // Downstream deeper than upstream: the slope test applies.
    for rule in [Slope, Both] {
        assert!(capped(run(0.4, Some(rule))), "{rule:?}");
    }
    // Downstream shallower: only the Froude test applies.
    for rule in [Froude, Both] {
        assert!(capped(run(0.1, Some(rule))), "{rule:?}");
    }
    assert!(!capped(run(0.1, Some(Slope))));
    assert!(run(0.4, None) > 1.5 * q_norm);
}

/// `--swmm5` conduit momentum: one step reproduces EPA SWMM 5's update
/// (`dwflow.c`, `dwflow_findConduitFlow`, transcribed here term by term) with `Q^n` as the
/// iterate, at a Froude number between 1/2 and 1 so that the upstream weighting is partial,
/// and with `INERTIAL_DAMPING NONE` as in EXTRAN Example 1 (spec 8).
#[test]
fn swmm_momentum_reproduces_epa_swmm_conduit_update() {
    let (d, len, n, g, dt): (f64, f64, f64, f64, f64) = (1.0, 100.0, 0.013, 9.80665, 5.0);
    let section = Section::circular(d);
    let (z1, z2) = (1.0, 0.5);
    let (h1, h2) = (1.6, 1.05); // end depths 0.6 and 0.55
    let a_old = 0.40;
    let big = 1.0e12; // node areas so large that the levels do not move in one step
    let net = Network {
        volumes: vec![
            VolumeFn::Prismatic(Prismatic::new(z1, big)),
            VolumeFn::Prismatic(Prismatic::new(z2, big)),
        ],
        conduits: vec![Conduit {
            from: End::Volume(0),
            to: End::Volume(1),
            section,
            length: len,
            n,
            z_from: z1,
            z_to: z2,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        }],
        structures: Vec::new(),
        faces: Vec::new(),
    };
    // EPA SWMM's terms, with SI gravity and roughness factor g n².
    let (y1, y2) = (h1 - z1, h2 - z2);
    let ym = 0.5 * (y1 + y2);
    let (a1, a2, am) = (circle_area(d, y1), circle_area(d, y2), circle_area(d, ym));
    let (r1, rm) = (a1 / circle_perimeter(d, y1), am / circle_perimeter(d, ym));
    let wm = 2.0 * (ym * (d - ym)).sqrt();
    let q_old = 0.75 * am * (g * am / wm).sqrt(); // Froude 0.75 at mid-section
    let v = q_old / am;
    let fr = v / (g * am / wm).sqrt();
    let sigma_fr = 2.0 * (1.0 - fr);
    let rho = sigma_fr; // flowing forwards, not full, h1 ≥ h2
    let (aw, rw) = (a1 + (am - a1) * rho, r1 + (rm - r1) * rho);
    let sigma = 1.0; // INERTIAL_DAMPING NONE
    let dq1 = dt * g * n * n / rw.powf(4.0 / 3.0) * v.abs();
    let dq2 = dt * g * aw * (h2 - h1) / len;
    let dq3 = 2.0 * v * (am - a_old) * sigma;
    let dq4 = dt * v * v * (a2 - a1) / len * sigma;
    let expected = (q_old - dq2 + dq3 + dq4) / (1.0 + dq1);

    let mut s = State {
        eta: vec![h1, h2],
        q: vec![q_old],
        face_area: Vec::new(),
        conduit_area: vec![a_old],
    };
    let opts = StepOptions {
        swmm_momentum: true,
        conduit_damping: false,
        ..StepOptions::default()
    };
    step(&net, &mut s, &[0.0, 0.0], dt, &opts).expect("step");
    assert!(
        (s.q[0] - expected).abs() < 1e-9 * expected,
        "{} vs {expected}",
        s.q[0]
    );
    // The mid-section area is kept as the next step's `aOld`.
    assert_eq!(s.conduit_area, vec![am]);
    // The default engine keeps no conduit areas.
    let mut s = State {
        eta: vec![h1, h2],
        q: vec![q_old],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    step(&net, &mut s, &[0.0, 0.0], dt, &StepOptions::default()).expect("step");
    assert!(s.conduit_area.is_empty());
}

/// `--swmm5` end conditions (EPA SWMM 5's `getFlowClass` and `findSurfArea`; spec 8). A
/// conduit dropping into a junction through an offset sees the lesser of critical and normal
/// depth at that end whenever the junction is lower, so its flow does not depend on how much
/// lower; without the offset it does. And a conduit whose upstream head is below its
/// downstream invert, with that end dry, carries nothing.
#[test]
fn swmm_end_conditions_hold_an_offset_end_at_critical_depth() {
    let (d, len, n) = (1.0, 100.0, 0.013);
    let big = 1.0e12;
    let net = |z_to: f64, node_to: f64, z_from: f64| Network {
        volumes: vec![
            VolumeFn::Prismatic(Prismatic::new(z_from, big)),
            VolumeFn::Prismatic(Prismatic::new(node_to, big)),
        ],
        conduits: vec![Conduit {
            from: End::Volume(0),
            to: End::Volume(1),
            section: Section::circular(d),
            length: len,
            n,
            z_from,
            z_to,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        }],
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let opts = StepOptions {
        swmm_momentum: true,
        ..StepOptions::default()
    };
    let run = |net: &Network, eta: [f64; 2], q0: f64| {
        let mut s = State {
            eta: eta.to_vec(),
            q: vec![q0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        step(net, &mut s, &[0.0, 0.0], 1.0, &opts).expect("step");
        s.q[0]
    };
    let q0 = 0.3;
    // Offset of 0.5 m at the downstream end: the junction's level, from dry to a few
    // centimetres into the pipe (below critical depth for 0.3 m³/s), leaves the flow alone.
    let offset = net(0.5, 0.0, 1.0);
    let flows: Vec<f64> = [0.2, 0.52, 0.55]
        .iter()
        .map(|&lv| run(&offset, [1.4, lv], q0))
        .collect();
    assert!(flows[0] > 0.0);
    for f in &flows[1..] {
        assert!((f - flows[0]).abs() < 1e-9 * flows[0], "{flows:?}");
    }
    // No offset: the downstream level counts.
    let flush = net(0.5, 0.5, 1.0);
    let (a, b) = (run(&flush, [1.4, 0.52], q0), run(&flush, [1.4, 0.55], q0));
    assert!((a - b).abs() > 1e-4 * a, "{a} {b}");
    // DN_DRY: upstream head (0.3 m) below the downstream invert (0.5 m), downstream end dry.
    let adverse = net(0.5, -1.0, 0.0);
    assert_eq!(run(&adverse, [0.3, -0.9], 0.1), 0.0);
}

/// `--swmm5` Courant limit (spec 4.4, 8). EPA SWMM's update clamps each end's depth at full, so
/// a pipe surcharged at one end only has a mid-section area below full and a velocity above
/// `Q / A_full`. The limit takes the velocity from that same area: a step at the limit passes
/// the step's own check. It took the area at the mean of the unclamped end depths (full here),
/// and Bellinge's 2012 storm stopped with Courant number 1.010.
#[test]
fn swmm_courant_limit_uses_swmm_mid_area() {
    let d = 0.2;
    let net = Network {
        volumes: vec![
            VolumeFn::Prismatic(Prismatic::new(0.0, 1.0e6)),
            VolumeFn::Prismatic(Prismatic::new(-0.1, 1.0e6)),
        ],
        conduits: vec![Conduit {
            from: End::Volume(0),
            to: End::Volume(1),
            section: Section::circular(d),
            length: 10.0,
            n: 0.013,
            z_from: 0.0,
            z_to: -0.1,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        }],
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let opts = StepOptions {
        swmm_momentum: true,
        ..StepOptions::default()
    };
    // Upstream end surcharged (0.27 m on a 0.2 m pipe), downstream end 0.17 m deep.
    let s0 = State {
        eta: vec![0.27, 0.07],
        q: vec![0.07],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    let dt = stable_dt(&net, &s0, &opts, 1.0);
    let full = Section::circular(d).area(d);
    assert!(
        dt < 10.0 * full / 0.07,
        "the limit sees the clamped area: {dt}"
    );
    let mut s = s0.clone();
    let r = step(&net, &mut s, &[0.0, 0.0], dt, &opts).expect("a step at the limit passes");
    assert!(r.max_courant <= 1.0 + 1e-12, "{}", r.max_courant);
}

/// Conduit advection on a chain of segments (spec 4.3): EXTRAN Example 1's outfall channel
/// (conduit 1030: triangular, 3:1 sides, 4500 ft at a 0.26 % slope, n = 0.016) in ten
/// segments, carrying a steady 122 cfs to a free outfall (held at critical depth), from
/// normal depth everywhere. The flow is subcritical (Froude 0.85 at normal depth), and its
/// steady state is normal depth upstream with a drawdown to critical depth at the outfall.
/// - Upwinded node fluxes reach that steady state, at normal depth upstream, with the inflow
///   node at the normal-flow energy.
/// - The Stage 1a end-area form, a centred difference along the chain, without damping
///   (`INERTIAL_DAMPING NONE`, as in EXTRAN), does not: the flow oscillates
///   (`docs/results/stage1b-conduit-upwind.md`).
#[test]
fn upwinded_conduit_advection_keeps_a_near_critical_chain_steady() {
    let ft = 0.3048;
    let section = Section::Trapezoid {
        bottom: 0.0,
        left: 3.0,
        right: 3.0,
        depth: 9.0 * ft,
        closed: false,
    };
    let (segments, length, n) = (10, 4500.0 * ft, 0.016);
    let drop = 11.7 * ft;
    let q_in = 122.0 * ft * ft * ft;
    let seg = length / segments as f64;
    let slope = drop / length;
    let yn = section_normal_depth(&section, n, slope, q_in);
    let yc = critical_depth(&section, q_in, 9.80665);
    let z = |i: usize| drop * (1.0 - i as f64 / segments as f64);
    let shaft = 12.557 * ft * ft;
    let volumes: Vec<VolumeFn> = (0..segments)
        .map(|i| {
            let mut parts = vec![section.volume_fn(z(i), 0.5 * seg)];
            if i == 0 {
                parts.push(VolumeFn::Prismatic(Prismatic::new(z(0), shaft)));
            } else {
                parts.push(section.volume_fn(z(i), 0.5 * seg));
            }
            VolumeFn::Sum(parts.into())
        })
        .collect();
    let conduits = (0..segments)
        .map(|i| Conduit {
            from: End::Volume(i),
            to: if i + 1 < segments {
                End::Volume(i + 1)
            } else {
                End::Head(yc) // a free outfall: critical depth
            },
            section: section.clone(),
            length: seg,
            n,
            z_from: z(i),
            z_to: z(i + 1),
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        })
        .collect();
    let net = Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut sources = vec![0.0; segments];
    sources[0] = q_in;
    let run = |scheme, upwind_area| {
        let opts = StepOptions {
            conduit_advection: scheme,
            conduit_damping: false,
            upwind_area,
            entrance_energy: true,
            ..StepOptions::default()
        };
        let mut s = State {
            eta: (0..segments).map(|i| z(i) + yn).collect(),
            q: vec![q_in; segments],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..1080 {
            step(&net, &mut s, &sources, 10.0, &opts).expect("step");
            if k >= 720 {
                lo = lo.min(s.q[segments - 1]);
                hi = hi.max(s.q[segments - 1]);
            }
        }
        (lo / q_in, hi / q_in, s.eta[0] - z(0))
    };
    let (lo, hi, y0) = run(ConduitAdvection::Upwind, true);
    assert!(lo > 0.999 && hi < 1.001, "upwind: Q/Q_in from {lo} to {hi}");
    // The inflow node's shaft holds still water, which loses its velocity head entering the
    // channel (spec 3.1, entrance energy): it stands at the normal-flow energy.
    let un = q_in / section.area(yn);
    let en = yn + un * un / (2.0 * 9.80665);
    assert!(
        (y0 - en).abs() < 1e-3,
        "upwind: upstream depth {y0} against normal-flow energy {en}"
    );
    // The Stage 1a centred form oscillates with the mean of the end depths as the flow area
    // (spec 4.3). With the area upwinded above Froude 1/2 (spec 3.1) it is steady as well.
    let (lo, hi, _) = run(ConduitAdvection::EndAreas, false);
    assert!(hi - lo > 0.1, "end areas: Q/Q_in from {lo} to {hi}");
    let (lo, hi, _) = run(ConduitAdvection::EndAreas, true);
    assert!(
        lo > 0.999 && hi < 1.001,
        "end areas, upwinded area: Q/Q_in from {lo} to {hi}"
    );
}

/// Depth along a circular pipe of diameter `d` carrying `q` steadily, pressurized at its
/// downstream end (`head` above the outlet invert) and free upstream: the semi-analytic
/// reference of `surcharged_reach_meets_a_free_surface_profile`. Downstream of the point
/// where the grade line meets the crown the pipe is full and the grade line falls at the
/// full-pipe friction slope; upstream of it the free-surface (M1) profile
/// `dy/dx = (S₀ − S_f) / (1 − Fr²)` is integrated by fourth-order Runge–Kutta in 1 cm steps,
/// from the crown. `s` is the distance upstream of the outlet. Geometry is the circle's own,
/// independent of `Section`.
fn mixed_flow_depth(d: f64, n: f64, s0: f64, q: f64, head: f64, s: f64) -> f64 {
    let g = 9.81;
    let geom = |y: f64| {
        let th = 2.0 * (1.0 - 2.0 * y / d).acos();
        let a = d * d / 8.0 * (th - th.sin());
        (a, d * th / 2.0, d * (th / 2.0).sin())
    };
    let a_full = std::f64::consts::PI * d * d / 4.0;
    let sf_full = (q * n / (a_full * (d / 4.0).powf(2.0 / 3.0))).powi(2);
    let s_crown = (head - d) / (s0 - sf_full);
    if s <= s_crown {
        return head - (s0 - sf_full) * s;
    }
    let slope = |y: f64| {
        let (a, p, t) = geom(y);
        let sf = (q * n / (a * (a / p).powf(2.0 / 3.0))).powi(2);
        -(s0 - sf) / (1.0 - q * q * t / (g * a * a * a))
    };
    let (mut y, mut x) = (d - 1e-9, s_crown);
    while x < s - 1e-12 {
        let h = (s - x).min(0.01);
        let k1 = slope(y);
        let k2 = slope(y + 0.5 * h * k1);
        let k3 = slope(y + 0.5 * h * k2);
        let k4 = slope(y + h * k3);
        y += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        x += h;
    }
    y
}

#[test]
fn surcharged_reach_meets_a_free_surface_profile() {
    // 2 km of 1.0 m pipe at slope 0.001, n = 0.013, carrying 0.6 m³/s to an outlet held 1.5 m
    // above its invert. The full-pipe friction slope is 6.26e-4, so the grade line meets the
    // crown 1337.8 m upstream of the outlet, and an M1 profile rises from there to the inlet
    // (docs/results/stage1b-surcharge-transition.md). 80 segments of 25 m.
    let (d, n, s0, qin, head, total, nseg) = (1.0, 0.013, 0.001, 0.6, 1.5, 2000.0, 80);
    let len = total / f64::from(nseg);
    let nseg = nseg as usize;
    let inverts: Vec<f64> = (0..nseg).map(|i| 10.0 - s0 * len * i as f64).collect();
    let conduits: Vec<Conduit> = (0..nseg)
        .map(|i| Conduit {
            from: End::Volume(i),
            to: if i == nseg - 1 {
                End::Head(10.0 - s0 * total + head)
            } else {
                End::Volume(i + 1)
            },
            section: Section::circular(d),
            length: len,
            n,
            z_from: inverts[i],
            z_to: inverts[i] - s0 * len,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        })
        .collect();
    let volumes: Vec<VolumeFn> = (0..nseg)
        .map(|i| {
            let mut att = vec![(inverts[i], d, len)];
            if i > 0 {
                att.push((inverts[i], d, len));
            }
            junction(inverts[i], 1.167, &att)
        })
        .collect();
    let net = Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut src = vec![0.0; nseg];
    src[0] = qin;
    let mut s = State {
        eta: inverts.iter().map(|z| z + 0.8).collect(),
        q: vec![0.0; nseg],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    // Steady (levels changing by under 1e-10 m per 50 s) after about 580 calls. The run goes
    // on to 1400: at call 1325 the nested Newton iteration used to stall at the edge of its
    // tolerance in the pressurized reach (spec 5.2.1, the inner fraction).
    for _ in 0..1400 {
        advance(&net, &mut s, &src, 50.0, 5.0, 0.9, &entrance()).expect("advances");
    }
    let (mut free, mut full) = (0.0_f64, 0.0_f64);
    for i in 0..nseg {
        let x = total - len * i as f64;
        let mut exact = mixed_flow_depth(d, n, s0, qin, head, x);
        // The inlet manhole holds still water, which loses its velocity head entering the
        // first pipe (spec 3.1, entrance energy): it stands at the profile's energy there.
        if i == 0 {
            let u = qin / circle_area(d, exact);
            exact += u * u / (2.0 * 9.80665);
        }
        let err = (s.eta[i] - inverts[i] - exact).abs();
        if s.eta[i] - inverts[i] > d {
            full = full.max(err);
        } else {
            free = free.max(err);
        }
    }
    // Measured 0.82 mm on the free surface (worst at the inlet; first order in the segment
    // length: 2.93 mm at 100 m, 1.32 mm at 50 m) and 0.0005 mm in the pressurized reach.
    // With the inlet's entrance energy the inlet is 0.71 mm from its energy, still the worst.
    assert!(
        free < 0.9e-3,
        "free-surface depth error {:.3} mm",
        1000.0 * free
    );
    assert!(
        full < 1e-6,
        "pressurized head error {:.4} mm",
        1000.0 * full
    );
    for q in &s.q {
        assert!((q - qin).abs() < 1e-8, "flow {q}");
    }
}

/// A film on a head-of-line conduit with a free drop sets no Courant limit (spec 4.4). From
/// the Bellinge shakedown (2020-08-26 event): CIRCULAR 0.2 m, 34.8 m long, falling 1.19 m, a
/// film of 3.2e-13 m at its upstream end carrying 2.6e-9 m³/s into a dry outlet node. `q / A`
/// at the mean depth was 7e10 m/s: the step was cut to 2.8e-9 s and then refused.
#[test]
fn a_conduit_film_does_not_limit_the_time_step() {
    let (d, len, z_up, z_dn) = (0.2, 34.8, 1.19, 0.0);
    let net = Network {
        volumes: vec![
            junction(z_up, 1.0, &[(z_up, d, len)]),
            junction(z_dn - 1.18, 1.0, &[(z_dn, d, len)]),
        ],
        conduits: vec![Conduit {
            from: End::Volume(0),
            to: End::Volume(1),
            section: Section::circular(d),
            length: len,
            n: 0.013,
            z_from: z_up,
            z_to: z_dn,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        }],
        structures: Vec::new(),
        faces: Vec::new(),
    };
    for adv in [ConduitAdvection::Upwind, ConduitAdvection::EndAreas] {
        let opts = StepOptions {
            conduit_advection: adv,
            ..StepOptions::default()
        };
        let mut s = State {
            eta: vec![z_up + 3.2e-13, z_dn - 1.18],
            q: vec![2.6e-9],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        assert_eq!(stable_dt(&net, &s, &opts, 0.9), f64::INFINITY, "{adv:?}");
        let v0: f64 = (0..2).map(|i| net.volumes[i].volume(s.eta[i])).sum();
        let rep = advance(&net, &mut s, &[0.0, 0.0], 60.0, 1.0, 0.9, &opts)
            .unwrap_or_else(|e| panic!("{adv:?}: {e:?}"));
        assert_eq!(rep.courant_limited, 0, "{adv:?}");
        let v1: f64 = (0..2).map(|i| net.volumes[i].volume(s.eta[i])).sum();
        // Within the solver's volume tolerance, 1e-12 m of level over 1 m² of shaft: the whole
        // film, 3.2e-13 m³, is below it.
        assert!((v1 - v0).abs() <= 1e-12, "{adv:?}: volume {v0} -> {v1}");
        assert!(
            s.q[0].is_finite() && s.q[0].abs() <= 2.6e-9,
            "{adv:?}: q {}",
            s.q[0]
        );
    }
}

/// `∫₀ʰ A dy` for a circle of diameter `d`, by the midpoint rule; full area above the crown.
fn circle_moment(d: f64, h: f64) -> f64 {
    let n = 200_000;
    let y = h.min(d);
    #[allow(clippy::cast_precision_loss)]
    let w = y / n as f64;
    #[allow(clippy::cast_precision_loss)]
    let partial: f64 = (0..n)
        .map(|i| circle_area(d, (i as f64 + 0.5) * w))
        .sum::<f64>()
        * w;
    partial + circle_area(d, d) * (h - y)
}

/// A pressurization front (spec 4.1, conduit pressure area). A horizontal, frictionless
/// 1 m pipe 600 m long holds still water 0.5 m deep against a dead end, and a fixed level of
/// 1.5 m is applied at its entrance. A full column then advances at a constant speed `c`
/// behind a jump to the still water. Mass across the jump: `Q = c (A_f − A_0)`. Momentum over
/// the pipe, whose momentum `Q x_f` grows at `Q c`: `Q c = β Q²/A_f + g (I(H) − I(y_0))`,
/// `I` the hydrostatic force over `ρ g`, `β` 1 with advection and 0 without. The solution is
/// self-similar, so the front at 80 s on 5 m conduits stands for the limit of refinement.
#[test]
fn a_pressurization_front_conserves_momentum() {
    let (d, y0, head, total, seg, dt) = (1.0, 0.5, 1.5, 600.0, 5.0, 0.25);
    let g = StepOptions::default().g;
    let (af, a0) = (circle_area(d, d), circle_area(d, y0));
    let force = circle_moment(d, head) - circle_moment(d, y0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let nseg = (total / seg) as usize;
    let net = Network {
        volumes: (0..nseg)
            .map(|i| {
                // Half of each attached conduit; no shaft, so a full node holds no more.
                let ends = if i + 1 < nseg { 2 } else { 1 };
                VolumeFn::Sum(
                    vec![VolumeFn::Circular(Circular::new(0.0, d, 0.5 * seg)); ends].into(),
                )
            })
            .collect(),
        conduits: (0..nseg)
            .map(|i| Conduit {
                from: if i == 0 {
                    End::Head(head)
                } else {
                    End::Volume(i - 1)
                },
                to: End::Volume(i),
                section: Section::circular(d),
                length: seg,
                n: 0.0,
                z_from: 0.0,
                z_to: 0.0,
                flap_gate: false,
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            })
            .collect(),
        structures: Vec::new(),
        faces: Vec::new(),
    };
    for momentum in [Momentum::LocalInertial, Momentum::Full] {
        // With advection: (A_f/(A_f − A_0) − 1) Q²/A_f = g ΔI, so Q² = g ΔI (A_f − A_0) A_f / A_0.
        let q_exact = match momentum {
            Momentum::LocalInertial => (g * force * (af - a0)).sqrt(),
            Momentum::Full => (g * force * (af - a0) * af / a0).sqrt(),
        };
        let c_exact = q_exact / (af - a0);
        let opts = StepOptions {
            momentum,
            conduit_damping: false,
            ..StepOptions::default()
        };
        let mut s = State {
            eta: vec![y0; nseg],
            q: vec![0.0; nseg],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let src = vec![0.0; nseg];
        let front = |s: &State| {
            let v: f64 = (0..nseg).map(|i| net.volumes[i].volume(s.eta[i])).sum();
            (v - a0 * total) / (af - a0)
        };
        advance(&net, &mut s, &src, 60.0, dt, 0.9, &opts).unwrap();
        let x60 = front(&s);
        advance(&net, &mut s, &src, 20.0, dt, 0.9, &opts).unwrap();
        let speed = (front(&s) - x60) / 20.0;
        let q_err = s.q[0] / q_exact - 1.0;
        let c_err = speed / c_exact - 1.0;
        assert!(
            q_err.abs() < 4e-3,
            "{momentum:?}: Q {} against {q_exact}",
            s.q[0]
        );
        assert!(
            c_err.abs() < 6e-3,
            "{momentum:?}: c {speed} against {c_exact}"
        );
        // The full column is still: every conduit behind the front carries the same flow.
        assert!(
            (s.q[nseg / 4] - s.q[0]).abs() < 1e-9 * q_exact,
            "{momentum:?}"
        );
    }
}

/// A dead-end branch off a flowing sewer stays dry when the sewer's level stays below the
/// branch's far invert (spec 4.3, `docs/results/node-flux-share.md`). A 0.6 m sewer carries
/// 0.2 m³/s through junction 1, from which a 0.15 m pipe rises to a manhole whose invert the
/// sewer's water never reaches (the branch falls 0.4 m from the manhole to the sewer's
/// invert): as G72F111 on Bellinge, where every conduit at a node once
/// took the node's whole momentum flux, and the through-flow pushed water up the branch.
#[test]
fn a_dead_end_branch_takes_no_through_flow_momentum() {
    let (d, len, n) = (0.6, 50.0, 0.013);
    let z = [1.0, 0.75, 0.5];
    let z_dead = z[1] + 0.4;
    let q_in = 0.2;
    let sewer = |a: usize, b: End, z_to: f64| Conduit {
        from: End::Volume(a),
        to: b,
        section: Section::circular(d),
        length: len,
        n,
        z_from: z[a],
        z_to,
        flap_gate: false,
        closed: false,
        inlet_control: None,
        losses: Default::default(),
        friction: Default::default(),
    };
    let yn = section_normal_depth(&Section::circular(d), n, 0.005, q_in);
    let conduits = vec![
        sewer(0, End::Volume(1), z[1]),
        sewer(1, End::Head(z[2] + yn), z[2]),
        Conduit {
            from: End::Volume(2),
            to: End::Volume(1),
            section: Section::circular(0.15),
            length: 20.0,
            n,
            z_from: z_dead,
            z_to: z[1],
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        },
    ];
    let volumes = vec![
        junction(z[0], 1.0, &[(z[0], d, len)]),
        junction(
            z[1],
            1.0,
            &[(z[1], d, len), (z[1], d, len), (z[1], 0.15, 20.0)],
        ),
        junction(z_dead, 1.0, &[(z_dead, 0.15, 20.0)]),
    ];
    let net = Network {
        volumes,
        conduits,
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let opts = StepOptions {
        conduit_damping: false,
        ..StepOptions::default()
    };
    let mut s = State {
        eta: vec![z[0] + yn, z[1] + yn, z_dead],
        // A small flow up the branch, as a wave or a filling leaves: the earlier method
        // stacked 1.64 m in the dead end from it.
        q: vec![q_in, q_in, -1e-4],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    assert!(z[1] + yn < z_dead - 0.1, "normal depth {yn}");
    let sources = [q_in, 0.0, 0.0];
    let mut deepest: f64 = 0.0;
    for _ in 0..1200 {
        step(&net, &mut s, &sources, 1.0, &opts).expect("step");
        deepest = deepest.max(s.eta[2] - z_dead);
    }
    assert!(deepest < 1e-6, "dead-end manhole reached {deepest} m");
    assert!(
        s.eta[1] < z_dead,
        "junction level {} above the dead end",
        s.eta[1]
    );
}

/// A pipe that rises to a lip passes no water while no level reaches the lip (spec 4.2). A
/// 10 m² basin holds water 1 m deep; a 0.6 m pipe, 30 m long, rises from the basin's floor
/// to a lip 1.5 m up at an empty manhole whose floor is level with the basin's. As basin
/// G72R83B on Bellinge, whose overflow pipe to G72UD11 has a 1.76 m outlet offset, and which
/// once drained through it below the lip.
#[test]
fn a_rising_pipe_passes_nothing_below_its_lip() {
    let net = Network {
        volumes: vec![
            VolumeFn::Prismatic(Prismatic::new(0.0, 10.0)),
            VolumeFn::Prismatic(Prismatic::new(0.0, 1.0)),
        ],
        conduits: vec![Conduit {
            from: End::Volume(0),
            to: End::Volume(1),
            section: Section::circular(0.6),
            length: 30.0,
            n: 0.013,
            z_from: 0.0,
            z_to: 1.5,
            flap_gate: false,
            closed: false,
            inlet_control: None,
            losses: Default::default(),
            friction: Default::default(),
        }],
        structures: Vec::new(),
        faces: Vec::new(),
    };
    let mut s = State {
        eta: vec![1.0, 0.0],
        q: vec![0.0],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    for _ in 0..600 {
        step(&net, &mut s, &[0.0, 0.0], 1.0, &StepOptions::default()).expect("step");
    }
    assert!(s.eta[1] <= 1e-12, "manhole filled to {} m", s.eta[1]);
    assert!((s.eta[0] - 1.0).abs() < 1e-12, "basin at {} m", s.eta[0]);
}

/// Exact case for upwinded conduit areas (spec 3.1): ten steep pipes (A1D-001's, at slope
/// 0.05) carry a steady inflow, so the flow is uniform and supercritical and every junction
/// after the first stands at normal depth; the first, fed still water, stands at the critical
/// entrance energy (spec 3.1). With the mean of the end depths at every Froude number the chain
/// never settles: its junction depths saw-tooth between about 0.01 m and 0.4 m.
#[test]
fn steep_chain_settles_at_normal_depth() {
    let (d, n, len, slope, g) = (1.0, 0.013, 100.0, 0.05, 9.80665);
    let section = Section::circular(d);
    let drop = slope * len;
    let inverts: Vec<f64> = (0..10).map(|i| 100.0 - drop * f64::from(i)).collect();
    for qin in [0.15, 0.5] {
        let yn = section_normal_depth(&section, n, slope, qin);
        assert!(yn < critical_depth(&section, qin, g), "the chain is steep");
        let conduits: Vec<Conduit> = (0..10)
            .map(|i| Conduit {
                from: End::Volume(i),
                to: if i == 9 {
                    End::Head(inverts[9] - drop - 1.0)
                } else {
                    End::Volume(i + 1)
                },
                section: section.clone(),
                length: len,
                n,
                z_from: inverts[i],
                z_to: inverts[i] - drop,
                flap_gate: false,
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            })
            .collect();
        let volumes: Vec<VolumeFn> = (0..10)
            .map(|i| {
                let mut att = vec![(inverts[i], d, len)];
                if i > 0 {
                    att.push((inverts[i], d, len));
                }
                junction(inverts[i], 1.167, &att)
            })
            .collect();
        let net = Network {
            volumes,
            conduits,
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut src = vec![0.0; 10];
        src[0] = qin;
        let mut s = State {
            eta: inverts.clone(),
            q: vec![0.0; 10],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        // The flow check below is of the scheme, not of the solver: at the default level
        // tolerance (1e-12 m over a junction's 100 m² of pipe surface, 1e-10 m³ a step) the
        // chain can settle with the last link 1.5e-9 short of the inflow. A tighter solve
        // takes that out.
        let opts = StepOptions {
            newton: inundate_hydraulics::newton::NewtonOptions {
                atol_level: 1e-14,
                ..Default::default()
            },
            entrance_energy: true,
            ..StepOptions::default()
        };
        let mut swing = 0.0_f64;
        for it in 0..20_000 {
            let before = s.eta.clone();
            step(&net, &mut s, &src, 1.0, &opts).expect("steps");
            if it >= 19_900 {
                for (a, b) in s.eta.iter().zip(&before) {
                    swing = swing.max((a - b).abs());
                }
            }
        }
        assert!(swing < 1e-9, "Q {qin}: still moving by {swing} m per step");
        for q in &s.q {
            assert!((q - qin).abs() < 1e-9 * qin, "Q {qin}: link flow {q}");
        }
        // The inflow junction, where the water arrives still, at the critical entrance energy
        // (spec 3.1, entrance energy); every junction after it but the last two, which feel
        // the free outfall, at normal depth.
        let ec = critical_entrance_level(&section, qin, g);
        for i in 0..8 {
            let depth = s.eta[i] - inverts[i];
            let exact = if i == 0 { ec } else { yn };
            assert!(
                (depth - exact).abs() < 1e-5 * d,
                "Q {qin}: node {i} depth {depth} vs {exact}"
            );
        }
    }
}

/// The entrance capacity's exact maximum `max_y A(y) √(2g(E − y))`, by bisection on the
/// derivative of `A² (E − y)` (`2 A T (E − y) − A² = 0`, critical depth for energy `E`), and
/// the reservoir level `E` that passes `q`, by bisection on `E`: independent of the solver.
fn critical_entrance_level(section: &Section, q: f64, g: f64) -> f64 {
    let qc = |e: f64| {
        let (mut lo, mut hi) = (1e-12, e);
        for _ in 0..200 {
            let y = 0.5 * (lo + hi);
            let (a, t) = (section.area(y), section.top_width(y));
            if 2.0 * t * (e - y) - a > 0.0 {
                lo = y
            } else {
                hi = y
            }
        }
        let y = 0.5 * (lo + hi);
        section.area(y) * (2.0 * g * (e - y)).sqrt()
    };
    let (mut lo, mut hi) = (1e-9, 0.99 * section.depth());
    for _ in 0..200 {
        let e = 0.5 * (lo + hi);
        if qc(e) < q { lo = e } else { hi = e }
    }
    0.5 * (lo + hi)
}

/// A still pond, fed at a steady rate, drains by a steep pipe to a free outfall (spec 3.1),
/// with the entrance energy switched off.
/// - The water arrives at the pipe still, so the pipe keeps the mean of its end depths: the
///   pond stands where it did before the upstream weighting (`docs/results/steep-entrance.md`).
///   Weighting by the pipe's own speed held it near the pipe's normal depth, 61 to 65 % below
///   the exact level.
/// - Without the entrance it stands 25 to 31 % below the exact level, the critical entrance
///   energy; `reservoir_into_a_steep_pipe_reaches_critical_entrance_energy` checks that level
///   with the entrance on.
#[test]
fn without_an_entrance_a_still_pond_keeps_the_mean() {
    let (d, n, len, drop, g) = (1.0, 0.013, 100.0, 5.0, 9.80665);
    let section = Section::circular(d);
    for qin in [0.1, 0.3, 0.6] {
        let exact = critical_entrance_level(&section, qin, g);
        let yn = section_normal_depth(&section, n, drop / len, qin);
        let yc = critical_depth(&section, qin, g);
        assert!(yn < yc, "steep: normal {yn} below critical {yc}");
        let mut depths = Vec::new();
        for on in [true, false] {
            let net = Network {
                volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, 20.0))],
                conduits: vec![Conduit {
                    from: End::Volume(0),
                    to: End::Head(-drop - 1.0),
                    section: section.clone(),
                    length: len,
                    n,
                    z_from: 0.0,
                    z_to: -drop,
                    flap_gate: false,
                    closed: false,
                    inlet_control: None,
                    losses: Default::default(),
                    friction: Default::default(),
                }],
                structures: Vec::new(),
                faces: Vec::new(),
            };
            let opts = StepOptions {
                upwind_area: on,
                entrance_energy: false,
                ..StepOptions::default()
            };
            let mut s = State {
                eta: vec![0.0],
                q: vec![0.0],
                face_area: Vec::new(),
                conduit_area: Vec::new(),
            };
            for _ in 0..20_000 {
                step(&net, &mut s, &[qin], 1.0, &opts).expect("steps");
            }
            depths.push((s.eta[0], s.q[0]));
        }
        assert!(
            (depths[0].0 - depths[1].0).abs() < 1e-9 * d,
            "Q {qin}: weighted {} vs mean {}",
            depths[0].0,
            depths[1].0
        );
        assert!((depths[0].1 - qin).abs() < 1e-6 * qin);
        let low = 1.0 - depths[0].0 / exact;
        assert!((0.2..0.35).contains(&low), "Q {qin}: {low} below exact");
    }
}

/// The pond of `without_an_entrance_a_still_pond_keeps_the_mean` with the entrance energy
/// (spec 3.1): the still water reaches the pipe at critical depth, so the pond stands at the
/// energy `E` whose critical flow is the inflow, found independently of the solver. Measured
/// within 1e-10 m; the pipe's own speed at the entrance sets its weighting, so the conduit
/// stands at critical depth there and the entrance capacity binds.
#[test]
fn reservoir_into_a_steep_pipe_reaches_critical_entrance_energy() {
    let (d, n, len, drop, g) = (1.0, 0.013, 100.0, 5.0, 9.80665);
    let section = Section::circular(d);
    for qin in [0.1, 0.3, 0.6] {
        let exact = critical_entrance_level(&section, qin, g);
        let net = Network {
            volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, 20.0))],
            conduits: vec![Conduit {
                from: End::Volume(0),
                to: End::Head(-drop - 1.0),
                section: section.clone(),
                length: len,
                n,
                z_from: 0.0,
                z_to: -drop,
                flap_gate: false,
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            }],
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![0.0],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        for _ in 0..20_000 {
            step(&net, &mut s, &[qin], 1.0, &entrance()).expect("steps");
        }
        // The pass test takes the entrance's drop as the step does: a steady step is one pass
        // (it re-solved every step, to the limit, when it did not).
        let r = step(&net, &mut s, &[qin], 1.0, &entrance()).expect("steps");
        assert_eq!(r.pressure_resolves, 0, "Q {qin}");
        assert!(
            (s.eta[0] - exact).abs() < 1e-4 * d,
            "Q {qin}: {} vs {exact}",
            s.eta[0]
        );
    }
}

/// A still pond, fed at a steady rate, drains by a mild pipe (A1D-001's, slope 0.002) to an
/// outfall held at normal depth (spec 3.1, entrance energy). The pipe runs uniform at normal
/// depth `y_n`, and the still water loses its velocity head entering it: the pond stands at
/// `y_n + u_n² / 2g`.
#[test]
fn reservoir_into_a_mild_pipe_reaches_normal_flow_energy() {
    let (d, n, len, slope, g) = (1.0, 0.013, 100.0, 0.002, 9.80665);
    let section = Section::circular(d);
    for qin in [0.15, 0.5, 1.0] {
        let yn = normal_depth(qin, d, n, slope);
        let un = qin / circle_area(d, yn);
        let exact = yn + un * un / (2.0 * g);
        let net = Network {
            volumes: vec![VolumeFn::Prismatic(Prismatic::new(0.0, 20.0))],
            conduits: vec![Conduit {
                from: End::Volume(0),
                to: End::Head(-slope * len + yn),
                section: section.clone(),
                length: len,
                n,
                z_from: 0.0,
                z_to: -slope * len,
                flap_gate: false,
                closed: false,
                inlet_control: None,
                losses: Default::default(),
                friction: Default::default(),
            }],
            structures: Vec::new(),
            faces: Vec::new(),
        };
        let mut s = State {
            eta: vec![0.0],
            q: vec![0.0],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        for _ in 0..20_000 {
            step(&net, &mut s, &[qin], 1.0, &entrance()).expect("steps");
        }
        assert!(
            (s.q[0] - qin).abs() < 1e-9 * qin,
            "Q {qin}: flow {}",
            s.q[0]
        );
        assert!(
            (s.eta[0] - exact).abs() < 1e-6,
            "Q {qin}: {} vs {exact}",
            s.eta[0]
        );
    }
}

/// Spec 3.3: the Darcy friction factor. Colebrook–White solved to round-off (Benchmark1D2D
/// A1P-001: Re 3 × 10⁵, relative roughness 5 × 10⁻⁴, f = 0.018210), laminar `64 / Re`, and the
/// transition continuous at both ends. Hazen–Williams' rate gives back `u = 0.849 C R^0.63 S^0.54`.
#[test]
fn force_main_friction_laws() {
    use inundate_hydraulics::step::{Friction, darcy_friction_factor};
    let f = darcy_friction_factor(3.0e5, 5.0e-4);
    let cw = -2.0 * (5.0e-4 / 3.7 + 2.51 / (3.0e5 * f.sqrt())).log10();
    assert!((1.0 / f.sqrt() - cw).abs() < 1e-12, "{f}");
    assert!((f - 0.018_210).abs() < 5e-7, "{f}");
    assert_eq!(darcy_friction_factor(1000.0, 1e-3), 0.064);
    assert!((darcy_friction_factor(2000.0 + 1e-9, 1e-3) - 0.032).abs() < 1e-9);
    let f4 = darcy_friction_factor(4000.0, 1e-3);
    assert!((darcy_friction_factor(4000.0 - 1e-9, 1e-3) - f4).abs() < 1e-9);
    // Darcy–Weisbach rate: γ = f |u| / (2 D).
    let (g, u, d) = (9.81, 1.0, 0.3);
    let dw = Friction::DarcyWeisbach {
        roughness: 1.5e-4,
        viscosity: 1e-6,
    };
    let gamma = dw.full_rate(g, u, d / 4.0).expect("full");
    assert!((gamma - f * u / (2.0 * d)).abs() < 1e-15);
    // Hazen–Williams: the slope γ u / g read back through the law.
    let (c, r) = (130.0, 0.1);
    let gamma = Friction::HazenWilliams { c }
        .full_rate(g, u, r)
        .expect("full");
    let s = gamma * u / g;
    assert!((0.849 * c * r.powf(0.63) * s.powf(0.54) - u).abs() < 1e-12);
    assert!(Friction::Manning.full_rate(g, u, r).is_none());
}

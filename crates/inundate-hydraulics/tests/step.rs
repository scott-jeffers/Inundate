//! Tests of the semi-implicit time step (spec Sections 4.1–4.2): still water, mass
//! conservation over many steps, draining to a boundary, filling from dry, and the A1D-001
//! normal depths reached by time-stepping to steady state.

use inundate_geom::{Circular, Prismatic, VolumeFn, circle_area, circle_perimeter};
use inundate_hydraulics::step::{Conduit, End, Network, State, StepOptions, step};
use inundate_testkit::Rng;

/// A junction: a shaft of plan area `shaft` plus half of each attached conduit's storage.
fn junction(invert: f64, shaft: f64, attached: &[(f64, f64, f64)]) -> VolumeFn {
    let mut parts = vec![VolumeFn::Prismatic(Prismatic::new(invert, shaft))];
    for &(z_end, d, len) in attached {
        parts.push(VolumeFn::Circular(Circular::new(z_end, d, 0.5 * len)));
    }
    VolumeFn::Sum(parts)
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
            d: rng.range(0.3, 1.5),
            length: rng.range(20.0, 150.0),
            n: rng.range(0.011, 0.02),
            z_from: inverts[a],
            z_to: inverts[b],
        });
    }
    let volumes = (0..n)
        .map(|i| {
            let attached: Vec<(f64, f64, f64)> = conduits
                .iter()
                .filter_map(|k| match (k.from, k.to) {
                    (End::Volume(a), _) if a == i => Some((k.z_from, k.d, k.length)),
                    (_, End::Volume(b)) if b == i => Some((k.z_to, k.d, k.length)),
                    _ => None,
                })
                .collect();
            junction(inverts[i], rng.range(0.8, 3.0), &attached)
        })
        .collect();
    Network { volumes, conduits }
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
    // θ = 1, the default. θ < 1 with wetting and drying is an open issue (spec 4.1): see
    // `theta_half_failure_is_reported`.
    let mut rng = Rng::new(32);
    for theta in [1.0] {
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
            };
            let src: Vec<f64> = (0..n).map(|_| rng.range(0.0, 0.05)).collect();
            let opts = StepOptions {
                theta,
                ..StepOptions::default()
            };
            let v0 = total(&net, &s.eta);
            let (mut t, mut worst) = (0.0, 0.0_f64);
            for _ in 0..200 {
                let dt = rng.range(1.0, 60.0);
                let r = step(&net, &mut s, &src, dt, &opts)
                    .unwrap_or_else(|e| panic!("theta {theta} case {case}: {e}"));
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
            // atol = 1e-9 m³ each, plus rtol = 1e-12 of the terms' size.
            #[allow(clippy::cast_precision_loss)]
            let bound = 1e-9 * n as f64 + 1e-10 * (v0 + v1);
            assert!(
                worst <= bound,
                "theta {theta} case {case}: step mass error {worst}"
            );
            assert!(
                (v1 - v0 - added).abs() <= 200.0 * bound,
                "theta {theta} case {case}"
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

#[test]
fn theta_below_one_is_rejected() {
    let mut rng = Rng::new(35);
    let net = random_network(&mut rng, 4);
    let mut s = State {
        eta: vec![1.0; 4],
        q: vec![0.0; net.conduits.len()],
    };
    let before = s.clone();
    let opts = StepOptions {
        theta: 0.75,
        ..StepOptions::default()
    };
    assert!(step(&net, &mut s, &[0.0; 4], 10.0, &opts).is_err());
    assert_eq!(s, before);
}

#[test]
fn large_steps_stay_conservative_and_bounded() {
    // θ = 1 with steps up to 30 minutes: no failures, every step conservative, and no
    // spurious flows (every flow below the largest physically possible here).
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
        for _ in 0..150 {
            let r = step(
                &net,
                &mut s,
                &src,
                rng.range(1.0, 1800.0),
                &StepOptions::default(),
            )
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
                    ..StepOptions::default()
                };
                for _ in 0..300 {
                    if step(&net, &mut s, &src, rng.range(1.0, dtmax), &opts).is_err() {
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
                "theta {theta} dtmax {dtmax}: failures {fail}/200, deep-dry {deep}, max|q| {maxq:.2}"
            );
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
            d: 0.8,
            length: 50.0,
            n: 0.013,
            z_from: net.volumes[0].bottom(),
            z_to: -1.0,
        });
        let mut s = State {
            eta: net
                .volumes
                .iter()
                .map(|f| f.bottom() + rng.range(0.5, 2.5))
                .collect(),
            q: vec![0.0; net.conduits.len()],
        };
        let v0: f64 = net
            .volumes
            .iter()
            .zip(&s.eta)
            .map(|(f, x)| f.volume(*x))
            .sum();
        let mut out = 0.0;
        for _ in 0..200 {
            let r =
                step(&net, &mut s, &vec![0.0; n], 20.0, &StepOptions::default()).expect("steps");
            out -= r.boundary_inflow;
        }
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
                d,
                length: len,
                n,
                z_from: inverts[i],
                z_to: inverts[i] - 0.2,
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
        let net = Network { volumes, conduits };
        let mut src = vec![0.0; 10];
        src[0] = qin;
        let mut s = State {
            eta: inverts.clone(),
            q: vec![0.0; 10],
        };
        let mut steps = 0;
        loop {
            let before = s.eta.clone();
            step(&net, &mut s, &src, 10.0, &StepOptions::default()).expect("steps");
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
        for (i, (x, z)) in s.eta.iter().zip(&inverts).enumerate() {
            assert!(
                (x - z - yn).abs() < 1e-6,
                "Q {qin}: node {i} depth {} vs {yn}",
                x - z
            );
        }
        for q in &s.q {
            assert!((q - qin).abs() < 1e-9, "Q {qin}: link flow {q}");
        }
    }
}

//! Tests of the nested Newton solver (spec Section 5.2.1) on random networks of every volume
//! kind: residual, monotone iterates, finite termination for piecewise-linear volumes,
//! pressurized pipes, isolated volumes and error reporting.

use inundate_geom::{Circular, Pixels, Prismatic, VolumeFn};
use inundate_hydraulics::newton::{Edge, NewtonOptions, SolveError, solve};
use inundate_testkit::Rng;

fn manhole(rng: &mut Rng) -> VolumeFn {
    VolumeFn::Prismatic(Prismatic::new(rng.range(-1.0, 1.0), rng.range(0.5, 4.0)))
}

fn pipe(rng: &mut Rng) -> VolumeFn {
    VolumeFn::Circular(Circular::new(
        rng.range(-1.0, 1.0),
        rng.range(0.2, 2.0),
        rng.range(5.0, 100.0),
    ))
}

fn cell(rng: &mut Rng) -> VolumeFn {
    let n = 1 + rng.index(25);
    let base = rng.range(-1.0, 1.0);
    let px: Vec<(f64, f64)> = (0..n)
        .map(|_| (base + rng.range(0.0, 1.5), rng.range(1.0, 25.0)))
        .collect();
    VolumeFn::Pixels(Pixels::new(&px))
}

/// A random connected network. `kinds` picks which volume kinds appear.
fn network(
    rng: &mut Rng,
    n: usize,
    kinds: &[fn(&mut Rng) -> VolumeFn],
) -> (Vec<VolumeFn>, Vec<Edge>) {
    let mut v: Vec<VolumeFn> = (0..n).map(|_| kinds[rng.index(kinds.len())](rng)).collect();
    // Every pressurizable region needs storage (spec 3.4): make volume 0 a manhole.
    v[0] = manhole(rng);
    let mut e = Vec::new();
    for i in 1..n {
        e.push(Edge {
            a: i,
            b: rng.index(i),
            w: 10f64.powf(rng.range(-2.0, 3.0)),
        });
    }
    for _ in 0..n / 2 {
        let (a, b) = (rng.index(n), rng.index(n));
        if a != b {
            e.push(Edge {
                a,
                b,
                w: 10f64.powf(rng.range(-2.0, 3.0)),
            });
        }
    }
    (v, e)
}

/// b from a known exact solution, so the answer is known: b = V(η*) + T η*.
fn rhs_for(v: &[VolumeFn], e: &[Edge], eta: &[f64]) -> Vec<f64> {
    let mut b: Vec<f64> = v.iter().zip(eta).map(|(f, x)| f.volume(*x)).collect();
    for ed in e {
        let flow = ed.w * (eta[ed.a] - eta[ed.b]);
        b[ed.a] += flow;
        b[ed.b] -= flow;
    }
    b
}

fn residual(v: &[VolumeFn], e: &[Edge], b: &[f64], eta: &[f64]) -> f64 {
    let lhs = rhs_for(v, e, eta);
    lhs.iter()
        .zip(b)
        .fold(0.0, |m, (l, r)| m.max((l - r).abs()))
}

/// A bound on the solver's documented tolerance (1e-12 m over each volume's plan area, at most
/// 625 m² here, plus rtol 1e-12 of the terms), bounded
/// generously by the largest term: an independent check, not the solver's own report.
fn allowed(b: &[f64]) -> f64 {
    let big = b.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    1e-9 + 1e-11 * big
}

#[test]
fn random_mixed_networks_converge_monotonically() {
    let mut rng = Rng::new(21);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    let mut nonconvex_cases = 0;
    for case in 0..300 {
        let n = 2 + rng.index(40);
        let (v, e) = network(&mut rng, n, &kinds);
        // A wet target state: some volumes surcharged above the crown, some barely wet.
        let truth: Vec<f64> = v
            .iter()
            .map(|f| f.bottom() + rng.range(0.01, 3.0))
            .collect();
        let b = rhs_for(&v, &e, &truth);
        let mut eta: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)).collect();
        let stats = solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default())
            .unwrap_or_else(|err| panic!("case {case}: {err}"));
        assert!(
            residual(&v, &e, &b, &eta) <= allowed(&b),
            "case {case}: {stats:?}"
        );
        assert!(
            stats.outer_monotone,
            "case {case}: outer not monotone {stats:?}"
        );
        assert!(
            stats.inner_monotone,
            "case {case}: inner not monotone {stats:?}"
        );
        if !v.iter().all(VolumeFn::is_convex) {
            nonconvex_cases += 1;
        }
    }
    assert!(
        nonconvex_cases > 100,
        "too few cases exercise the outer iteration"
    );
}

#[test]
fn solution_is_unique_when_every_volume_is_wet() {
    // With all volumes strictly wet and storage everywhere, the solution is unique, so the
    // solver must recover the planted levels.
    let mut rng = Rng::new(22);
    let kinds: [fn(&mut Rng) -> VolumeFn; 2] = [manhole, cell];
    for case in 0..200 {
        let n = 2 + rng.index(30);
        let (v, e) = network(&mut rng, n, &kinds);
        let truth: Vec<f64> = v
            .iter()
            .map(|f| f.bottom() + 2.0 + rng.range(0.0, 1.0))
            .collect();
        let b = rhs_for(&v, &e, &truth);
        let mut eta = truth.iter().map(|x| x - 1.0).collect::<Vec<_>>();
        solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default()).expect("converges");
        let err = eta
            .iter()
            .zip(&truth)
            .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(err <= 1e-7, "case {case}: level error {err}");
    }
}

#[test]
fn piecewise_linear_terminates_quickly() {
    // Pixels and manholes only: Newton on a convex piecewise-linear system terminates in
    // finitely many steps; check that it does so in few.
    let mut rng = Rng::new(23);
    let kinds: [fn(&mut Rng) -> VolumeFn; 2] = [manhole, cell];
    let mut worst = 0;
    for _ in 0..200 {
        let n = 2 + rng.index(40);
        let (v, e) = network(&mut rng, n, &kinds);
        let truth: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)).collect();
        let b = rhs_for(&v, &e, &truth);
        let mut eta: Vec<f64> = v.iter().map(VolumeFn::bottom).collect();
        let stats = solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default()).expect("converges");
        assert_eq!(stats.outer, 1, "convex systems need one outer iteration");
        worst = worst.max(stats.inner);
    }
    assert!(worst <= 30, "worst inner count {worst}");
}

#[test]
fn surcharged_pipe_chain() {
    // manhole - pipe - pipe - pipe - manhole, filled well above every crown.
    let mut v = vec![VolumeFn::Prismatic(Prismatic::new(0.0, 1.0))];
    for k in 0..3 {
        v.push(VolumeFn::Circular(Circular::new(
            -0.1 * f64::from(k),
            0.6,
            50.0,
        )));
    }
    v.push(VolumeFn::Prismatic(Prismatic::new(-0.4, 1.0)));
    let e: Vec<Edge> = (0..4)
        .map(|i| Edge {
            a: i,
            b: i + 1,
            w: 5.0,
        })
        .collect();
    let truth = [3.0, 2.9, 2.8, 2.7, 2.6];
    let b = rhs_for(&v, &e, &truth);
    let mut eta = vec![0.0; 5];
    let stats = solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default()).expect("converges");
    assert!(residual(&v, &e, &b, &eta) <= allowed(&b));
    // The pipes are full, so their volumes do not determine their heads; the manholes do,
    // through T. The planted heads are the unique solution.
    for (x, t) in eta.iter().zip(truth) {
        assert!((x - t).abs() < 1e-6, "{eta:?} vs {truth:?}: {stats:?}");
    }
}

#[test]
fn dry_network_receiving_inflow() {
    // Everything starts dry; inflow at one manhole. Volumes stay non-negative and the total
    // volume equals the total inflow (T conserves: its columns sum to zero).
    let mut rng = Rng::new(24);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    for case in 0..200 {
        let n = 2 + rng.index(25);
        let (v, e) = network(&mut rng, n, &kinds);
        let mut b: Vec<f64> = vec![0.0; n];
        let inflow = rng.range(0.1, 50.0);
        b[0] = inflow;
        let mut eta: Vec<f64> = v.iter().map(VolumeFn::bottom).collect();
        solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default())
            .unwrap_or_else(|err| panic!("case {case}: {err}"));
        let total: f64 = v.iter().zip(&eta).map(|(f, x)| f.volume(*x)).sum();
        assert!((total - inflow).abs() <= 1e-9 * (1.0 + f64::from(u32::try_from(n).unwrap())));
        assert!(v.iter().zip(&eta).all(|(f, x)| f.volume(*x) >= 0.0));
    }
}

#[test]
fn isolated_volumes() {
    let v = vec![
        VolumeFn::Prismatic(Prismatic::new(1.0, 2.0)),
        VolumeFn::Circular(Circular::new(0.0, 1.0, 10.0)),
    ];
    let mut eta = vec![0.0, 0.0];
    solve(
        &v,
        &[],
        &[],
        &[3.0, 2.0],
        &mut eta,
        &NewtonOptions::default(),
    )
    .expect("solvable");
    assert!((eta[0] - 2.5).abs() < 1e-12);
    assert!((v[1].volume(eta[1]) - 2.0).abs() < 1e-9);
    // A sealed pipe cannot hold more than its full volume.
    let mut eta = vec![0.0, 0.0];
    let err = solve(
        &v,
        &[],
        &[],
        &[3.0, 100.0],
        &mut eta,
        &NewtonOptions::default(),
    )
    .unwrap_err();
    assert!(
        matches!(err, SolveError::Infeasible { index: 1, .. }),
        "{err}"
    );
    // Negative volume is infeasible.
    let err = solve(
        &v,
        &[],
        &[],
        &[-1.0, 0.0],
        &mut eta,
        &NewtonOptions::default(),
    )
    .unwrap_err();
    assert!(
        matches!(err, SolveError::Infeasible { index: 0, .. }),
        "{err}"
    );
}

#[test]
fn rejects_bad_input() {
    let v = vec![VolumeFn::Prismatic(Prismatic::new(0.0, 1.0)); 2];
    let mut eta = vec![0.0; 2];
    let bad = [Edge { a: 0, b: 0, w: 1.0 }];
    assert!(matches!(
        solve(
            &v,
            &bad,
            &[],
            &[1.0, 1.0],
            &mut eta,
            &NewtonOptions::default()
        ),
        Err(SolveError::BadInput(_))
    ));
    let neg = [Edge {
        a: 0,
        b: 1,
        w: -1.0,
    }];
    assert!(matches!(
        solve(
            &v,
            &neg,
            &[],
            &[1.0, 1.0],
            &mut eta,
            &NewtonOptions::default()
        ),
        Err(SolveError::BadInput(_))
    ));
}

/// A walled group of cells holding a trace of water, each cell just above or below its own
/// tolerance (regression: the group's summed tolerance once emptied a cell that the outer
/// test then judged by its own, so the solve never converged).
#[test]
fn trace_water_in_a_walled_group() {
    let mut rng = Rng::new(23);
    for trial in 0..200 {
        let n = 2 + rng.index(30);
        let volumes: Vec<VolumeFn> = (0..n)
            .map(|_| VolumeFn::Pixels(Pixels::new(&[(rng.range(0.0, 0.1), 1.0)])))
            .collect();
        let edges: Vec<Edge> = (1..n)
            .map(|i| Edge {
                a: rng.index(i),
                b: i,
                w: rng.range(1e-6, 10.0),
            })
            .collect();
        let b: Vec<f64> = (0..n)
            .map(|_| {
                if rng.unit() < 0.3 {
                    rng.range(0.0, 5e-12)
                } else {
                    0.0
                }
            })
            .collect();
        let mut eta: Vec<f64> = volumes.iter().map(VolumeFn::bottom).collect();
        let opts = NewtonOptions::default();
        solve(&volumes, &edges, &[], &b, &mut eta, &opts)
            .unwrap_or_else(|e| panic!("trial {trial}: {e:?}"));
        let total: f64 = volumes.iter().zip(&eta).map(|(v, &h)| v.volume(h)).sum();
        let want: f64 = b.iter().sum();
        assert!(
            (total - want).abs() <= 1e-12 * n as f64,
            "trial {trial}: {total} vs {want}"
        );
    }
}

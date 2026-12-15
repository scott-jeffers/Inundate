//! Tests of the nested Newton solver (spec Section 5.2.1) on random networks of every volume
//! kind: residual, monotone iterates, finite termination for piecewise-linear volumes,
//! pressurized pipes, isolated volumes and error reporting.

use inundate_geom::{Circular, Pixels, Prismatic, VolumeFn};
use inundate_hydraulics::newton::{Edge, NewtonOptions, SolveError, solve, solve_with_beds};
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
        let start: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)).collect();
        // The default solver, which may finish in its plain-Newton phase (spec 5.2.1, step 2a).
        let mut eta = start.clone();
        let stats = solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default())
            .unwrap_or_else(|err| panic!("case {case}: {err}"));
        assert!(
            residual(&v, &e, &b, &eta) <= allowed(&b),
            "case {case}: {stats:?}"
        );
        // The nested iteration alone, whose monotonicity is checked below.
        let mut eta = start;
        let nested = NewtonOptions {
            plain_newton_steps: 0,
            ..NewtonOptions::default()
        };
        let stats = solve(&v, &e, &[], &b, &mut eta, &nested)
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

/// The plain-Newton phase (spec 5.2.1, step 2a) is a faster route to the same solution: from
/// starts near the solution, where it should finish, and from dry or far starts, where it may
/// hand over to the nested iteration, the levels agree with the nested iteration's.
#[test]
fn plain_newton_phase_agrees_with_the_nested_iteration() {
    let mut rng = Rng::new(31);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    let nested = NewtonOptions {
        plain_newton_steps: 0,
        ..NewtonOptions::default()
    };
    let (mut fewer, mut cases, mut plain_total, mut nested_total) = (0, 0, 0, 0);
    for case in 0..300 {
        let n = 2 + rng.index(40);
        let (v, e) = network(&mut rng, n, &kinds);
        let truth: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 3.0)).collect();
        let b = rhs_for(&v, &e, &truth);
        // A third of the starts are near the solution (as in a re-solve), the rest anywhere
        // from below the bed to 2 m above it.
        let start: Vec<f64> = if case % 3 == 0 {
            truth.iter().map(|x| x + rng.range(-1e-3, 1e-3)).collect()
        } else {
            v.iter()
                .map(|f| f.bottom() + rng.range(-0.5, 2.0))
                .collect()
        };
        let mut a = start.clone();
        let sa = solve(&v, &e, &[], &b, &mut a, &NewtonOptions::default())
            .unwrap_or_else(|err| panic!("case {case}: {err}"));
        let mut c = start;
        let sc = solve(&v, &e, &[], &b, &mut c, &nested)
            .unwrap_or_else(|err| panic!("case {case}: {err}"));
        assert!(
            residual(&v, &e, &b, &a) <= allowed(&b),
            "case {case}: {sa:?}"
        );
        // Depths agree; a dry volume's level is any level at or below its bed.
        for (i, f) in v.iter().enumerate() {
            let (da, dc) = ((a[i] - f.bottom()).max(0.0), (c[i] - f.bottom()).max(0.0));
            assert!(
                (da - dc).abs() <= 1e-8,
                "case {case}, volume {i}: {da} against {dc}"
            );
        }
        if case % 3 == 0 {
            plain_total += sa.linear_solves;
            nested_total += sc.linear_solves;
            cases += 1;
            if sa.linear_solves < sc.linear_solves {
                fewer += 1;
            }
        }
    }
    // From a start near the solution the phase pays off overall and in many cases (half of
    // them when written). Where it fails it costs the steps it took before the nested
    // iteration took over.
    assert!(
        plain_total < nested_total,
        "near starts: {plain_total} linear solves against {nested_total}"
    );
    assert!(
        3 * fewer >= cases,
        "plain phase saved work in only {fewer} of {cases} near starts"
    );
}

/// Isolated volumes, with and without dry faces (w = 0) to the network, leave the connected
/// volumes' levels and the iteration's work exactly as they are without them: the iteration
/// spans the connected volumes only, in their order.
#[test]
fn isolated_volumes_leave_the_connected_solution_bit_for_bit() {
    let mut rng = Rng::new(88);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    for case in 0..100 {
        let n = 2 + rng.index(30);
        let (v, e) = network(&mut rng, n, &kinds);
        let truth: Vec<f64> = v
            .iter()
            .map(|f| f.bottom() + rng.range(0.01, 3.0))
            .collect();
        let b = rhs_for(&v, &e, &truth);
        let start: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)).collect();
        let mut alone = start.clone();
        let stats = solve(&v, &e, &[], &b, &mut alone, &NewtonOptions::default())
            .unwrap_or_else(|err| panic!("case {case}: {err}"));

        // Interleave isolated cells: each network volume k moves to position at[k].
        let extra = 1 + rng.index(3 * n);
        let mut at: Vec<usize> = Vec::with_capacity(n);
        let (mut vv, mut bb, mut ss) = (Vec::new(), Vec::new(), Vec::new());
        let mut left = extra;
        for k in 0..n {
            while left > 0 && rng.index(2) == 0 {
                let c = cell(&mut rng);
                ss.push(c.bottom() + rng.range(-0.5, 1.0));
                bb.push(if rng.index(2) == 0 {
                    0.0
                } else {
                    rng.range(0.0, 5.0)
                });
                vv.push(c);
                left -= 1;
            }
            at.push(vv.len());
            vv.push(v[k].clone());
            bb.push(b[k]);
            ss.push(start[k]);
        }
        let mut ee: Vec<Edge> = e
            .iter()
            .map(|x| Edge {
                a: at[x.a],
                b: at[x.b],
                w: x.w,
            })
            .collect();
        // Dry faces from isolated cells to the network.
        for i in (0..vv.len()).filter(|i| !at.contains(i)) {
            if rng.index(2) == 0 {
                ee.push(Edge {
                    a: i,
                    b: at[rng.index(n)],
                    w: 0.0,
                });
            }
        }
        let mut eta = ss;
        let with = solve(&vv, &ee, &[], &bb, &mut eta, &NewtonOptions::default())
            .unwrap_or_else(|err| panic!("case {case}: {err}"));
        assert_eq!(with, stats, "case {case}");
        for k in 0..n {
            assert_eq!(
                eta[at[k]].to_bits(),
                alone[k].to_bits(),
                "case {case}, volume {k}"
            );
        }
    }
}

/// Several separate networks in one system: each group is solved alone, so its levels are
/// those it has when solved by itself, bit for bit, and they do not depend on the number of
/// threads the groups are shared among (spec 5.2.1 step 4, spec 5.3).
#[test]
fn separate_groups_solve_alone_whatever_the_threads() {
    let mut rng = Rng::new(89);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    for case in 0..6 {
        let (mut vv, mut ee, mut bb, mut ss) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut alone = Vec::new();
        // Enough groups to pass PARALLEL_MIN_ROWS, each below PARALLEL_CG_ROWS.
        for _ in 0..40 {
            let n = 52 + rng.index(60);
            let (v, e) = network(&mut rng, n, &kinds);
            let truth: Vec<f64> = v
                .iter()
                .map(|f| f.bottom() + rng.range(0.01, 3.0))
                .collect();
            let b = rhs_for(&v, &e, &truth);
            let start: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)).collect();
            let mut eta = start.clone();
            solve(&v, &e, &[], &b, &mut eta, &NewtonOptions::default())
                .unwrap_or_else(|err| panic!("case {case}: {err}"));
            let off = vv.len();
            ee.extend(e.iter().map(|x| Edge {
                a: x.a + off,
                b: x.b + off,
                w: x.w,
            }));
            vv.extend(v);
            bb.extend(b);
            ss.extend(start);
            alone.extend(eta);
        }
        assert!(vv.len() >= inundate_hydraulics::newton::PARALLEL_MIN_ROWS);
        let mut first: Option<(Vec<f64>, _)> = None;
        for threads in [1, 2, 3, 4, 7] {
            let opts = NewtonOptions {
                threads,
                ..NewtonOptions::default()
            };
            let mut eta = ss.clone();
            let stats = solve(&vv, &ee, &[], &bb, &mut eta, &opts)
                .unwrap_or_else(|err| panic!("case {case}, {threads} threads: {err}"));
            for (k, (x, y)) in eta.iter().zip(&alone).enumerate() {
                assert_eq!(
                    x.to_bits(),
                    y.to_bits(),
                    "case {case}, {threads} threads, volume {k}"
                );
            }
            match &first {
                None => first = Some((eta, stats)),
                Some((_, s)) => assert_eq!(&stats, s, "case {case}, {threads} threads"),
            }
        }
    }
}

/// Many isolated volumes holding water: their scalar solves are shared among threads, and
/// every level is the same bit for bit at any thread count, including the error reported for
/// the first volume that cannot hold its water (spec 5.2.1 step 4, spec 5.3).
#[test]
fn isolated_volumes_solve_the_same_whatever_the_threads() {
    let mut rng = Rng::new(92);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    let (mut v, e) = network(&mut rng, 30, &kinds);
    let truth: Vec<f64> = v
        .iter()
        .map(|f| f.bottom() + rng.range(0.01, 3.0))
        .collect();
    let mut b = rhs_for(&v, &e, &truth);
    let mut start: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)).collect();
    for _ in 0..1500 {
        let c = cell(&mut rng);
        start.push(c.bottom() + rng.range(-0.5, 1.0));
        b.push(if rng.index(4) == 0 {
            0.0
        } else {
            rng.range(0.0, 50.0)
        });
        v.push(c);
    }
    let mut first: Option<Vec<f64>> = None;
    for threads in [1, 2, 4, 7] {
        let opts = NewtonOptions {
            threads,
            ..NewtonOptions::default()
        };
        let mut eta = start.clone();
        solve(&v, &e, &[], &b, &mut eta, &opts).unwrap_or_else(|err| panic!("{threads}: {err}"));
        match &first {
            None => first = Some(eta),
            Some(f) => {
                for (k, (x, y)) in eta.iter().zip(f).enumerate() {
                    assert_eq!(x.to_bits(), y.to_bits(), "{threads} threads, volume {k}");
                }
            }
        }
    }
    // A volume asked to hold negative water: the same error at any thread count.
    let bad = 30 + 700;
    b[bad] = -1.0;
    for threads in [1, 4] {
        let opts = NewtonOptions {
            threads,
            ..NewtonOptions::default()
        };
        let mut eta = start.clone();
        match solve(&v, &e, &[], &b, &mut eta, &opts) {
            Err(SolveError::Infeasible { index, .. }) => assert_eq!(index, bad, "{threads}"),
            other => panic!("{threads} threads: {other:?}"),
        }
    }
}

/// Leaving out still volumes (dry, untouched by a conducting link, nothing to hold) changes
/// nothing: levels, statistics and errors are those of the whole solve, bit for bit (spec
/// 5.2.1, step 4). Covered: one network alone among still cells (the reduced system is then a
/// single group), several networks with wet isolated cells, no network at all, dead links to
/// still cells, an anchor, beds below the true bed, and an infeasible volume.
#[test]
fn still_volumes_leave_the_solve_bit_for_bit() {
    let mut rng = Rng::new(94);
    let kinds: [fn(&mut Rng) -> VolumeFn; 3] = [manhole, pipe, cell];
    for case in 0..12 {
        let networks = case % 4; // 0: no network; 1: one; 2, 3: several
        let wet_isolated = case % 3 != 0;
        let (mut v, mut e, mut b, mut start) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for _ in 0..networks {
            let (nv, ne) = network(&mut rng, 20, &kinds);
            let off = v.len();
            let truth: Vec<f64> = nv
                .iter()
                .map(|f| f.bottom() + rng.range(0.01, 3.0))
                .collect();
            b.extend(rhs_for(&nv, &ne, &truth));
            start.extend(nv.iter().map(|f| f.bottom() + rng.range(0.0, 2.0)));
            e.extend(ne.iter().map(|x| Edge {
                a: x.a + off,
                b: x.b + off,
                w: x.w,
            }));
            v.extend(nv);
        }
        for _ in 0..600 {
            let c = cell(&mut rng);
            let kind = rng.index(if wet_isolated { 4 } else { 2 });
            // 0, 1: still (at or below the bed); 2: dry but above the bed; 3: holds water.
            start.push(match kind {
                0 => c.bottom(),
                1 => c.bottom() - rng.range(0.0, 0.5),
                _ => c.bottom() + rng.range(0.0, 1.0),
            });
            b.push(if kind == 3 { rng.range(0.0, 50.0) } else { 0.0 });
            v.push(c);
        }
        let n = v.len();
        // Dead links, some touching still cells, which must not wake them.
        for _ in 0..200 {
            let (a, c) = (rng.index(n), rng.index(n));
            if a != c {
                e.push(Edge { a, b: c, w: 0.0 });
            }
        }
        let anchors = if networks > 0 {
            vec![(1, 5.0, 0.3), (7, 0.0, 9.0)]
        } else {
            vec![]
        };
        // Beds: the true bed, or a bound below it.
        let beds: Vec<f64> = v
            .iter()
            .map(|f| {
                f.bottom()
                    - if rng.index(3) == 0 {
                        rng.range(0.0, 0.2)
                    } else {
                        0.0
                    }
            })
            .collect();
        for threads in [1, 4] {
            let opts = NewtonOptions {
                threads,
                ..NewtonOptions::default()
            };
            let (mut whole, mut part) = (start.clone(), start.clone());
            let r0 = solve(&v, &e, &anchors, &b, &mut whole, &opts);
            let r1 = solve_with_beds(&v, &beds, &e, &anchors, &b, &mut part, &opts);
            assert_eq!(r0, r1, "case {case}, {threads} threads");
            for (k, (x, y)) in whole.iter().zip(&part).enumerate() {
                assert_eq!(
                    x.to_bits(),
                    y.to_bits(),
                    "case {case}, {threads} threads, volume {k}"
                );
            }
        }
        // An infeasible volume among the last cells: reported by its index in the whole.
        let bad = n - 3;
        let mut bb = b.clone();
        bb[bad] = -1.0;
        let opts = NewtonOptions::default();
        let (mut whole, mut part) = (start.clone(), start.clone());
        let r0 = solve(&v, &e, &anchors, &bb, &mut whole, &opts);
        let r1 = solve_with_beds(&v, &beds, &e, &anchors, &bb, &mut part, &opts);
        assert!(
            matches!(r0, Err(SolveError::Infeasible { index, .. }) if index == bad),
            "{r0:?}"
        );
        assert_eq!(r0, r1, "case {case}");
        assert_eq!(
            whole.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            part.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
    }
}

/// A re-solve of a large system, warm-started from the last solve's levels with only a few
/// volumes' data changed, takes local steps (spec 5.2.1, step 2a): only the volumes still away
/// from the solution, and their neighbours, move. It must reach the solution the nested
/// iteration reaches, within the tolerance, with at most one whole-system step.
#[test]
fn local_steps_reach_the_nested_solution_on_a_large_system() {
    let mut rng = Rng::new(57);
    let (nx, ny) = (80, 60);
    let n = nx * ny;
    assert!(n >= inundate_hydraulics::newton::LOCAL_MIN_ROWS);
    // A wet grid of cells, a few manholes and pipes among them, with strong and weak links.
    let mut v: Vec<VolumeFn> = (0..n).map(|_| cell(&mut rng)).collect();
    for _ in 0..40 {
        let k = rng.index(n);
        v[k] = if rng.index(2) == 0 {
            manhole(&mut rng)
        } else {
            pipe(&mut rng)
        };
    }
    let mut e = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if i + 1 < nx {
                e.push(Edge {
                    a: k,
                    b: k + 1,
                    w: 10f64.powf(rng.range(-1.0, 2.0)),
                });
            }
            if j + 1 < ny {
                e.push(Edge {
                    a: k,
                    b: k + nx,
                    w: 10f64.powf(rng.range(-1.0, 2.0)),
                });
            }
        }
    }
    let truth: Vec<f64> = v.iter().map(|f| f.bottom() + rng.range(0.1, 2.0)).collect();
    let mut b = rhs_for(&v, &e, &truth);
    // The last solve's levels, then new data at a few volumes, as a re-solve sees after a
    // structure changes its law.
    let start = truth.clone();
    for _ in 0..12 {
        let k = rng.index(n);
        b[k] += rng.range(-5.0, 20.0);
    }
    let mut a = start.clone();
    let sa = solve(&v, &e, &[], &b, &mut a, &NewtonOptions::default()).expect("local steps");
    let nested = NewtonOptions {
        plain_newton_steps: 0,
        ..NewtonOptions::default()
    };
    let mut c = start;
    solve(&v, &e, &[], &b, &mut c, &nested).expect("nested iteration");
    assert!(residual(&v, &e, &b, &a) <= allowed(&b), "{sa:?}");
    assert_eq!(sa.outer, 1, "the plain phase converged: {sa:?}");
    for (i, f) in v.iter().enumerate() {
        let (da, dc) = ((a[i] - f.bottom()).max(0.0), (c[i] - f.bottom()).max(0.0));
        assert!((da - dc).abs() <= 1e-8, "volume {i}: {da} against {dc}");
    }
    // Local steps, with at most one whole-system step where a local one stalled.
    assert!(sa.local_linear_solves >= 1, "{sa:?}");
    assert!(sa.local_linear_solves + 1 >= sa.linear_solves, "{sa:?}");
}

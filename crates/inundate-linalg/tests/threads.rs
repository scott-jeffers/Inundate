//! Conjugate gradients on a large system shared among threads (spec 5.1, 5.3): the iterates,
//! and so the solution and the iteration count, are the same bit for bit whatever the number
//! of threads.

use inundate_linalg::{CgOptions, Multigrid, PARALLEL_CG_ROWS, SymmetricCsr, pcg_reusing};

/// A wet `nx × ny` surface (five-point Laplacian, conductances over four orders of
/// magnitude, a small storage diagonal), `dry` isolated rows after it, and an explicit zero
/// link from every tenth wet cell to a dry row.
fn surface(nx: usize, ny: usize, dry: usize) -> SymmetricCsr {
    let n = nx * ny + dry;
    let mut e: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 0.0)).collect();
    let mut seed = 2718_u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        #[allow(clippy::cast_precision_loss)]
        let u = (seed >> 11) as f64 / (1_u64 << 53) as f64;
        10f64.powf(4.0 * u - 2.0)
    };
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            e.push((k, k, 1e-3 * rnd()));
            if i + 1 < nx {
                let w = rnd();
                e.extend([(k, k, w), (k + 1, k + 1, w), (k, k + 1, -w)]);
            }
            if j + 1 < ny {
                let w = rnd();
                e.extend([(k, k, w), (k + nx, k + nx, w), (k, k + nx, -w)]);
            }
            if dry > 0 && k.is_multiple_of(10) {
                e.push((k, nx * ny + k % dry, 0.0));
            }
        }
    }
    for k in nx * ny..n {
        e.push((k, k, 2.0));
    }
    SymmetricCsr::from_entries(n, &e)
}

#[test]
fn threads_do_not_change_a_large_solve() {
    let a = surface(70, 45, 300);
    let n = a.dim();
    const { assert!(70 * 45 >= PARALLEL_CG_ROWS) };
    #[allow(clippy::cast_precision_loss)]
    let b: Vec<f64> = (0..n).map(|i| ((i * 7919) % 101) as f64 - 50.0).collect();
    // A second matrix with another diagonal, solved with the first one's kept multigrid.
    let d: Vec<f64> = (0..n)
        .map(|i| if i % 3 == 0 { 0.05 } else { 0.0 })
        .collect();
    let a2 = a.with_added_diagonal(&d);
    let run = |threads: usize| {
        let opts = CgOptions {
            rtol: 1e-10,
            threads,
            ..CgOptions::default()
        };
        let mut mg = Multigrid::default();
        let mut x = vec![0.0; n];
        let s1 = pcg_reusing(&a, &b, &mut x, opts, &mut mg);
        assert!(s1.converged, "{threads} threads: {s1:?}");
        let x1 = x.clone();
        let s2 = pcg_reusing(&a2, &b, &mut x, opts, &mut mg);
        assert!(s2.converged, "{threads} threads: {s2:?}");
        assert!(
            mg.reuses + mg.stale >= 1,
            "{threads} threads: kept multigrid unused"
        );
        (x1, s1, x, s2, mg.builds, mg.reuses, mg.stale)
    };
    let one = run(1);
    for threads in [2, 3, 4, 7] {
        let other = run(threads);
        for (k, (p, q)) in one.0.iter().zip(&other.0).enumerate() {
            assert_eq!(
                p.to_bits(),
                q.to_bits(),
                "{threads} threads, first solve, row {k}"
            );
        }
        for (k, (p, q)) in one.2.iter().zip(&other.2).enumerate() {
            assert_eq!(
                p.to_bits(),
                q.to_bits(),
                "{threads} threads, second solve, row {k}"
            );
        }
        assert_eq!(one.1, other.1, "{threads} threads");
        assert_eq!(one.3, other.3, "{threads} threads");
        assert_eq!(
            (one.4, one.5, one.6),
            (other.4, other.5, other.6),
            "{threads} threads"
        );
    }
}

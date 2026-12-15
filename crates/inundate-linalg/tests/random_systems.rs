//! Conjugate gradients against dense Cholesky on random symmetric M-matrices of the kind the
//! water-level system produces (spec Section 4.2): `diag(s) + T`, `T` a weighted graph
//! Laplacian, `s ≥ 0` with at least one positive entry per connected component.

use inundate_linalg::{CgOptions, SymmetricCsr, dense_cholesky_solve, norm, pcg};
use inundate_testkit::Rng;

fn random_system(rng: &mut Rng, n: usize) -> (SymmetricCsr, Vec<f64>) {
    let mut e = Vec::new();
    // A random spanning tree keeps the graph connected; extra edges add loops.
    for i in 1..n {
        let j = rng.index(i);
        let c = 10f64.powf(rng.range(-4.0, 3.0));
        e.extend([(i, i, c), (j, j, c), (i, j, -c)]);
    }
    for _ in 0..n {
        let (i, j) = (rng.index(n), rng.index(n));
        if i != j {
            let c = 10f64.powf(rng.range(-4.0, 3.0));
            e.extend([(i, i, c), (j, j, c), (i, j, -c)]);
        }
    }
    for i in 0..n {
        // Storage: zero on many volumes (dry or pressurized), positive on at least one.
        let s = if i == 0 || rng.unit() < 0.5 {
            10f64.powf(rng.range(-2.0, 4.0))
        } else {
            0.0
        };
        e.push((i, i, s));
    }
    let b: Vec<f64> = (0..n).map(|_| rng.range(-100.0, 100.0)).collect();
    (SymmetricCsr::from_entries(n, &e), b)
}

#[test]
fn pcg_matches_cholesky() {
    let mut rng = Rng::new(11);
    for _ in 0..200 {
        let n = 1 + rng.index(60);
        let (a, b) = random_system(&mut rng, n);
        let exact = dense_cholesky_solve(&a.to_dense(), &b).expect("SPD by construction");
        let mut x = vec![0.0; n];
        let stats = pcg(
            &a,
            &b,
            &mut x,
            CgOptions {
                rtol: 1e-14,
                atol: 0.0,
                max_iter: 20 * n,
                direct_rows: 0,
                threads: 1,
            },
        );
        let err: Vec<f64> = x.iter().zip(&exact).map(|(x, y)| x - y).collect();
        let scale = norm(&exact).max(1.0);
        // The conditioning of these systems reaches ~1e9, so compare residuals tightly and
        // solutions loosely.
        assert!(stats.residual <= 1e-10 * norm(&b).max(1.0), "{stats:?}");
        assert!(
            norm(&err) <= 1e-4 * scale,
            "error {} for n {n}: {stats:?}",
            norm(&err)
        );
    }
}

#[test]
fn laplacian_rows_sum_to_storage() {
    let mut rng = Rng::new(12);
    let (a, _) = random_system(&mut rng, 30);
    let ones = vec![1.0; 30];
    let mut y = vec![0.0; 30];
    a.mul_vec(&ones, &mut y);
    for (i, yi) in y.iter().enumerate() {
        let off: f64 = a.row(i).filter(|&(j, _)| j != i).map(|(_, v)| v).sum();
        assert!(off <= 0.0, "positive off-diagonal in row {i}");
        assert!(*yi >= -1e-9, "row {i} sum {yi} negative");
    }
}

//! Smoothed-aggregation multigrid as the conjugate-gradient preconditioner (spec 5.1).

use inundate_linalg::{AMG_MIN_ROWS, CgOptions, SymmetricCsr, amg::Amg, norm, pcg};

/// A wet `nx × ny` surface (a five-point Laplacian with conductances varying over four orders
/// of magnitude, plus a small storage diagonal), with `dry` isolated rows after it.
fn surface(nx: usize, ny: usize, dry: usize) -> SymmetricCsr {
    let n = nx * ny + dry;
    let mut e: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 0.0)).collect();
    let mut seed = 12345_u64;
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
        }
    }
    for k in nx * ny..n {
        e.push((k, k, 2.0));
    }
    SymmetricCsr::from_entries(n, &e)
}

#[test]
fn multigrid_solves_a_surface_in_few_iterations() {
    let a = surface(80, 60, 500);
    let n = a.dim();
    const { assert!(80 * 60 >= AMG_MIN_ROWS) };
    #[allow(clippy::cast_precision_loss)]
    let b: Vec<f64> = (0..n).map(|i| ((i * 7919) % 101) as f64 - 50.0).collect();
    let opts = CgOptions {
        rtol: 1e-10,
        ..CgOptions::default()
    };
    let mut x = vec![0.0; n];
    let s = pcg(&a, &b, &mut x, opts);
    assert!(s.converged, "{s:?}");
    assert!(s.residual <= 1e-10 * norm(&b), "{s:?}");
    // Dry rows are solved directly.
    for k in 80 * 60..n {
        assert!((x[k] - b[k] / 2.0).abs() < 1e-14);
    }
    let active: Vec<usize> = (0..80 * 60).collect();
    let m = Amg::new(&a, &active).expect("definite");
    assert!(m.depth() >= 3, "{}", m.depth());
    // Jacobi on the same system, for scale: the multigrid must take far fewer iterations.
    let jacobi = jacobi_iterations(&a, &b, opts);
    assert!(
        s.iterations * 5 < jacobi,
        "{} against {jacobi}",
        s.iterations
    );
}

/// The preconditioner is symmetric: (M⁻¹u)·v = u·(M⁻¹v).
#[test]
fn multigrid_cycle_is_symmetric() {
    let a = surface(40, 40, 0);
    let active: Vec<usize> = (0..a.dim()).collect();
    let m = Amg::new(&a, &active).expect("definite");
    #[allow(clippy::cast_precision_loss)]
    let u: Vec<f64> = (0..a.dim()).map(|i| ((i * 31) % 17) as f64 - 8.0).collect();
    #[allow(clippy::cast_precision_loss)]
    let v: Vec<f64> = (0..a.dim())
        .map(|i| ((i * 13) % 23) as f64 - 11.0)
        .collect();
    let (mut mu, mut mv) = (vec![0.0; u.len()], vec![0.0; v.len()]);
    m.apply(&u, &mut mu);
    m.apply(&v, &mut mv);
    let l: f64 = mu.iter().zip(&v).map(|(a, b)| a * b).sum();
    let r: f64 = u.iter().zip(&mv).map(|(a, b)| a * b).sum();
    assert!((l - r).abs() <= 1e-10 * l.abs().max(r.abs()), "{l} {r}");
    // And positive.
    let up: f64 = mu.iter().zip(&u).map(|(a, b)| a * b).sum();
    assert!(up > 0.0);
}

fn jacobi_iterations(a: &SymmetricCsr, b: &[f64], opts: CgOptions) -> usize {
    let n = a.dim();
    let d = a.diagonal();
    let mut x = vec![0.0; n];
    let mut r = b.to_vec();
    let mut z: Vec<f64> = r.iter().zip(&d).map(|(r, d)| r / d).collect();
    let mut p = z.clone();
    let mut rz: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
    let mut ap = vec![0.0; n];
    let target = opts.rtol * norm(b);
    let mut it = 0;
    while norm(&r) > target && it < 100_000 {
        a.mul_vec(&p, &mut ap);
        let alpha = rz / p.iter().zip(&ap).map(|(a, b)| a * b).sum::<f64>();
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
            z[i] = r[i] / d[i];
        }
        let rzn: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
        for i in 0..n {
            p[i] = z[i] + rzn / rz * p[i];
        }
        rz = rzn;
        it += 1;
    }
    it
}

/// A coupled group with no storage at all is only semidefinite: the multigrid declines it, and
/// the solve goes on with Jacobi instead of failing (a consistent right-hand side still
/// converges).
#[test]
fn semidefinite_systems_fall_back_to_jacobi() {
    let (nx, ny) = (40, 40);
    let n = nx * ny;
    let mut e: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 0.0)).collect();
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if i + 1 < nx {
                e.extend([(k, k, 1.0), (k + 1, k + 1, 1.0), (k, k + 1, -1.0)]);
            }
            if j + 1 < ny {
                e.extend([(k, k, 1.0), (k + nx, k + nx, 1.0), (k, k + nx, -1.0)]);
            }
        }
    }
    let a = SymmetricCsr::from_entries(n, &e);
    let active: Vec<usize> = (0..n).collect();
    assert!(Amg::new(&a, &active).is_none());
    // b sums to zero: in the range of the Laplacian.
    #[allow(clippy::cast_precision_loss)]
    let b: Vec<f64> = (0..n)
        .map(|i| {
            if i == 0 {
                1.0
            } else if i == n - 1 {
                -1.0
            } else {
                0.0
            }
        })
        .collect();
    let mut x = vec![0.0; n];
    let s = pcg(
        &a,
        &b,
        &mut x,
        CgOptions {
            rtol: 1e-8,
            ..CgOptions::default()
        },
    );
    assert!(s.converged, "{s:?}");
}

/// Setting the diagonal in place gives the matrix `with_added_diagonal` makes, bit for bit,
/// however often it is reset.
#[test]
fn diagonal_set_in_place_matches_a_fresh_copy() {
    let t = surface(30, 20, 7);
    let n = t.dim();
    let pos = t.diagonal_positions();
    let mut m = t.clone();
    for round in 0..3_u32 {
        let d: Vec<f64> = (0..n)
            .map(|i| f64::from(round) * 0.37 + (i as f64).sin().abs())
            .collect();
        m.set_diagonal(&t, &pos, &d);
        assert_eq!(m, t.with_added_diagonal(&d), "round {round}");
    }
}

/// The one-pass diagonal and coupled rows that `pcg` uses agree with `diagonal` and with a
/// row-by-row scan, on a surface with dry rows, one of them joined to its neighbour by a
/// stored zero (a dry face), which leaves both uncoupled.
#[test]
fn diagonal_and_coupled_rows_match_a_row_scan() {
    let wet = surface(12, 9, 0);
    let n = wet.dim() + 3;
    let mut e: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 1.5)).collect();
    for i in 0..wet.dim() {
        e.extend(wet.row(i).filter(|&(j, _)| j >= i).map(|(j, v)| (i, j, v)));
    }
    e.push((n - 2, n - 1, 0.0));
    let a = SymmetricCsr::from_entries(n, &e);
    assert!(a.row(n - 1).any(|(j, _)| j == n - 2), "the zero is stored");
    let (d, coupled) = a.diagonal_and_coupled_rows();
    assert_eq!(d, a.diagonal());
    let scan: Vec<usize> = (0..n)
        .filter(|&i| a.row(i).any(|(j, v)| j != i && v != 0.0))
        .collect();
    assert_eq!(coupled, scan);
    assert!(!coupled.contains(&(n - 1)) && !coupled.contains(&(n - 3)));
}

/// A hierarchy kept from one matrix is tried on the next for at most
/// `KEPT_MULTIGRID_ITERATIONS`; if it does not finish there, one built for the new matrix
/// does (spec 5.1). On a matrix far from the kept one's, the solve still converges, within the
/// Jacobi iterations, the kept hierarchy's trial and a fresh solve's iterations.
#[test]
fn a_kept_multigrid_that_no_longer_fits_is_rebuilt() {
    use inundate_linalg::{JACOBI_FIRST, KEPT_MULTIGRID_ITERATIONS, Multigrid, pcg_reusing};
    let a1 = surface(80, 60, 0);
    let n = a1.dim();
    // The same pattern, its conductances reversed in size (strong links weak and weak strong),
    // so the first matrix's aggregates no longer fit.
    let rows: Vec<Vec<(usize, f64)>> = (0..n).map(|i| a1.row(i).collect()).collect();
    let mut e = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        for &(j, v) in row {
            if j > i {
                let w = 1.0 / -v;
                e.extend([(i, i, w), (j, j, w), (i, j, -w)]);
            } else if j == i {
                e.push((i, i, 1e-3));
            }
        }
    }
    let a2 = SymmetricCsr::from_entries(n, &e);
    #[allow(clippy::cast_precision_loss)]
    let b: Vec<f64> = (0..n).map(|i| ((i * 7919) % 101) as f64 - 50.0).collect();
    let opts = CgOptions {
        rtol: 1e-10,
        ..CgOptions::default()
    };
    let mut mg = Multigrid::default();
    let mut x = vec![0.0; n];
    assert!(pcg_reusing(&a1, &b, &mut x, opts, &mut mg).converged);
    assert_eq!(mg.builds, 1);
    let mut fresh = Multigrid::default();
    let mut x_fresh = vec![0.0; n];
    let alone = pcg_reusing(&a2, &b, &mut x_fresh, opts, &mut fresh);
    assert!(alone.converged, "{alone:?}");
    let mut x = vec![0.0; n];
    let s = pcg_reusing(&a2, &b, &mut x, opts, &mut mg);
    assert!(s.converged, "{s:?}");
    assert_eq!(
        (mg.reuses, mg.stale, mg.builds),
        (1, 1, 2),
        "the kept one tried, then rebuilt"
    );
    assert!(
        s.iterations <= JACOBI_FIRST + KEPT_MULTIGRID_ITERATIONS + alone.iterations,
        "{} iterations, {} for a fresh hierarchy; {mg:?}",
        s.iterations,
        alone.iterations
    );
}

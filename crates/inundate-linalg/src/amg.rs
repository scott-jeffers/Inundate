//! Smoothed-aggregation algebraic multigrid, used as a preconditioner for conjugate gradients
//! on large systems (design spec Section 5.1; Vaněk, Mandel and Brezina 1996).
//!
//! Setup, on the rows the caller marks active:
//! - **Aggregates.** Greedy, in row order: a row whose neighbours are all free becomes a root
//!   and takes them; a free row left over joins the aggregate of a neighbour; any row still
//!   free starts its own. Every nonzero off-diagonal entry is a connection: the systems here
//!   are M-matrices (a Laplacian plus a non-negative diagonal).
//! - **Prolongation.** The piecewise-constant tentative prolongation, smoothed by one damped
//!   Jacobi step, `P = (I − ω D⁻¹ A) P₀`, with `ω = 4 / (3 ρ)` and `ρ` the Gershgorin bound on
//!   the spectral radius of `D⁻¹ A`.
//! - **Coarse operators.** Galerkin, `A_c = Pᵀ A P`, until at most [`COARSEST`] unknowns are
//!   left or a level no longer coarsens; the coarsest is factored by dense Cholesky.
//!
//! The cycle is a V-cycle with one forward Gauss–Seidel sweep before the coarse correction and
//! one backward sweep after it, so the preconditioner is symmetric and positive definite, as
//! conjugate gradients needs. Everything is sequential and deterministic.

use crate::SymmetricCsr;

/// Unknowns at or below which the coarsest level is factored directly.
pub const COARSEST: usize = 100;

/// A level's matrix in plain CSR form (both triangles), on its own unknowns.
#[derive(Debug, Clone)]
struct Csr {
    n: usize,
    ptr: Vec<usize>,
    col: Vec<usize>,
    val: Vec<f64>,
}

impl Csr {
    fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.ptr[i]..self.ptr[i + 1]).map(move |k| (self.col[k], self.val[k]))
    }

    fn diag(&self) -> Vec<f64> {
        (0..self.n)
            .map(|i| self.row(i).filter(|&(j, _)| j == i).map(|(_, v)| v).sum())
            .collect()
    }

    fn from_rows(n: usize, rows: impl Iterator<Item = Vec<(usize, f64)>>) -> Self {
        let mut ptr = vec![0];
        let (mut col, mut val) = (Vec::new(), Vec::new());
        for r in rows {
            for (j, v) in r {
                col.push(j);
                val.push(v);
            }
            ptr.push(col.len());
        }
        debug_assert_eq!(ptr.len(), n + 1);
        Self { n, ptr, col, val }
    }
}

/// One level: its matrix, diagonal, and the prolongation from the next coarser level.
#[derive(Debug, Clone)]
struct Level {
    a: Csr,
    d: Vec<f64>,
    /// `P` (rows: this level, columns: the coarser level).
    p: Csr,
    /// `Pᵀ`.
    pt: Csr,
}

/// A smoothed-aggregation hierarchy for one matrix.
#[derive(Debug, Clone)]
pub struct Amg {
    /// The active rows of the original matrix, in order: unknown `k` of the finest level is
    /// row `active[k]`.
    active: Vec<usize>,
    levels: Vec<Level>,
    /// Lower-triangular Cholesky factor of the coarsest matrix, row-major.
    coarse_l: Vec<f64>,
    coarse_n: usize,
}

impl Amg {
    /// Builds the hierarchy for `a` restricted to the rows `active` (which must be closed
    /// under nonzero coupling: a nonzero `a_ij` between an active and an inactive row is
    /// ignored).
    ///
    /// `None` if the coarsest matrix is not positive definite: `a` was only semidefinite (a
    /// coupled group of volumes with no storage slope), and the caller keeps its Jacobi
    /// iteration.
    #[must_use]
    pub fn new(a: &SymmetricCsr, active: &[usize]) -> Option<Self> {
        let mut index = vec![usize::MAX; a.dim()];
        for (k, &i) in active.iter().enumerate() {
            index[i] = k;
        }
        let fine = Csr::from_rows(
            active.len(),
            active.iter().map(|&i| {
                a.row(i)
                    .filter(|&(j, v)| index[j] != usize::MAX && (v != 0.0 || j == i))
                    .map(|(j, v)| (index[j], v))
                    .collect()
            }),
        );
        let mut levels = Vec::new();
        let mut cur = fine;
        while cur.n > COARSEST {
            let (agg, nc) = aggregate(&cur);
            if nc >= cur.n {
                break; // no longer coarsens
            }
            let d = cur.diag();
            let p = smoothed_prolongation(&cur, &d, &agg, nc);
            let pt = transpose(&p, nc);
            let ac = galerkin(&cur, &p, &pt);
            levels.push(Level { a: cur, d, p, pt });
            cur = ac;
        }
        let coarse_n = cur.n;
        let coarse_l = cholesky(&cur)?;
        // The coarsest matrix itself is kept only through its factor.
        Some(Self {
            active: active.to_vec(),
            levels,
            coarse_l,
            coarse_n,
        })
    }

    /// Levels, the coarsest included.
    #[must_use]
    pub fn depth(&self) -> usize {
        self.levels.len() + 1
    }

    /// The active rows.
    #[must_use]
    pub fn active(&self) -> &[usize] {
        &self.active
    }

    /// `z ≈ A⁻¹ r` on the active rows, by one V-cycle from zero; `r` and `z` are indexed by
    /// the active rows' positions (`r[k]` is row `active[k]`).
    pub fn apply(&self, r: &[f64], z: &mut [f64]) {
        z.iter_mut().for_each(|v| *v = 0.0);
        self.cycle(0, r, z);
    }

    fn cycle(&self, l: usize, b: &[f64], x: &mut [f64]) {
        if l == self.levels.len() {
            cholesky_solve(&self.coarse_l, self.coarse_n, b, x);
            return;
        }
        let lev = &self.levels[l];
        let a = &lev.a;
        gauss_seidel(a, &lev.d, b, x, false);
        // Coarse correction.
        let mut res = vec![0.0; a.n];
        for i in 0..a.n {
            let ax: f64 = a.row(i).map(|(j, v)| v * x[j]).sum();
            res[i] = b[i] - ax;
        }
        let nc = lev.pt.n;
        let rc: Vec<f64> = (0..nc)
            .map(|c| lev.pt.row(c).map(|(i, v)| v * res[i]).sum())
            .collect();
        let mut ec = vec![0.0; nc];
        self.cycle(l + 1, &rc, &mut ec);
        for (i, xi) in x.iter_mut().enumerate() {
            *xi += lev.p.row(i).map(|(c, v)| v * ec[c]).sum::<f64>();
        }
        gauss_seidel(a, &lev.d, b, x, true);
    }
}

/// One Gauss–Seidel sweep, forward or backward.
fn gauss_seidel(a: &Csr, d: &[f64], b: &[f64], x: &mut [f64], backward: bool) {
    let mut relax = |i: usize| {
        if d[i] > 0.0 {
            let s: f64 = a
                .row(i)
                .filter(|&(j, _)| j != i)
                .map(|(j, v)| v * x[j])
                .sum();
            x[i] = (b[i] - s) / d[i];
        }
    };
    if backward {
        (0..a.n).rev().for_each(&mut relax);
    } else {
        (0..a.n).for_each(&mut relax);
    }
}

/// Greedy aggregation: the aggregate of each unknown, and the number of aggregates.
fn aggregate(a: &Csr) -> (Vec<usize>, usize) {
    const FREE: usize = usize::MAX;
    let n = a.n;
    let mut agg = vec![FREE; n];
    let mut nc = 0;
    let neighbours = |i: usize| {
        a.row(i)
            .filter(move |&(j, v)| j != i && v != 0.0)
            .map(|(j, _)| j)
    };
    // Pass 1: roots whose neighbourhood is wholly free.
    for i in 0..n {
        if agg[i] == FREE && neighbours(i).all(|j| agg[j] == FREE) {
            agg[i] = nc;
            for j in neighbours(i) {
                agg[j] = nc;
            }
            nc += 1;
        }
    }
    // Pass 2: free unknowns join a neighbouring aggregate (the strongest connection).
    let snapshot = agg.clone();
    for i in 0..n {
        if agg[i] == FREE {
            let best = a
                .row(i)
                .filter(|&(j, v)| j != i && v != 0.0 && snapshot[j] != FREE)
                .max_by(|x, y| x.1.abs().total_cmp(&y.1.abs()))
                .map(|(j, _)| snapshot[j]);
            if let Some(c) = best {
                agg[i] = c;
            }
        }
    }
    // Pass 3: anything left (isolated unknowns) forms its own aggregate.
    for v in &mut agg {
        if *v == FREE {
            *v = nc;
            nc += 1;
        }
    }
    (agg, nc)
}

/// `P = (I − ω D⁻¹ A) P₀`, `P₀` the 0/1 aggregate indicator.
fn smoothed_prolongation(a: &Csr, d: &[f64], agg: &[usize], nc: usize) -> Csr {
    // Gershgorin bound on ρ(D⁻¹A).
    let rho = (0..a.n)
        .filter(|&i| d[i] > 0.0)
        .map(|i| a.row(i).map(|(_, v)| v.abs()).sum::<f64>() / d[i])
        .fold(0.0_f64, f64::max)
        .max(1.0);
    let omega = 4.0 / (3.0 * rho);
    let mut acc = vec![0.0; nc];
    let mut touched: Vec<usize> = Vec::new();
    Csr::from_rows(
        a.n,
        (0..a.n).map(|i| {
            let add = |c: usize, v: f64, acc: &mut Vec<f64>, touched: &mut Vec<usize>| {
                if acc[c] == 0.0 && !touched.contains(&c) {
                    touched.push(c);
                }
                acc[c] += v;
            };
            add(agg[i], 1.0, &mut acc, &mut touched);
            if d[i] > 0.0 {
                for (j, v) in a.row(i) {
                    add(agg[j], -omega * v / d[i], &mut acc, &mut touched);
                }
            }
            touched.sort_unstable();
            let row: Vec<(usize, f64)> = touched
                .iter()
                .map(|&c| (c, acc[c]))
                .filter(|&(_, v)| v != 0.0)
                .collect();
            for &c in &touched {
                acc[c] = 0.0;
            }
            touched.clear();
            row
        }),
    )
}

/// The transpose of an `n × m` matrix, as an `m × n` one.
fn transpose(p: &Csr, m: usize) -> Csr {
    let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    for i in 0..p.n {
        for (c, v) in p.row(i) {
            rows[c].push((i, v));
        }
    }
    Csr::from_rows(m, rows.into_iter())
}

/// `Pᵀ A P`.
fn galerkin(a: &Csr, p: &Csr, pt: &Csr) -> Csr {
    let nc = pt.n;
    // AP, row by row.
    let ap = product(a, p, nc);
    product(pt, &ap, nc)
}

/// `X Y` for `X` with `x.n` rows and `Y` with `m` columns.
fn product(x: &Csr, y: &Csr, m: usize) -> Csr {
    let mut acc = vec![0.0; m];
    let mut seen = vec![false; m];
    let mut touched = Vec::new();
    Csr::from_rows(
        x.n,
        (0..x.n).map(|i| {
            for (k, xv) in x.row(i) {
                for (j, yv) in y.row(k) {
                    if !seen[j] {
                        seen[j] = true;
                        touched.push(j);
                    }
                    acc[j] += xv * yv;
                }
            }
            touched.sort_unstable();
            let row: Vec<(usize, f64)> = touched.iter().map(|&j| (j, acc[j])).collect();
            for &j in &touched {
                acc[j] = 0.0;
                seen[j] = false;
            }
            touched.clear();
            row
        }),
    )
}

/// Dense Cholesky factor (row-major lower triangle) of a small matrix; `None` if a pivot is
/// not above round-off (`1e-12` of the largest diagonal entry), as for a singular matrix.
fn cholesky(a: &Csr) -> Option<Vec<f64>> {
    let n = a.n;
    let floor = 1e-12 * a.diag().iter().fold(0.0_f64, |m, &d| m.max(d.abs()));
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for (j, v) in a.row(i) {
            l[i * n + j] += v;
        }
    }
    for j in 0..n {
        let mut s = l[j * n + j];
        for k in 0..j {
            s -= l[j * n + k] * l[j * n + k];
        }
        if s <= floor || !s.is_finite() {
            return None;
        }
        let djj = s.sqrt();
        l[j * n + j] = djj;
        for i in j + 1..n {
            let mut s = l[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            l[i * n + j] = s / djj;
        }
    }
    for i in 0..n {
        for j in i + 1..n {
            l[i * n + j] = 0.0;
        }
    }
    Some(l)
}

fn cholesky_solve(l: &[f64], n: usize, b: &[f64], x: &mut [f64]) {
    let mut y = vec![0.0; n];
    for i in 0..n {
        let s: f64 = (0..i).map(|k| l[i * n + k] * y[k]).sum();
        y[i] = (b[i] - s) / l[i * n + i];
    }
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|k| l[k * n + i] * x[k]).sum();
        x[i] = (y[i] - s) / l[i * n + i];
    }
}

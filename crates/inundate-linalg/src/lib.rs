//! Sparse symmetric linear algebra for Inundate (design spec Section 5.1).
//!
//! Stage 1a provides compressed sparse row storage for symmetric matrices, a Jacobi-
//! preconditioned conjugate gradient solver, and a dense Cholesky factorization used to verify
//! it in tests. Aggregation AMG and a GPU backend come later; they will plug in behind the same
//! [`SymmetricCsr`] type.

#![forbid(unsafe_code)]

pub mod amg;
pub mod blocked;
pub mod ldl;
pub mod pool;

pub use blocked::{DOT_BLOCK, PARALLEL_CG_ROWS};

/// Coupled rows from which [`pcg`] preconditions by smoothed-aggregation multigrid instead of
/// Jacobi (spec 5.1).
pub const AMG_MIN_ROWS: usize = 1000;

/// A symmetric matrix in compressed sparse row form, storing both triangles.
#[derive(Debug, Clone, PartialEq)]
pub struct SymmetricCsr {
    n: usize,
    row_ptr: Vec<usize>,
    col: Vec<usize>,
    val: Vec<f64>,
}

/// Builds [`SymmetricCsr`] matrices whose entry positions repeat from one call to the next,
/// as a time stepper's do. The first call with a given sequence of `(i, j)` positions sorts
/// them, as [`SymmetricCsr::from_entries`] does, and keeps the order. A later call with the
/// same positions in the same order only gathers its values into that order, so it skips the
/// sort. Values are added in the same order as `from_entries` adds them, so the matrix is
/// identical, bit for bit.
///
/// Up to [`CSR_PATTERNS`] patterns, holding at most [`CSR_PATTERN_ENTRIES`] positions in all,
/// are kept, found by a hash of their positions and then compared in full: a time step
/// alternates between a few (with and without its free structures, spec 6.1), and a solve
/// over separate groups has one per group, more than a hundred on a wet surface (spec 5.2.1,
/// step 4). When either limit would be passed they are all dropped and found again as they
/// recur. The bound on positions keeps the memory bounded on a large grid, where each change
/// of the wet set is a new pattern of up to millions of positions: with the count alone, a
/// 190,000-cell surface kept growing by about 1 GB a minute.
#[derive(Debug, Clone, Default)]
pub struct CsrBuilder {
    patterns: std::collections::HashMap<u64, Vec<Pattern>>,
    kept: usize,
    kept_entries: usize,
}

/// Patterns a [`CsrBuilder`] keeps.
pub const CSR_PATTERNS: usize = 2048;

/// Positions, summed over its patterns, that a [`CsrBuilder`] keeps: about 250 MB (each costs
/// up to about 64 bytes in the sorted pattern). A single pattern larger than this is kept
/// alone.
pub const CSR_PATTERN_ENTRIES: usize = 1 << 22;

/// One sorted pattern of a [`CsrBuilder`].
#[derive(Debug, Clone, Default)]
struct Pattern {
    n: usize,
    keys: Vec<(usize, usize)>,
    /// For each stored triplet in sorted order: its index in the expanded triplet list
    /// (each entry, then its mirror when off the diagonal), and whether it opens a new slot.
    order: Vec<(usize, bool)>,
    row_ptr: Vec<usize>,
    col: Vec<usize>,
}

impl CsrBuilder {
    /// An empty builder.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// The matrix [`SymmetricCsr::from_entries`] builds from the same arguments, and with
    /// the same panics.
    pub fn build(&mut self, n: usize, entries: &[(usize, usize, f64)]) -> SymmetricCsr {
        // A cheap multiplicative hash of the positions: a hit is confirmed in full below.
        let mix =
            |h: u64, x: usize| (h.rotate_left(5) ^ x as u64).wrapping_mul(0x517c_c1b7_2722_0a95);
        let key = entries.iter().fold(mix(0, n), |h, e| mix(mix(h, e.0), e.1));
        let same = |p: &Pattern| {
            p.n == n
                && p.keys.len() == entries.len()
                && p.keys.iter().zip(entries).all(|(k, e)| *k == (e.0, e.1))
        };
        let found = self
            .patterns
            .get(&key)
            .and_then(|b| b.iter().position(same));
        let k = if let Some(k) = found {
            k
        } else {
            if self.kept == CSR_PATTERNS
                || (self.kept > 0 && self.kept_entries + entries.len() > CSR_PATTERN_ENTRIES)
            {
                self.patterns.clear();
                self.kept = 0;
                self.kept_entries = 0;
            }
            let bucket = self.patterns.entry(key).or_default();
            bucket.push(Pattern::new(n, entries));
            self.kept += 1;
            self.kept_entries += entries.len();
            bucket.len() - 1
        };
        let p = &self.patterns[&key][k];
        let mut expanded: Vec<f64> = Vec::with_capacity(2 * entries.len());
        for &(i, j, v) in entries {
            assert!(v.is_finite(), "non-finite entry at ({i}, {j})");
            expanded.push(v);
            if i != j {
                expanded.push(v);
            }
        }
        let mut val: Vec<f64> = Vec::with_capacity(p.col.len());
        for &(src, opens) in &p.order {
            let v = expanded[src];
            if opens {
                val.push(v);
            } else {
                *val.last_mut().expect("a previous entry exists") += v;
            }
        }
        SymmetricCsr {
            n,
            row_ptr: p.row_ptr.clone(),
            col: p.col.clone(),
            val,
        }
    }
}

impl Pattern {
    fn new(n: usize, entries: &[(usize, usize, f64)]) -> Self {
        let mut trip: Vec<(usize, usize, usize)> = Vec::with_capacity(2 * entries.len());
        for &(i, j, _) in entries {
            assert!(i < n && j < n, "entry ({i}, {j}) out of range for n = {n}");
            trip.push((i, j, trip.len()));
            if i != j {
                trip.push((j, i, trip.len()));
            }
        }
        // A stable sort, as in `from_entries`, so that duplicates keep their order.
        trip.sort_by_key(|t| (t.0, t.1));
        let mut p = Self {
            n,
            keys: entries.iter().map(|e| (e.0, e.1)).collect(),
            order: Vec::with_capacity(trip.len()),
            row_ptr: vec![0; n + 1],
            col: Vec::with_capacity(trip.len()),
        };
        let mut last: Option<(usize, usize)> = None;
        for (i, j, src) in trip {
            let opens = last != Some((i, j));
            if opens {
                p.col.push(j);
                p.row_ptr[i + 1] += 1;
                last = Some((i, j));
            }
            p.order.push((src, opens));
        }
        for i in 0..n {
            p.row_ptr[i + 1] += p.row_ptr[i];
        }
        p
    }
}

impl SymmetricCsr {
    /// Builds an `n × n` matrix from `(i, j, value)` entries. Entries with `i ≠ j` are added at
    /// both `(i, j)` and `(j, i)`; duplicates are summed. Panics on an index out of range or a
    /// non-finite value.
    #[must_use]
    pub fn from_entries(n: usize, entries: &[(usize, usize, f64)]) -> Self {
        let mut trip: Vec<(usize, usize, f64)> = Vec::with_capacity(2 * entries.len());
        for &(i, j, v) in entries {
            assert!(i < n && j < n, "entry ({i}, {j}) out of range for n = {n}");
            assert!(v.is_finite(), "non-finite entry at ({i}, {j})");
            trip.push((i, j, v));
            if i != j {
                trip.push((j, i, v));
            }
        }
        trip.sort_by_key(|t| (t.0, t.1));
        let mut row_ptr = vec![0; n + 1];
        let mut col = Vec::with_capacity(trip.len());
        let mut val: Vec<f64> = Vec::with_capacity(trip.len());
        let mut last: Option<(usize, usize)> = None;
        for (i, j, v) in trip {
            if last == Some((i, j)) {
                *val.last_mut().expect("a previous entry exists") += v;
            } else {
                col.push(j);
                val.push(v);
                row_ptr[i + 1] += 1;
                last = Some((i, j));
            }
        }
        for i in 0..n {
            row_ptr[i + 1] += row_ptr[i];
        }
        Self {
            n,
            row_ptr,
            col,
            val,
        }
    }

    /// The dimension `n`.
    #[must_use]
    pub fn dim(&self) -> usize {
        self.n
    }

    /// `y = A x`.
    pub fn mul_vec(&self, x: &[f64], y: &mut [f64]) {
        assert!(x.len() == self.n && y.len() == self.n, "dimension mismatch");
        for i in 0..self.n {
            let mut s = 0.0;
            for k in self.row_ptr[i]..self.row_ptr[i + 1] {
                s += self.val[k] * x[self.col[k]];
            }
            y[i] = s;
        }
    }

    /// The diagonal.
    #[must_use]
    pub fn diagonal(&self) -> Vec<f64> {
        let mut d = vec![0.0; self.n];
        for i in 0..self.n {
            for k in self.row_ptr[i]..self.row_ptr[i + 1] {
                if self.col[k] == i {
                    d[i] += self.val[k];
                }
            }
        }
        d
    }

    /// The diagonal, as [`SymmetricCsr::diagonal`] gives it, and the rows with a nonzero
    /// entry off the diagonal, in increasing order: both from one pass over the entries.
    #[must_use]
    pub fn diagonal_and_coupled_rows(&self) -> (Vec<f64>, Vec<usize>) {
        let (mut d, mut coupled) = (Vec::new(), Vec::new());
        self.diagonal_and_coupled_rows_into(&mut d, &mut coupled);
        (d, coupled)
    }

    /// [`Self::diagonal_and_coupled_rows`], into the given vectors, which are cleared first.
    pub fn diagonal_and_coupled_rows_into(&self, d: &mut Vec<f64>, coupled: &mut Vec<usize>) {
        d.clear();
        d.resize(self.n, 0.0);
        coupled.clear();
        for i in 0..self.n {
            let mut off = false;
            for k in self.row_ptr[i]..self.row_ptr[i + 1] {
                if self.col[k] == i {
                    d[i] += self.val[k];
                } else if self.val[k] != 0.0 {
                    off = true;
                }
            }
            if off {
                coupled.push(i);
            }
        }
    }

    /// Stored entries of row `i`.
    #[must_use]
    pub fn row_len(&self, i: usize) -> usize {
        self.row_ptr[i + 1] - self.row_ptr[i]
    }

    /// The entries of row `i` as `(column, value)` pairs.
    pub fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.row_ptr[i]..self.row_ptr[i + 1]).map(move |k| (self.col[k], self.val[k]))
    }

    /// A copy with `d` added to the diagonal. Every diagonal position must already be stored
    /// (true for matrices built with an explicit `(i, i, 0.0)` entry for each `i`); panics
    /// otherwise.
    #[must_use]
    pub fn with_added_diagonal(&self, d: &[f64]) -> Self {
        assert_eq!(d.len(), self.n, "dimension mismatch");
        let mut out = self.clone();
        for i in 0..self.n {
            let k = (self.row_ptr[i]..self.row_ptr[i + 1])
                .find(|&k| self.col[k] == i)
                .unwrap_or_else(|| panic!("row {i} has no stored diagonal"));
            out.val[k] += d[i];
        }
        out
    }

    /// The position of each row's diagonal entry in the stored values, for
    /// [`SymmetricCsr::set_diagonal`].
    ///
    /// # Panics
    ///
    /// If a row has no stored diagonal.
    #[must_use]
    pub fn diagonal_positions(&self) -> Vec<usize> {
        (0..self.n)
            .map(|i| {
                (self.row_ptr[i]..self.row_ptr[i + 1])
                    .find(|&k| self.col[k] == i)
                    .unwrap_or_else(|| panic!("row {i} has no stored diagonal"))
            })
            .collect()
    }

    /// Sets the diagonal to `base`'s plus `d`, in place: the matrix
    /// `base.with_added_diagonal(d)` makes, bit for bit, for a matrix with `base`'s sparsity
    /// (a clone of it), without allocating. `pos` is from [`SymmetricCsr::diagonal_positions`].
    ///
    /// # Panics
    ///
    /// If the sizes disagree.
    pub fn set_diagonal(&mut self, base: &Self, pos: &[usize], d: &[f64]) {
        assert!(
            d.len() == self.n && pos.len() == self.n && base.val.len() == self.val.len(),
            "dimension mismatch"
        );
        for (&k, &di) in pos.iter().zip(d) {
            self.val[k] = base.val[k] + di;
        }
    }

    /// A dense copy, for tests and small problems.
    #[must_use]
    pub fn to_dense(&self) -> Vec<Vec<f64>> {
        let mut a = vec![vec![0.0; self.n]; self.n];
        for (i, row) in a.iter_mut().enumerate() {
            for (j, v) in self.row(i) {
                row[j] += v;
            }
        }
        a
    }
}

/// Stopping rule and limits for [`pcg`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CgOptions {
    /// Stop when `‖r‖₂ ≤ rtol · ‖b‖₂ + atol`.
    pub rtol: f64,
    /// Absolute part of the stopping rule.
    pub atol: f64,
    /// Iteration limit.
    pub max_iter: usize,
    /// In [`solve`], systems of at most this many coupled rows go to the direct solver
    /// whatever their density (spec 5.1); `0`: only sparse networks do.
    pub direct_rows: usize,
    /// Threads a system of at least [`PARALLEL_CG_ROWS`] coupled rows may share its
    /// iteration among. The result does not depend on it (spec 5.3).
    pub threads: usize,
}

impl Default for CgOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-13,
            atol: 0.0,
            max_iter: 10_000,
            direct_rows: 0,
            threads: 1,
        }
    }
}

/// Outcome of [`pcg`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CgStats {
    /// Iterations taken.
    pub iterations: usize,
    /// Final residual norm `‖b − A x‖₂`, recomputed from scratch.
    pub residual: f64,
    /// Whether the stopping rule was met.
    pub converged: bool,
}

/// Jacobi iterations [`pcg`] takes on a large system before it turns to multigrid.
pub const JACOBI_FIRST: usize = 30;

/// Iterations a kept multigrid hierarchy is given before one is built for the matrix at hand
/// (spec 5.1). A hierarchy built for the matrix takes about 15 on the systems measured.
pub const KEPT_MULTIGRID_ITERATIONS: usize = 30;

/// Conjugate gradients over the active rows from the current `x` and its residual `r`, with
/// preconditioner `m`, for at most `limit` iterations; returns the iterations taken.
#[allow(clippy::too_many_arguments)]
fn cg_phase(
    active: &[usize],
    mul: &impl Fn(&[f64], &mut [f64]),
    dot: &impl Fn(&[f64], &[f64]) -> f64,
    mut m: impl FnMut(&[f64], &mut [f64]),
    x: &mut [f64],
    r: &mut [f64],
    target: f64,
    limit: usize,
) -> usize {
    let n = x.len();
    let mut z = vec![0.0; n];
    m(r, &mut z);
    let mut p = z.clone();
    let mut rz = dot(r, &z);
    let mut ap = vec![0.0; n];
    let mut it = 0;
    while it < limit && dot(r, r).sqrt() > target {
        mul(&p, &mut ap);
        let pap = dot(&p, &ap);
        if pap <= 0.0 {
            break; // not positive definite along p, or converged to round-off
        }
        let alpha = rz / pap;
        for &i in active {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        m(r, &mut z);
        let rz_new = dot(r, &z);
        let beta = rz_new / rz;
        rz = rz_new;
        for &i in active {
            p[i] = z[i] + beta * p[i];
        }
        it += 1;
    }
    it
}

/// Solves `A x = b` for symmetric positive definite `A` by preconditioned conjugate gradients,
/// starting from the given `x`. The preconditioner is Jacobi (zero diagonal entries
/// preconditioned by 1). From [`AMG_MIN_ROWS`] coupled rows, a solve not converged after
/// [`JACOBI_FIRST`] iterations restarts from its current iterate preconditioned by one V-cycle
/// of smoothed-aggregation multigrid ([`amg::Amg`]).
///
/// A row with no nonzero entry off its diagonal is its own equation: it is solved directly,
/// and the iteration runs over the other rows only (spec 5.1). On a surface whose dry cells
/// conduct nothing, most rows are such.
pub fn pcg(a: &SymmetricCsr, b: &[f64], x: &mut [f64], opts: CgOptions) -> CgStats {
    pcg_reusing(a, b, x, opts, &mut Multigrid::default())
}

/// A multigrid hierarchy kept from one solve for the next ([`solve_reusing`]): the
/// preconditioner of a system whose matrix differs from the one it was built for. Any
/// symmetric positive definite preconditioner leaves conjugate gradients converging to the
/// same tolerance, so only the iteration count depends on how close the two matrices are
/// (spec 5.1).
#[derive(Debug, Default)]
pub struct Multigrid {
    amg: Option<std::sync::Arc<amg::Amg>>,
    /// Hierarchies built so far.
    pub builds: usize,
    /// Solves that used a kept hierarchy.
    pub reuses: usize,
    /// Kept hierarchies replaced because they no longer fitted the matrix.
    pub stale: usize,
}

/// [`pcg`], keeping its multigrid in `mg` for the next solve: a later solve whose coupled rows
/// are the same goes straight to conjugate gradients preconditioned by it, without the Jacobi
/// iterations or a new setup.
pub fn pcg_reusing(
    a: &SymmetricCsr,
    b: &[f64],
    x: &mut [f64],
    opts: CgOptions,
    mg: &mut Multigrid,
) -> CgStats {
    let n = a.dim();
    assert!(b.len() == n && x.len() == n, "dimension mismatch");
    let (diag, active) = a.diagonal_and_coupled_rows();
    let inv_d: Vec<f64> = diag
        .iter()
        .map(|&d| if d > 0.0 { 1.0 / d } else { 1.0 })
        .collect();
    let target = opts.rtol * norm(b) + opts.atol;
    // Isolated rows: x_i = b_i / a_ii, exactly as one preconditioned step gives it.
    let mut is_active = vec![false; n];
    for &i in &active {
        is_active[i] = true;
    }
    for i in (0..n).filter(|&i| !is_active[i]) {
        if diag[i] != 0.0 {
            x[i] = b[i] / diag[i];
        }
    }
    if active.len() >= PARALLEL_CG_ROWS {
        return pcg_blocked(a, b, x, opts, mg, &active, &inv_d, target);
    }
    let mul_active = |v: &[f64], out: &mut [f64]| {
        for &i in &active {
            let mut s = 0.0;
            for (j, aij) in a.row(i) {
                s += aij * v[j];
            }
            out[i] = s;
        }
    };
    let dot_active = |u: &[f64], v: &[f64]| active.iter().map(|&i| u[i] * v[i]).sum::<f64>();
    let mut r = vec![0.0; n];
    mul_active(x, &mut r);
    for &i in &active {
        r[i] = b[i] - r[i];
    }
    // Jacobi first; a solve still unconverged after JACOBI_FIRST iterations on a large system
    // restarts from where it stands with the multigrid preconditioner (spec 5.1).
    let jacobi = |r: &[f64], z: &mut [f64]| {
        for &i in &active {
            z[i] = r[i] * inv_d[i];
        }
    };
    let large = active.len() >= AMG_MIN_ROWS;
    let kept = large
        && mg
            .amg
            .as_ref()
            .is_some_and(|m| m.active() == active.as_slice());
    let first = if large {
        JACOBI_FIRST.min(opts.max_iter)
    } else {
        opts.max_iter
    };
    let mut it = cg_phase(
        &active,
        &mul_active,
        &dot_active,
        jacobi,
        x,
        &mut r,
        target,
        first,
    );
    let m = (large && it < opts.max_iter && dot_active(&r, &r).sqrt() > target).then(|| {
        if kept {
            mg.reuses += 1;
            mg.amg.take()
        } else {
            mg.builds += 1;
            amg::Amg::new(a, &active).map(std::sync::Arc::new)
        }
    });
    if let Some(None) = m {
        // Semidefinite: no multigrid; Jacobi goes on to the limit.
        it += cg_phase(
            &active,
            &mul_active,
            &dot_active,
            jacobi,
            x,
            &mut r,
            target,
            opts.max_iter - it,
        );
    }
    if let Some(Some(m)) = m {
        mg.amg = Some(m);
        // A kept hierarchy was built for an earlier matrix. If it has not finished the solve
        // within KEPT_MULTIGRID_ITERATIONS, it no longer fits this one: one built for this
        // matrix finishes it (spec 5.1).
        let mut fresh = !kept;
        loop {
            let m = mg.amg.as_ref().expect("a multigrid");
            let (mut rk, mut zk) = (vec![0.0; active.len()], vec![0.0; active.len()]);
            let multigrid = |r: &[f64], z: &mut [f64]| {
                for (k, &i) in active.iter().enumerate() {
                    rk[k] = r[i];
                }
                m.apply(&rk, &mut zk);
                for (k, &i) in active.iter().enumerate() {
                    z[i] = zk[k];
                }
            };
            let limit = if fresh {
                opts.max_iter - it
            } else {
                KEPT_MULTIGRID_ITERATIONS.min(opts.max_iter - it)
            };
            it += cg_phase(
                &active,
                &mul_active,
                &dot_active,
                multigrid,
                x,
                &mut r,
                target,
                limit,
            );
            if fresh || it >= opts.max_iter || dot_active(&r, &r).sqrt() <= target {
                break;
            }
            mg.builds += 1;
            mg.stale += 1;
            match amg::Amg::new(a, &active) {
                Some(m) => mg.amg = Some(std::sync::Arc::new(m)),
                None => break,
            }
            fresh = true;
        }
    }
    // Report the true residual over every row, not the recurrence.
    a.mul_vec(x, &mut r);
    let residual = b
        .iter()
        .zip(&r)
        .map(|(b, ax)| (b - ax) * (b - ax))
        .sum::<f64>()
        .sqrt();
    CgStats {
        iterations: it,
        residual,
        converged: residual <= target.max(f64::MIN_POSITIVE),
    }
}

/// [`pcg_reusing`] on a system of at least [`PARALLEL_CG_ROWS`] coupled rows: the same
/// phases, over the coupled rows alone, with inner products summed in blocks ([`blocked`]) and
/// the iteration shared among `opts.threads` threads. The isolated rows are already solved.
#[allow(clippy::too_many_arguments)]
fn pcg_blocked(
    a: &SymmetricCsr,
    b: &[f64],
    x: &mut [f64],
    opts: CgOptions,
    mg: &mut Multigrid,
    active: &[usize],
    inv_d: &[f64],
    target: f64,
) -> CgStats {
    use blocked::{Coupled, Pre, cg_phase, dot};
    use std::sync::Arc;
    let n = a.dim();
    let threads = opts.threads.max(1);
    let c = Arc::new(Coupled::new(a, active, inv_d));
    let mut xk: Vec<f64> = active.iter().map(|&i| x[i]).collect();
    let bk: Vec<f64> = active.iter().map(|&i| b[i]).collect();
    let mut rk = vec![0.0; active.len()];
    c.residual(&bk, &xk, &mut rk);
    let kept = mg.amg.as_ref().is_some_and(|m| m.active() == active);
    let first = JACOBI_FIRST.min(opts.max_iter);
    let mut it = cg_phase(&c, &Pre::Jacobi, &mut xk, &mut rk, target, first, threads);
    let m = (it < opts.max_iter && dot(&rk, &rk).sqrt() > target).then(|| {
        if kept {
            mg.reuses += 1;
            mg.amg.take()
        } else {
            mg.builds += 1;
            amg::Amg::new(a, active).map(Arc::new)
        }
    });
    if let Some(None) = m {
        // Semidefinite: no multigrid; Jacobi goes on to the limit.
        let limit = opts.max_iter - it;
        it += cg_phase(&c, &Pre::Jacobi, &mut xk, &mut rk, target, limit, threads);
    }
    if let Some(Some(m)) = m {
        mg.amg = Some(m);
        // As in `pcg_reusing`: a kept hierarchy that has not finished within
        // KEPT_MULTIGRID_ITERATIONS is replaced by one built for this matrix.
        let mut fresh = !kept;
        loop {
            let pre = Pre::Multigrid(Arc::clone(mg.amg.as_ref().expect("a multigrid")));
            let limit = if fresh {
                opts.max_iter - it
            } else {
                KEPT_MULTIGRID_ITERATIONS.min(opts.max_iter - it)
            };
            it += cg_phase(&c, &pre, &mut xk, &mut rk, target, limit, threads);
            if fresh || it >= opts.max_iter || dot(&rk, &rk).sqrt() <= target {
                break;
            }
            mg.builds += 1;
            mg.stale += 1;
            match amg::Amg::new(a, active) {
                Some(m) => mg.amg = Some(Arc::new(m)),
                None => break,
            }
            fresh = true;
        }
    }
    for (k, &i) in active.iter().enumerate() {
        x[i] = xk[k];
    }
    // Report the true residual over every row, not the recurrence.
    let mut r = vec![0.0; n];
    a.mul_vec(x, &mut r);
    let residual = b
        .iter()
        .zip(&r)
        .map(|(b, ax)| (b - ax) * (b - ax))
        .sum::<f64>()
        .sqrt();
    CgStats {
        iterations: it,
        residual,
        converged: residual <= target.max(f64::MIN_POSITIVE),
    }
}

/// Solves `a x = b` (spec 5.1): directly by a sparse `L D Lᵀ` factorization ([`ldl`]) where
/// the coupled rows form a sparse network, else, or if the direct solve fails its residual
/// test, by [`pcg`] from where it stands. A direct solve reports no iterations.
pub fn solve(a: &SymmetricCsr, b: &[f64], x: &mut [f64], opts: CgOptions) -> CgStats {
    solve_reusing(a, b, x, opts, &mut Multigrid::default())
}

/// [`solve`], with [`pcg_reusing`]'s multigrid kept in `mg`.
pub fn solve_reusing(
    a: &SymmetricCsr,
    b: &[f64],
    x: &mut [f64],
    opts: CgOptions,
    mg: &mut Multigrid,
) -> CgStats {
    let n = a.dim();
    assert!(b.len() == n && x.len() == n, "dimension mismatch");
    let direct = SOLVE_SCRATCH.with(|s| {
        let s = &mut *s.borrow_mut();
        a.diagonal_and_coupled_rows_into(&mut s.diag, &mut s.active);
        s.saved.clear();
        s.saved.extend_from_slice(x);
        if !ldl::solve_rows(a, b, x, &s.active, opts.direct_rows) {
            return None;
        }
        // Rows that are their own equation, as in `pcg`.
        s.coupled.clear();
        s.coupled.resize(n, false);
        for &i in &s.active {
            s.coupled[i] = true;
        }
        for i in 0..n {
            if !s.coupled[i] && s.diag[i] != 0.0 {
                x[i] = b[i] / s.diag[i];
            }
        }
        s.r.clear();
        s.r.resize(n, 0.0);
        a.mul_vec(x, &mut s.r);
        let residual = b
            .iter()
            .zip(&s.r)
            .map(|(b, ax)| (b - ax) * (b - ax))
            .sum::<f64>()
            .sqrt();
        let target = opts.rtol * norm(b) + opts.atol;
        if residual <= target.max(f64::MIN_POSITIVE) {
            Some(residual)
        } else {
            x.copy_from_slice(&s.saved);
            None
        }
    });
    match direct {
        Some(residual) => CgStats {
            iterations: 0,
            residual,
            converged: true,
        },
        None => pcg_reusing(a, b, x, opts, mg),
    }
}

/// Working arrays for [`solve`], kept per thread so that a solve allocates nothing.
#[derive(Default)]
struct SolveScratch {
    diag: Vec<f64>,
    active: Vec<usize>,
    saved: Vec<f64>,
    coupled: Vec<bool>,
    r: Vec<f64>,
}

thread_local! {
    static SOLVE_SCRATCH: std::cell::RefCell<SolveScratch> =
        std::cell::RefCell::new(SolveScratch::default());
}

/// Dense Cholesky solve of `A x = b` for symmetric positive definite `A`. Returns `None` if a
/// pivot is not positive. Intended for verification and very small systems.
#[must_use]
pub fn dense_cholesky_solve(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i][k] * y[k];
        }
        y[i] = s / l[i][i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in i + 1..n {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    Some(x)
}

/// Euclidean dot product.
#[must_use]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Euclidean norm.
#[must_use]
pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A builder gives the matrix `from_entries` gives, bit for bit, on its first call, on a
    /// repeat of the same positions with new values (duplicates included), and after the
    /// positions change.
    #[test]
    fn builder_matches_from_entries() {
        let a = [
            (0, 0, 2.0),
            (0, 1, -1.0),
            (1, 0, -0.5),
            (2, 2, 1.0),
            (0, 0, 0.1),
        ];
        let b = [
            (0, 0, 3.5),
            (0, 1, -0.25),
            (1, 0, -0.75),
            (2, 2, 1e-9),
            (0, 0, 1e9),
        ];
        let c = [(1, 1, 1.0), (1, 2, -0.3), (0, 0, 0.7)];
        let mut builder = CsrBuilder::new();
        for e in [&a[..], &b[..], &c[..], &a[..]] {
            assert_eq!(builder.build(3, e), SymmetricCsr::from_entries(3, e));
        }
    }

    #[test]
    fn a_builder_keeps_a_bounded_number_of_positions() {
        // Patterns of a quarter of the limit each, all different: the builder never holds
        // more than the limit, and every matrix is still `from_entries`'s.
        let n = 1000;
        let len = CSR_PATTERN_ENTRIES / 4;
        let mut builder = CsrBuilder::new();
        for k in 0..9 {
            let e: Vec<(usize, usize, f64)> = (0..len).map(|i| ((i + k) % n, i % n, 1.0)).collect();
            let m = builder.build(n, &e);
            assert!(builder.kept_entries <= CSR_PATTERN_ENTRIES);
            assert_eq!(builder.kept_entries, (k % 4 + 1) * len);
            if k == 8 {
                assert_eq!(m, SymmetricCsr::from_entries(n, &e));
            }
        }
        // One pattern larger than the limit is kept alone.
        let big: Vec<(usize, usize, f64)> = (0..=CSR_PATTERN_ENTRIES)
            .map(|i| (i % n, i % n, 1.0))
            .collect();
        let _ = builder.build(n, &big);
        assert_eq!((builder.kept, builder.kept_entries), (1, big.len()));
    }

    #[test]
    fn builds_symmetric_and_sums_duplicates() {
        let a =
            SymmetricCsr::from_entries(3, &[(0, 0, 2.0), (0, 1, -1.0), (1, 0, -0.5), (2, 2, 1.0)]);
        let d = a.to_dense();
        assert_eq!(d[0][1], -1.5);
        assert_eq!(d[1][0], -1.5);
        assert_eq!(a.diagonal(), vec![2.0, 0.0, 1.0]);
    }

    #[test]
    fn cholesky_rejects_indefinite() {
        assert!(dense_cholesky_solve(&[vec![1.0, 2.0], vec![2.0, 1.0]], &[1.0, 1.0]).is_none());
    }
}

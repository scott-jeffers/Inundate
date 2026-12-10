//! Sparse symmetric linear algebra for Inundate (design spec Section 5.1).
//!
//! Stage 1a provides compressed sparse row storage for symmetric matrices, a Jacobi-
//! preconditioned conjugate gradient solver, and a dense Cholesky factorization used to verify
//! it in tests. Aggregation AMG and a GPU backend come later; they will plug in behind the same
//! [`SymmetricCsr`] type.

#![forbid(unsafe_code)]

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
/// The last [`CSR_PATTERNS`] patterns are kept, most recent first: a time step can alternate
/// between a few (with and without its free structures, spec 6.1), and with one kept every
/// call sorted again.
#[derive(Debug, Clone, Default)]
pub struct CsrBuilder {
    patterns: Vec<Pattern>,
}

/// Patterns a [`CsrBuilder`] keeps.
pub const CSR_PATTERNS: usize = 4;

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
        let hit = self.patterns.iter().position(|p| {
            p.n == n
                && p.keys.len() == entries.len()
                && p.keys.iter().zip(entries).all(|(k, e)| *k == (e.0, e.1))
        });
        match hit {
            Some(k) => self.patterns[..=k].rotate_right(1),
            None => {
                if self.patterns.len() == CSR_PATTERNS {
                    self.patterns.pop();
                }
                self.patterns.insert(0, Pattern::new(n, entries));
            }
        }
        let p = &self.patterns[0];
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
}

impl Default for CgOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-13,
            atol: 0.0,
            max_iter: 10_000,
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

/// Solves `A x = b` for symmetric positive definite `A` by conjugate gradients with a Jacobi
/// preconditioner, starting from the given `x`. Zero diagonal entries are preconditioned by 1.
pub fn pcg(a: &SymmetricCsr, b: &[f64], x: &mut [f64], opts: CgOptions) -> CgStats {
    let n = a.dim();
    assert!(b.len() == n && x.len() == n, "dimension mismatch");
    let inv_d: Vec<f64> = a
        .diagonal()
        .iter()
        .map(|&d| if d > 0.0 { 1.0 / d } else { 1.0 })
        .collect();
    let mut r = vec![0.0; n];
    a.mul_vec(x, &mut r);
    for i in 0..n {
        r[i] = b[i] - r[i];
    }
    let target = opts.rtol * norm(b) + opts.atol;
    let mut z: Vec<f64> = r.iter().zip(&inv_d).map(|(r, d)| r * d).collect();
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let mut ap = vec![0.0; n];
    let mut it = 0;
    while it < opts.max_iter && norm(&r) > target {
        a.mul_vec(&p, &mut ap);
        let pap = dot(&p, &ap);
        if pap <= 0.0 {
            break; // not positive definite along p, or converged to round-off
        }
        let alpha = rz / pap;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        for i in 0..n {
            z[i] = r[i] * inv_d[i];
        }
        let rz_new = dot(&r, &z);
        let beta = rz_new / rz;
        rz = rz_new;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        it += 1;
    }
    // Report the true residual, not the recurrence.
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

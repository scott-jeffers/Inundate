//! Sparse direct `L D Lᵀ` factorization for the small, sparse systems of pipe networks
//! (design spec 5.1).
//!
//! The systems a time stepper solves repeat their pattern from step to step, so the work is
//! split in two. The symbolic phase, once per pattern, orders the unknowns by minimum degree,
//! finds the factor's nonzero pattern by eliminating the graph, and records where each matrix
//! entry lands and which pairs of entries update which. The numeric phase, once per solve, is
//! then a fixed sequence of multiply-adds over flat arrays, with no search and no allocation
//! beyond its value arrays, and its order of operations is the same on every machine.
//!
//! Written from the textbook algorithm (George and Liu 1981, *Computer Solution of Large
//! Sparse Positive Definite Systems*; minimum degree, Tinney and Walker 1967): no code is
//! taken from any library.

use crate::SymmetricCsr;
use std::cell::RefCell;
use std::cmp::Reverse;
use std::collections::{BTreeSet, BinaryHeap, HashMap};
use std::sync::{Arc, Mutex};

/// Most mean off-diagonal entries per coupled row for which the direct solver is tried: pipe
/// networks are trees or nearly (about 2), a 2D grid has 4. Above it the system goes to
/// conjugate gradients, whose fill-free work suits a grid better (spec 5.1).
pub const DIRECT_MAX_MEAN_DEGREE: f64 = 3.0;

/// Most factor entries, as a multiple of the matrix's strictly lower entries plus its rows,
/// for which a symbolic factorization is kept. Beyond it the ordering failed to keep the fill
/// small and the system goes to conjugate gradients.
pub const DIRECT_MAX_FILL: usize = 8;

/// Patterns whose symbolic factorizations are kept, per thread; when full, all are dropped
/// and found again as they recur.
pub const LDL_PATTERNS: usize = 256;

/// The symbolic factorization of one pattern over a set of coupled rows.
#[derive(Debug)]
pub(crate) struct Symbolic {
    /// The coupled rows, as given (indices into the full matrix).
    rows: Vec<usize>,
    /// `new_of[k]`: the elimination position of `rows[k]`.
    new_of: Vec<usize>,
    /// Column `c` of `L` (elimination order) holds `col_rows[col_ptr[c]..col_ptr[c + 1]]`,
    /// ascending, with values in slots of the same index.
    col_ptr: Vec<usize>,
    col_rows: Vec<usize>,
    /// For each stored value of each coupled row of the matrix, in storage order: its slot,
    /// `nnz_l + c` for the diagonal of column `c`, or `usize::MAX` for the upper triangle
    /// (the same value, stored once below).
    a_slot: Vec<usize>,
    /// Updates of column `c`: `upd[upd_ptr[c]..upd_ptr[c + 1]]`, each `(target, a, b)` for
    /// `v[target] −= v[a] · v[b] / d_c`.
    upd_ptr: Vec<usize>,
    upd: Vec<(u32, u32, u32)>,
}

impl Symbolic {
    /// Minimum-degree ordering and symbolic elimination of the coupled rows `rows` of `a`;
    /// `None` when the factor would exceed [`DIRECT_MAX_FILL`].
    fn new(a: &SymmetricCsr, rows: &[usize]) -> Option<Self> {
        let n = rows.len();
        let mut local = HashMap::with_capacity(n);
        for (k, &i) in rows.iter().enumerate() {
            local.insert(i, k);
        }
        let mut adj: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n];
        let mut lower = 0;
        for (k, &i) in rows.iter().enumerate() {
            for p in a.row_ptr[i]..a.row_ptr[i + 1] {
                let j = a.col[p];
                if j != i
                    && let Some(&m) = local.get(&j)
                {
                    adj[k].insert(m);
                    lower += 1;
                }
            }
        }
        lower /= 2;
        let cap = DIRECT_MAX_FILL * (lower + n);
        // Minimum degree, ties to the lowest index, with a heap of (degree, row) and lazy
        // deletion of stale entries.
        let mut heap: BinaryHeap<Reverse<(usize, usize)>> =
            (0..n).map(|k| Reverse((adj[k].len(), k))).collect();
        let mut done = vec![false; n];
        let mut order = Vec::with_capacity(n);
        let mut structure: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut fill = 0;
        while let Some(Reverse((deg, v))) = heap.pop() {
            if done[v] || deg != adj[v].len() {
                continue;
            }
            done[v] = true;
            order.push(v);
            let nb: Vec<usize> = std::mem::take(&mut adj[v]).into_iter().collect();
            fill += nb.len();
            if fill > cap {
                return None;
            }
            for &x in &nb {
                adj[x].remove(&v);
            }
            for (ai, &x) in nb.iter().enumerate() {
                for &y in &nb[ai + 1..] {
                    adj[x].insert(y);
                    adj[y].insert(x);
                }
            }
            for &x in &nb {
                heap.push(Reverse((adj[x].len(), x)));
            }
            structure[v] = nb;
        }
        let mut new_of = vec![0; n];
        for (c, &v) in order.iter().enumerate() {
            new_of[v] = c;
        }
        let mut col_ptr = Vec::with_capacity(n + 1);
        let mut col_rows = Vec::with_capacity(fill);
        col_ptr.push(0);
        for &v in &order {
            let mut s: Vec<usize> = structure[v].iter().map(|&x| new_of[x]).collect();
            s.sort_unstable();
            col_rows.extend(s);
            col_ptr.push(col_rows.len());
        }
        let nnz_l = col_rows.len();
        let slot = |r: usize, c: usize| -> usize {
            if r == c {
                return nnz_l + c;
            }
            let s = &col_rows[col_ptr[c]..col_ptr[c + 1]];
            col_ptr[c]
                + s.binary_search(&r)
                    .expect("an entry of the matrix is in the factor")
        };
        let mut a_slot = Vec::new();
        for (k, &i) in rows.iter().enumerate() {
            for p in a.row_ptr[i]..a.row_ptr[i + 1] {
                let j = a.col[p];
                let t = match local.get(&j) {
                    Some(&m) => {
                        let (r, c) = (new_of[k], new_of[m]);
                        if r >= c { slot(r, c) } else { usize::MAX }
                    }
                    // A coupling to a row outside the set: not in this system.
                    None => usize::MAX,
                };
                a_slot.push(t);
            }
        }
        let mut upd_ptr = Vec::with_capacity(n + 1);
        let mut upd = Vec::new();
        upd_ptr.push(0);
        for c in 0..n {
            let (lo, hi) = (col_ptr[c], col_ptr[c + 1]);
            for sa in lo..hi {
                for sb in sa..hi {
                    // Entry (row of sb, column row of sa), row ≥ column.
                    let t = slot(col_rows[sb], col_rows[sa]);
                    upd.push((
                        u32::try_from(t).ok()?,
                        u32::try_from(sa).ok()?,
                        u32::try_from(sb).ok()?,
                    ));
                }
            }
            upd_ptr.push(upd.len());
        }
        Some(Self {
            rows: rows.to_vec(),
            new_of,
            col_ptr,
            col_rows,
            a_slot,
            upd_ptr,
            upd,
        })
    }

    /// Factors the coupled rows of `a` and solves for `x` from `b` on them; `false`, with `x`
    /// unchanged, if a pivot is not positive.
    fn solve(&self, a: &SymmetricCsr, b: &[f64], x: &mut [f64]) -> bool {
        SCRATCH.with(|s| self.solve_in(a, b, x, &mut s.borrow_mut()))
    }

    fn solve_in(
        &self,
        a: &SymmetricCsr,
        b: &[f64],
        x: &mut [f64],
        scratch: &mut (Vec<f64>, Vec<f64>),
    ) -> bool {
        let n = self.rows.len();
        let nnz_l = self.col_rows.len();
        let (v, y) = scratch;
        v.clear();
        v.resize(nnz_l + n, 0.0);
        y.clear();
        y.resize(n, 0.0);
        let mut p_all = 0;
        for &i in &self.rows {
            for p in a.row_ptr[i]..a.row_ptr[i + 1] {
                let t = self.a_slot[p_all];
                if t != usize::MAX {
                    v[t] += a.val[p];
                }
                p_all += 1;
            }
        }
        for c in 0..n {
            let d = v[nnz_l + c];
            if d.is_nan() || d <= 0.0 || d.is_infinite() {
                return false;
            }
            for &(t, sa, sb) in &self.upd[self.upd_ptr[c]..self.upd_ptr[c + 1]] {
                let delta = v[sa as usize] * v[sb as usize] / d;
                v[t as usize] -= delta;
            }
            for s in self.col_ptr[c]..self.col_ptr[c + 1] {
                v[s] /= d;
            }
        }
        for (k, &i) in self.rows.iter().enumerate() {
            y[self.new_of[k]] = b[i];
        }
        for c in 0..n {
            let yc = y[c];
            for s in self.col_ptr[c]..self.col_ptr[c + 1] {
                y[self.col_rows[s]] -= v[s] * yc;
            }
        }
        for c in 0..n {
            y[c] /= v[nnz_l + c];
        }
        for c in (0..n).rev() {
            let mut yc = y[c];
            for s in self.col_ptr[c]..self.col_ptr[c + 1] {
                yc -= v[s] * y[self.col_rows[s]];
            }
            y[c] = yc;
        }
        for (k, &i) in self.rows.iter().enumerate() {
            x[i] = y[self.new_of[k]];
        }
        true
    }
}

/// A hash of a pattern: the matrix size, the coupled rows and their column indices.
fn hash_of(a: &SymmetricCsr, rows: &[usize]) -> u64 {
    let mix = |h: u64, x: usize| (h.rotate_left(5) ^ x as u64).wrapping_mul(0x517c_c1b7_2722_0a95);
    let mut h = mix(0x9e37_79b9_7f4a_7c15, a.n);
    for &i in rows {
        h = mix(h, i);
        for &j in &a.col[a.row_ptr[i]..a.row_ptr[i + 1]] {
            h = mix(h, j);
        }
        h = mix(h, usize::MAX);
    }
    h
}

/// A kept pattern: its size, coupled rows, their column indices, and its factorization.
#[derive(Debug)]
struct Kept {
    n: usize,
    rows: Vec<usize>,
    cols: Vec<usize>,
    sym: Option<Arc<Symbolic>>,
}

impl Kept {
    fn matches(&self, a: &SymmetricCsr, rows: &[usize]) -> bool {
        if self.n != a.n || self.rows != rows {
            return false;
        }
        let mut at = 0;
        for &i in rows {
            let c = &a.col[a.row_ptr[i]..a.row_ptr[i + 1]];
            if self.cols.get(at..at + c.len()) != Some(c) {
                return false;
            }
            at += c.len();
        }
        at == self.cols.len()
    }
}

type Cache = HashMap<u64, Vec<Kept>>;

/// The kept patterns, shared by all threads: a solve's groups run on scoped threads that end
/// with the solve, so a per-thread cache would be lost after every solve.
static CACHE: Mutex<Option<(Cache, usize)>> = Mutex::new(None);

thread_local! {
    /// Each thread's working arrays for the numeric factorization.
    static SCRATCH: RefCell<(Vec<f64>, Vec<f64>)> = const { RefCell::new((Vec::new(), Vec::new())) };
}

/// Solves the coupled rows `rows` of `a x = b` directly, leaving the other entries of `x`
/// unchanged; `false` when the direct solver does not apply (too dense a pattern, unless at
/// most `any_density` rows, too much fill, or a pivot that is not positive), and then `x` is
/// unchanged.
pub(crate) fn solve_rows(
    a: &SymmetricCsr,
    b: &[f64],
    x: &mut [f64],
    rows: &[usize],
    any_density: usize,
) -> bool {
    if rows.is_empty() {
        return true;
    }
    let off: usize = rows
        .iter()
        .map(|&i| a.row_ptr[i + 1] - a.row_ptr[i] - 1)
        .sum();
    if rows.len() > any_density && off as f64 > DIRECT_MAX_MEAN_DEGREE * rows.len() as f64 {
        return false;
    }
    let h = hash_of(a, rows);
    let lookup = |c: &Cache| {
        c.get(&h)
            .and_then(|b| b.iter().find(|k| k.matches(a, rows)))
            .map(|k| k.sym.clone())
    };
    let found = {
        let guard = CACHE.lock().unwrap_or_else(|e| e.into_inner());
        guard.as_ref().and_then(|c| lookup(&c.0))
    };
    let sym = match found {
        Some(sym) => sym,
        None => {
            // Built outside the lock, so other threads' solves are not held up.
            let sym = Symbolic::new(a, rows).map(Arc::new);
            let mut guard = CACHE.lock().unwrap_or_else(|e| e.into_inner());
            let c = guard.get_or_insert_with(|| (HashMap::new(), 0));
            if lookup(&c.0).is_none() {
                if c.1 == LDL_PATTERNS {
                    c.0.clear();
                    c.1 = 0;
                }
                let cols = rows
                    .iter()
                    .flat_map(|&i| a.col[a.row_ptr[i]..a.row_ptr[i + 1]].iter().copied())
                    .collect();
                c.0.entry(h).or_default().push(Kept {
                    n: a.n,
                    rows: rows.to_vec(),
                    cols,
                    sym: sym.clone(),
                });
                c.1 += 1;
            }
            sym
        }
    };
    match sym {
        Some(s) => s.solve(a, b, x),
        None => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CgOptions, dense_cholesky_solve, solve};

    /// A small deterministic generator, so the tests need no dependency.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
        fn below(&mut self, n: usize) -> usize {
            ((self.next() * n as f64) as usize).min(n - 1)
        }
    }

    /// A network-like matrix: a Laplacian on `edges` with positive weights plus a positive
    /// diagonal, as the Newton systems are; `dry` rows get only a diagonal.
    fn network(n: usize, edges: &[(usize, usize)], rng: &mut Lcg) -> SymmetricCsr {
        let mut e = Vec::new();
        for i in 0..n {
            e.push((i, i, 1e-3 + rng.next()));
        }
        for &(i, j) in edges {
            let w = 1e-4 + 10.0 * rng.next();
            e.push((i, i, w));
            e.push((j, j, w));
            e.push((i, j, -w));
        }
        SymmetricCsr::from_entries(n, &e)
    }

    fn dense(a: &SymmetricCsr) -> Vec<Vec<f64>> {
        let n = a.dim();
        let mut d = vec![vec![0.0; n]; n];
        for (i, row) in d.iter_mut().enumerate() {
            for p in a.row_ptr[i]..a.row_ptr[i + 1] {
                row[a.col[p]] = a.val[p];
            }
        }
        d
    }

    /// Trees, chains with loops, and networks with isolated rows: the direct solve matches
    /// dense Cholesky, and a repeat with new values (the kept pattern) matches as well.
    #[test]
    fn matches_dense_cholesky() {
        let mut rng = Lcg(7);
        for case in 0..300 {
            let n = 2 + rng.below(120);
            let mut edges = Vec::new();
            for v in 1..n {
                // A random tree, with a few dry (unconnected) rows.
                if rng.next() < 0.05 {
                    continue;
                }
                edges.push((rng.below(v), v));
            }
            for _ in 0..(case % 4) * n / 20 {
                // Loops, as meshed networks have.
                let (i, j) = (rng.below(n), rng.below(n));
                if i != j {
                    edges.push((i.min(j), i.max(j)));
                }
            }
            for repeat in 0..2 {
                let a = network(n, &edges, &mut rng);
                let b: Vec<f64> = (0..n).map(|_| rng.next() - 0.5).collect();
                let want = dense_cholesky_solve(&dense(&a), &b).expect("positive definite");
                let (_, rows) = a.diagonal_and_coupled_rows();
                let mut x = vec![0.0; n];
                if !solve_rows(&a, &b, &mut x, &rows, 0) {
                    // Only a pattern too dense or with too much fill may be refused.
                    let off: usize = rows
                        .iter()
                        .map(|&i| a.row_ptr[i + 1] - a.row_ptr[i] - 1)
                        .sum();
                    assert!(
                        off as f64 > DIRECT_MAX_MEAN_DEGREE * rows.len() as f64
                            || Symbolic::new(&a, &rows).is_none(),
                        "case {case} repeat {repeat}: refused a sparse pattern"
                    );
                    continue;
                }
                let scale = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                for &i in &rows {
                    assert!(
                        (x[i] - want[i]).abs() <= 1e-9 * scale,
                        "case {case} repeat {repeat} row {i}: {} vs {}",
                        x[i],
                        want[i]
                    );
                }
                // `solve` also fills the isolated rows and reports a direct solve.
                let mut y = vec![0.0; n];
                let stats = solve(&a, &b, &mut y, CgOptions::default());
                assert!(stats.converged, "case {case}");
                for i in 0..n {
                    assert!(
                        (y[i] - want[i]).abs() <= 1e-9 * scale,
                        "case {case} row {i}"
                    );
                }
            }
        }
    }

    /// A pattern denser than the criterion is left to conjugate gradients, with `x` unchanged.
    #[test]
    fn refuses_dense_patterns() {
        let n = 12;
        let mut rng = Lcg(3);
        let edges: Vec<(usize, usize)> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .collect();
        let a = network(n, &edges, &mut rng);
        let (_, rows) = a.diagonal_and_coupled_rows();
        let b = vec![1.0; n];
        let mut x = vec![0.25; n];
        assert!(!solve_rows(&a, &b, &mut x, &rows, 0));
        assert!(x.iter().all(|&v| v == 0.25));
        let want = dense_cholesky_solve(&dense(&a), &b).expect("positive definite");
        let stats = solve(&a, &b, &mut x, CgOptions::default());
        assert!(stats.converged && stats.iterations > 0);
        for i in 0..n {
            assert!((x[i] - want[i]).abs() <= 1e-9);
        }
    }

    /// Up to `direct_rows` coupled rows, a dense pattern is solved directly after all.
    #[test]
    fn small_dense_patterns_go_direct_when_asked() {
        let n = 12;
        let mut rng = Lcg(3);
        let edges: Vec<(usize, usize)> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .collect();
        let a = network(n, &edges, &mut rng);
        let b = vec![1.0; n];
        let want = dense_cholesky_solve(&dense(&a), &b).expect("positive definite");
        let mut x = vec![0.0; n];
        let opts = CgOptions {
            direct_rows: n,
            ..CgOptions::default()
        };
        let stats = solve(&a, &b, &mut x, opts);
        assert!(stats.converged && stats.iterations == 0, "{stats:?}");
        for i in 0..n {
            assert!((x[i] - want[i]).abs() <= 1e-9);
        }
        let mut x = vec![0.0; n];
        let stats = solve(
            &a,
            &b,
            &mut x,
            CgOptions {
                direct_rows: n - 1,
                ..opts
            },
        );
        assert!(stats.iterations > 0, "{stats:?}");
    }

    /// A matrix that is not positive definite is refused, with `x` unchanged.
    #[test]
    fn refuses_a_non_positive_pivot() {
        let a = SymmetricCsr::from_entries(
            3,
            &[
                (0, 0, 1.0),
                (1, 1, 1.0),
                (2, 2, 1.0),
                (0, 1, -2.0),
                (1, 2, -0.5),
            ],
        );
        let (_, rows) = a.diagonal_and_coupled_rows();
        let mut x = vec![0.5; 3];
        assert!(!solve_rows(&a, &[1.0, 1.0, 1.0], &mut x, &rows, 0));
        assert_eq!(x, vec![0.5; 3]);
    }
}

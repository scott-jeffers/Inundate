//! Conjugate gradients on a large system in blocks, shared among threads (spec 5.1, 5.3).
//!
//! [`crate::pcg`] hands a system of at least [`PARALLEL_CG_ROWS`] coupled rows to this module.
//! The coupled rows are numbered `0..na` in their order, and every inner product is summed in
//! fixed blocks of [`DOT_BLOCK`] rows: each block from its first row to its last, then the
//! block sums in block order. Threads own whole blocks, so the sums, and with them every
//! iterate, are the same bit for bit whatever the number of threads. Matrix rows are each
//! multiplied by one thread, in their stored order, as on one thread.
//!
//! A thread runs its rows' part of every vector operation and waits at a barrier where a step
//! needs the others' rows: three barriers an iteration with the Jacobi preconditioner, five
//! with the multigrid one, whose V-cycle (Gauss-Seidel smoothing) runs on the first thread.

use crate::SymmetricCsr;
use crate::amg::Amg;
use std::sync::Arc;
use std::sync::atomic::Ordering::{AcqRel, Acquire, Relaxed, Release};
use std::sync::atomic::{AtomicU64, AtomicUsize};

/// Coupled rows from which [`crate::pcg`] sums its inner products in blocks, and may share
/// its iteration among threads. Smaller systems keep the plain row-by-row sums.
pub const PARALLEL_CG_ROWS: usize = 2048;

/// Rows of one block of an inner product.
pub const DOT_BLOCK: usize = 256;

/// Blocks each thread is given at least: fewer and the barriers cost more than the work.
const MIN_BLOCKS_PER_THREAD: usize = 2;

/// The coupled rows of a matrix, renumbered `0..na` in their order. A stored entry in a
/// column that is not coupled (an explicit zero off the diagonal) reads a slot `na` that
/// always holds zero, as the full-length vectors of the row-by-row iteration do.
pub(crate) struct Coupled {
    na: usize,
    ptr: Vec<usize>,
    col: Vec<usize>,
    val: Vec<f64>,
    /// The Jacobi preconditioner: one over each row's diagonal (1 where it is not positive).
    inv_d: Vec<f64>,
}

impl Coupled {
    pub(crate) fn new(a: &SymmetricCsr, active: &[usize], inv_d: &[f64]) -> Self {
        let na = active.len();
        let mut index = vec![na; a.dim()];
        for (k, &i) in active.iter().enumerate() {
            index[i] = k;
        }
        let nnz: usize = active.iter().map(|&i| a.row_len(i)).sum();
        let (mut ptr, mut col, mut val) = (
            Vec::with_capacity(na + 1),
            Vec::with_capacity(nnz),
            Vec::with_capacity(nnz),
        );
        ptr.push(0);
        for &i in active {
            for (j, v) in a.row(i) {
                col.push(index[j]);
                val.push(v);
            }
            ptr.push(col.len());
        }
        let inv_d = active.iter().map(|&i| inv_d[i]).collect();
        Self {
            na,
            ptr,
            col,
            val,
            inv_d,
        }
    }

    /// `out[k] = (A v)_k` for rows `lo..lo + out.len()`; `v` has `na + 1` entries, the last 0.
    fn mul_rows(&self, v: &[f64], lo: usize, out: &mut [f64]) {
        for (k, o) in out.iter_mut().enumerate() {
            let (s, e) = (self.ptr[lo + k], self.ptr[lo + k + 1]);
            let mut sum = 0.0;
            for (&j, &a) in self.col[s..e].iter().zip(&self.val[s..e]) {
                sum += a * v[j];
            }
            *o = sum;
        }
    }

    /// As [`Coupled::mul_rows`], reading `v` from the shared copy.
    fn mul_rows_shared(&self, v: &[AtomicU64], lo: usize, out: &mut [f64]) {
        for (k, o) in out.iter_mut().enumerate() {
            let (s, e) = (self.ptr[lo + k], self.ptr[lo + k + 1]);
            let mut sum = 0.0;
            for (&j, &a) in self.col[s..e].iter().zip(&self.val[s..e]) {
                sum += a * f64::from_bits(v[j].load(Relaxed));
            }
            *o = sum;
        }
    }

    /// `r = b - A x` over the coupled rows.
    pub(crate) fn residual(&self, b: &[f64], x: &[f64], r: &mut [f64]) {
        let mut xz = Vec::with_capacity(self.na + 1);
        xz.extend_from_slice(x);
        xz.push(0.0);
        self.mul_rows(&xz, 0, r);
        for (r, b) in r.iter_mut().zip(b) {
            *r = b - *r;
        }
    }
}

/// One block's inner product, from its first row to its last.
fn block_dot(u: &[f64], v: &[f64]) -> f64 {
    let mut s = 0.0;
    for (a, b) in u.iter().zip(v) {
        s += a * b;
    }
    s
}

/// The inner product summed in blocks of [`DOT_BLOCK`] rows, the block sums in order.
pub(crate) fn dot(u: &[f64], v: &[f64]) -> f64 {
    let mut s = 0.0;
    for (u, v) in u.chunks(DOT_BLOCK).zip(v.chunks(DOT_BLOCK)) {
        s += block_dot(u, v);
    }
    s
}

/// The preconditioner of a phase.
#[derive(Clone)]
pub(crate) enum Pre {
    /// Each row divided by its diagonal.
    Jacobi,
    /// One V-cycle of the multigrid.
    Multigrid(Arc<Amg>),
}

impl Pre {
    fn apply(&self, a: &Coupled, r: &[f64], z: &mut [f64]) {
        match self {
            Pre::Jacobi => {
                for ((z, r), d) in z.iter_mut().zip(r).zip(&a.inv_d) {
                    *z = r * d;
                }
            }
            Pre::Multigrid(m) => m.apply(r, z),
        }
    }
}

/// Threads a phase over `na` rows uses: at most `threads`, each with at least
/// [`MIN_BLOCKS_PER_THREAD`] blocks.
fn threads_for(na: usize, threads: usize) -> usize {
    threads
        .min(na.div_ceil(DOT_BLOCK) / MIN_BLOCKS_PER_THREAD)
        .max(1)
}

/// Conjugate gradients over the coupled rows from `x` and its residual `r`, preconditioned by
/// `pre`, for at most `limit` iterations, until `‖r‖₂ ≤ target`; returns the iterations taken.
/// The iterates do not depend on `threads`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn cg_phase(
    a: &Arc<Coupled>,
    pre: &Pre,
    x: &mut [f64],
    r: &mut [f64],
    target: f64,
    limit: usize,
    threads: usize,
) -> usize {
    let t = threads_for(a.na, threads);
    if t == 1 {
        serial(a, pre, x, r, target, limit)
    } else {
        shared(a, pre, x, r, target, limit, t)
    }
}

fn serial(
    a: &Coupled,
    pre: &Pre,
    x: &mut [f64],
    r: &mut [f64],
    target: f64,
    limit: usize,
) -> usize {
    let na = a.na;
    let mut z = vec![0.0; na];
    pre.apply(a, r, &mut z);
    let mut p = Vec::with_capacity(na + 1);
    p.extend_from_slice(&z);
    p.push(0.0);
    let mut rz = dot(r, &z);
    let mut rr = dot(r, r);
    let mut ap = vec![0.0; na];
    let mut it = 0;
    while it < limit && rr.sqrt() > target {
        a.mul_rows(&p, 0, &mut ap);
        let pap = dot(&p[..na], &ap);
        if pap <= 0.0 {
            break; // not positive definite along p, or converged to round-off
        }
        let alpha = rz / pap;
        for k in 0..na {
            x[k] += alpha * p[k];
            r[k] -= alpha * ap[k];
        }
        pre.apply(a, r, &mut z);
        let rz_new = dot(r, &z);
        rr = dot(r, r);
        let beta = rz_new / rz;
        rz = rz_new;
        for k in 0..na {
            p[k] = z[k] + beta * p[k];
        }
        it += 1;
    }
    it
}

/// A barrier that spins, then yields: the waits between steps of an iteration are a few
/// microseconds, far shorter than parking a thread.
struct SpinBarrier {
    n: usize,
    count: AtomicUsize,
    generation: AtomicUsize,
}

impl SpinBarrier {
    fn new(n: usize) -> Self {
        Self {
            n,
            count: AtomicUsize::new(0),
            generation: AtomicUsize::new(0),
        }
    }

    fn wait(&self) {
        let now = self.generation.load(Acquire);
        if self.count.fetch_add(1, AcqRel) + 1 == self.n {
            self.count.store(0, Relaxed);
            self.generation.fetch_add(1, Release);
        } else {
            let mut spins = 0u32;
            while self.generation.load(Acquire) == now {
                spins = spins.saturating_add(1);
                if spins < 1 << 14 {
                    std::hint::spin_loop();
                } else {
                    std::thread::yield_now();
                }
            }
        }
    }
}

/// What the threads of one phase share.
struct Shared {
    a: Arc<Coupled>,
    pre: Pre,
    target: f64,
    limit: usize,
    /// Thread w owns blocks `bounds[w]..bounds[w + 1]`.
    bounds: Vec<usize>,
    /// The iterate and its residual.
    x: Vec<AtomicU64>,
    r: Vec<AtomicU64>,
    /// The search direction, `na + 1` entries, the last always 0.
    p: Vec<AtomicU64>,
    /// Block sums: `p·Ap`, `r·z`, `r·r`, each `nblocks` long.
    pap: Vec<AtomicU64>,
    rz: Vec<AtomicU64>,
    rr: Vec<AtomicU64>,
    /// The preconditioned residual, from the first thread's V-cycle.
    z: Vec<AtomicU64>,
    barrier: SpinBarrier,
    /// Iterations taken, from the first thread.
    iterations: AtomicUsize,
}

fn zeros(n: usize) -> Vec<AtomicU64> {
    (0..n).map(|_| AtomicU64::new(0.0f64.to_bits())).collect()
}

fn atomics(v: &[f64]) -> Vec<AtomicU64> {
    v.iter().map(|x| AtomicU64::new(x.to_bits())).collect()
}

fn get(v: &AtomicU64) -> f64 {
    f64::from_bits(v.load(Relaxed))
}

fn set(v: &AtomicU64, x: f64) {
    v.store(x.to_bits(), Relaxed);
}

fn total(parts: &[AtomicU64]) -> f64 {
    let mut s = 0.0;
    for p in parts {
        s += get(p);
    }
    s
}

#[allow(clippy::too_many_arguments)]
fn shared(
    a: &Arc<Coupled>,
    pre: &Pre,
    x: &mut [f64],
    r: &mut [f64],
    target: f64,
    limit: usize,
    t: usize,
) -> usize {
    let na = a.na;
    let nblocks = na.div_ceil(DOT_BLOCK);
    let multigrid = matches!(pre, Pre::Multigrid(_));
    let sh = Arc::new(Shared {
        a: Arc::clone(a),
        pre: pre.clone(),
        target,
        limit,
        bounds: (0..=t).map(|w| w * nblocks / t).collect(),
        x: atomics(x),
        r: atomics(r),
        p: zeros(na + 1),
        pap: zeros(nblocks),
        rz: zeros(nblocks),
        rr: zeros(nblocks),
        z: if multigrid { zeros(na) } else { Vec::new() },
        barrier: SpinBarrier::new(t),
        iterations: AtomicUsize::new(0),
    });
    let job_sh = Arc::clone(&sh);
    let job: crate::pool::Job = Arc::new(move |w| worker(&job_sh, w));
    crate::pool::broadcast(t, &job);
    for (d, s) in x.iter_mut().zip(&sh.x) {
        *d = get(s);
    }
    for (d, s) in r.iter_mut().zip(&sh.r) {
        *d = get(s);
    }
    sh.iterations.load(Acquire)
}

/// One thread's part of [`shared`]: its blocks' rows of every vector operation.
fn worker(sh: &Shared, w: usize) {
    let a = &*sh.a;
    let na = a.na;
    let blocks = sh.bounds[w]..sh.bounds[w + 1];
    let lo = (blocks.start * DOT_BLOCK).min(na);
    let hi = (blocks.end * DOT_BLOCK).min(na);
    let m = hi - lo;
    let mut x: Vec<f64> = sh.x[lo..hi].iter().map(get).collect();
    let mut r: Vec<f64> = sh.r[lo..hi].iter().map(get).collect();
    let mut z = vec![0.0; m];
    let mut p = vec![0.0; m];
    let mut ap = vec![0.0; m];
    // The whole residual and its V-cycle, on the first thread only.
    let (mut r_all, mut z_all) = match (&sh.pre, w) {
        (Pre::Multigrid(_), 0) => (vec![0.0; na], vec![0.0; na]),
        _ => (Vec::new(), Vec::new()),
    };
    let precondition =
        |r: &[f64], z: &mut [f64], r_all: &mut Vec<f64>, z_all: &mut Vec<f64>| match &sh.pre {
            Pre::Jacobi => {
                for ((z, r), d) in z.iter_mut().zip(r).zip(&a.inv_d[lo..hi]) {
                    *z = r * d;
                }
            }
            Pre::Multigrid(mg) => {
                for (k, v) in r.iter().enumerate() {
                    set(&sh.r[lo + k], *v);
                }
                sh.barrier.wait();
                if w == 0 {
                    for (d, s) in r_all.iter_mut().zip(&sh.r) {
                        *d = get(s);
                    }
                    mg.apply(r_all, z_all);
                    for (d, s) in sh.z.iter().zip(z_all.iter()) {
                        set(d, *s);
                    }
                }
                sh.barrier.wait();
                for (k, z) in z.iter_mut().enumerate() {
                    *z = get(&sh.z[lo + k]);
                }
            }
        };
    // Block sums of this thread's blocks into `out`.
    let sums = |u: &[f64], v: &[f64], out: &[AtomicU64]| {
        for (b, (u, v)) in blocks
            .clone()
            .zip(u.chunks(DOT_BLOCK).zip(v.chunks(DOT_BLOCK)))
        {
            set(&out[b], block_dot(u, v));
        }
    };
    precondition(&r, &mut z, &mut r_all, &mut z_all);
    p.copy_from_slice(&z);
    for (k, v) in p.iter().enumerate() {
        set(&sh.p[lo + k], *v);
    }
    sums(&r, &z, &sh.rz);
    sums(&r, &r, &sh.rr);
    sh.barrier.wait();
    let mut rz = total(&sh.rz);
    let mut rr = total(&sh.rr);
    let mut it = 0;
    while it < sh.limit && rr.sqrt() > sh.target {
        a.mul_rows_shared(&sh.p, lo, &mut ap);
        sums(&p, &ap, &sh.pap);
        sh.barrier.wait();
        let pap = total(&sh.pap);
        if pap <= 0.0 {
            break; // not positive definite along p, or converged to round-off
        }
        let alpha = rz / pap;
        for k in 0..m {
            x[k] += alpha * p[k];
            r[k] -= alpha * ap[k];
        }
        precondition(&r, &mut z, &mut r_all, &mut z_all);
        sums(&r, &z, &sh.rz);
        sums(&r, &r, &sh.rr);
        sh.barrier.wait();
        let rz_new = total(&sh.rz);
        rr = total(&sh.rr);
        let beta = rz_new / rz;
        rz = rz_new;
        for k in 0..m {
            p[k] = z[k] + beta * p[k];
            set(&sh.p[lo + k], p[k]);
        }
        sh.barrier.wait();
        it += 1;
    }
    for (k, v) in x.iter().enumerate() {
        set(&sh.x[lo + k], *v);
    }
    for (k, v) in r.iter().enumerate() {
        set(&sh.r[lo + k], *v);
    }
    if w == 0 {
        sh.iterations.store(it, Release);
    }
}

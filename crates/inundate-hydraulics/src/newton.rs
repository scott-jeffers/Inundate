//! Nested Newton solution of `V(η) + T η = b` (design spec Sections 4.2 and 5.2).
//!
//! `T` is the weighted graph Laplacian of the conducting links: `T_ii = Σ w`, `T_ik = −w`,
//! `w ≥ 0`. Each `V_i` is a [`VolumeFn`] with its convex split `V = P − Q`. The iteration is the
//! one written out in spec Section 5.2.1.

use inundate_geom::VolumeFn;
use inundate_linalg::{CgOptions, SymmetricCsr, pcg};

/// A conducting link between two volumes, with weight `w ≥ 0` in `T`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Edge {
    /// First volume.
    pub a: usize,
    /// Second volume.
    pub b: usize,
    /// Weight `w = θ² Δt² c_j`, m² (non-negative).
    pub w: f64,
}

/// Limits and tolerances for [`solve`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonOptions {
    /// Converged when every volume's residual `|V_i(η_i) + (T η)_i − b_i|` is at most this, m³.
    pub tol: f64,
    /// Outer (concave-part) iteration limit.
    pub max_outer: usize,
    /// Inner (Newton) iteration limit per outer step.
    pub max_inner: usize,
    /// Linear solver settings for each Newton step.
    pub cg: CgOptions,
}

impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            tol: 1e-9,
            max_outer: 100,
            max_inner: 100,
            cg: CgOptions::default(),
        }
    }
}

/// What happened in [`solve`].
#[derive(Debug, Clone, PartialEq)]
pub struct NewtonStats {
    /// Outer iterations taken (1 when every volume function is convex).
    pub outer: usize,
    /// Inner Newton steps over all outer iterations.
    pub inner: usize,
    /// Largest final residual over all volumes, m³.
    pub max_residual: f64,
    /// Whether every outer iterate was at or above the previous one (spec 5.2.1, step 2).
    pub outer_monotone: bool,
    /// Whether, within each outer step, every inner iterate after the first was at or below
    /// the previous one (spec 5.2.1, step 3).
    pub inner_monotone: bool,
}

/// Why [`solve`] failed.
#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    /// Input lengths disagree, an index is out of range, or a value is invalid.
    BadInput(String),
    /// An isolated volume would need a negative or unreachable volume.
    Infeasible {
        /// The volume.
        index: usize,
        /// The volume it would need, m³.
        target: f64,
    },
    /// The iteration hit a limit. The levels hold the last iterate.
    NotConverged(NewtonStats),
}

impl std::fmt::Display for SolveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::BadInput(s) => write!(f, "bad input: {s}"),
            Self::Infeasible { index, target } => {
                write!(f, "volume {index} cannot hold the required {target} m³")
            }
            Self::NotConverged(s) => write!(f, "nested Newton did not converge: {s:?}"),
        }
    }
}

impl std::error::Error for SolveError {}

/// Relative slack when judging monotonicity, to ignore round-off.
const MONO_SLACK: f64 = 1e-9;

/// Solves `V(η) + T η = b`. On entry `eta` holds the starting levels (normally the previous
/// time level); on success it holds the solution.
///
/// # Errors
///
/// [`SolveError`] on bad input, an infeasible isolated volume, or non-convergence.
pub fn solve(
    volumes: &[VolumeFn],
    edges: &[Edge],
    b: &[f64],
    eta: &mut [f64],
    opts: &NewtonOptions,
) -> Result<NewtonStats, SolveError> {
    let n = volumes.len();
    if b.len() != n || eta.len() != n {
        return Err(SolveError::BadInput(
            "volumes, b and eta must have equal length".into(),
        ));
    }
    let mut connected = vec![false; n];
    let mut entries: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 0.0)).collect();
    for e in edges {
        if e.a >= n || e.b >= n || e.a == e.b || !(e.w.is_finite() && e.w >= 0.0) {
            return Err(SolveError::BadInput(format!("invalid edge {e:?}")));
        }
        if e.w > 0.0 {
            connected[e.a] = true;
            connected[e.b] = true;
            entries.extend([(e.a, e.a, e.w), (e.b, e.b, e.w), (e.a, e.b, -e.w)]);
        }
    }
    if b.iter().chain(eta.iter()).any(|x| !x.is_finite()) {
        return Err(SolveError::BadInput(
            "non-finite b or starting level".into(),
        ));
    }
    let t = SymmetricCsr::from_entries(n, &entries);

    // Step 4: isolated volumes are scalar equations.
    for i in (0..n).filter(|&i| !connected[i]) {
        eta[i] =
            solve_scalar(&volumes[i], b[i], eta[i], opts.tol).ok_or(SolveError::Infeasible {
                index: i,
                target: b[i],
            })?;
    }

    let start: Vec<f64> = eta.to_vec();
    let all_convex = volumes.iter().all(VolumeFn::is_convex);
    // Step 2: the outer iteration starts from each volume's lowest point, where q = 0.
    let mut eta_m: Vec<f64> = (0..n)
        .map(|i| {
            if connected[i] {
                volumes[i].bottom().min(start[i])
            } else {
                start[i]
            }
        })
        .collect();
    let mut stats = NewtonStats {
        outer: 0,
        inner: 0,
        max_residual: f64::INFINITY,
        outer_monotone: true,
        inner_monotone: true,
    };
    let mut tx = vec![0.0; n];
    let mut r = vec![0.0; n];

    while stats.outer < opts.max_outer {
        stats.outer += 1;
        let qm: Vec<f64> = (0..n).map(|i| volumes[i].q_slope(eta_m[i])).collect();
        let big_qm: Vec<f64> = (0..n).map(|i| volumes[i].q(eta_m[i])).collect();
        // Linearized residual of the inner problem at x.
        let inner_residual = |x: &[f64], tx: &mut [f64], r: &mut [f64]| {
            t.mul_vec(x, tx);
            for i in 0..n {
                r[i] = if connected[i] {
                    volumes[i].p(x[i]) - big_qm[i] - qm[i] * (x[i] - eta_m[i]) + tx[i] - b[i]
                } else {
                    0.0
                };
            }
        };
        // Step 3: Newton on the convex inner problem, from at or above eta^m.
        let mut x: Vec<f64> = (0..n).map(|i| eta_m[i].max(start[i])).collect();
        let mut prev: Option<Vec<f64>> = None;
        let mut steps = 0;
        loop {
            inner_residual(&x, &mut tx, &mut r);
            if max_abs(&r) <= opts.tol {
                break;
            }
            if steps == opts.max_inner {
                stats.max_residual = max_abs(&r);
                eta.copy_from_slice(&x);
                return Err(SolveError::NotConverged(stats));
            }
            let d: Vec<f64> = (0..n)
                .map(|i| {
                    if connected[i] {
                        (volumes[i].p_slope(x[i]) - qm[i]).max(0.0)
                    } else {
                        1.0 // decoupled identity row; its residual is zero
                    }
                })
                .collect();
            let m = t.with_added_diagonal(&d);
            let rhs: Vec<f64> = r.iter().map(|v| -v).collect();
            let mut delta = vec![0.0; n];
            let cg = pcg(&m, &rhs, &mut delta, opts.cg);
            if !cg.converged && cg.residual > opts.tol {
                stats.max_residual = max_abs(&r);
                eta.copy_from_slice(&x);
                return Err(SolveError::NotConverged(stats));
            }
            for i in 0..n {
                x[i] += delta[i];
            }
            // Compare from the second step on: the first may move either way.
            if let (true, Some(p)) = (steps >= 1, &prev)
                && x.iter()
                    .zip(p)
                    .any(|(a, b)| *a > *b + MONO_SLACK * (1.0 + b.abs()))
            {
                stats.inner_monotone = false;
            }
            prev = Some(x.clone());
            steps += 1;
            stats.inner += 1;
        }
        if stats.outer > 1
            && x.iter()
                .zip(&eta_m)
                .any(|(a, b)| *a < *b - MONO_SLACK * (1.0 + b.abs()))
        {
            stats.outer_monotone = false;
        }
        eta_m = x;
        // Outer convergence: the true residual.
        t.mul_vec(&eta_m, &mut tx);
        for i in 0..n {
            r[i] = if connected[i] {
                volumes[i].volume(eta_m[i]) + tx[i] - b[i]
            } else {
                volumes[i].volume(eta_m[i]) - b[i]
            };
        }
        stats.max_residual = max_abs(&r);
        if stats.max_residual <= opts.tol || all_convex {
            eta.copy_from_slice(&eta_m);
            if stats.max_residual <= opts.tol {
                return Ok(stats);
            }
            return Err(SolveError::NotConverged(stats));
        }
    }
    eta.copy_from_slice(&eta_m);
    Err(SolveError::NotConverged(stats))
}

/// Solves `V(η) = target` for one volume. Returns `None` if `target < 0` or `V` cannot reach
/// it. For `target = 0` the level is kept if already dry, else set to the bottom.
fn solve_scalar(v: &VolumeFn, target: f64, eta0: f64, tol: f64) -> Option<f64> {
    if target < -tol {
        return None;
    }
    if target <= tol {
        return Some(eta0.min(v.bottom()));
    }
    let lo0 = v.bottom();
    let mut hi = lo0 + 1.0;
    let mut tries = 0;
    while v.volume(hi) < target {
        hi = lo0 + 2.0 * (hi - lo0);
        tries += 1;
        if tries > 200 {
            return None; // bounded volume (for example a sealed full pipe)
        }
    }
    let mut lo = lo0;
    // Bisection to the last representable step: robust for any monotone V.
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if v.volume(mid) < target {
            lo = mid
        } else {
            hi = mid
        }
    }
    Some(hi)
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

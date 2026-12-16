//! Nested Newton solution of `V(η) + T η = b` (design spec Sections 4.2 and 5.2).
//!
//! `T` is the weighted graph Laplacian of the conducting links: `T_ii = Σ w`, `T_ik = −w`,
//! `w ≥ 0`. Each `V_i` is a [`VolumeFn`] with its convex split `V = P − Q`. The iteration is the
//! one written out in spec Section 5.2.1.

use inundate_geom::VolumeFn;
use inundate_linalg::{CgOptions, CsrBuilder, Multigrid, PARALLEL_CG_ROWS, solve_reusing};
use std::cell::RefCell;

thread_local! {
    /// The sparsity pattern of the last solve on this thread, reused while it repeats.
    static CSR_BUILDER: RefCell<CsrBuilder> = RefCell::new(CsrBuilder::new());
}

/// The kept patterns of each worker slot of a threaded solve. A solve's groups run on scoped
/// threads that end with the solve, so their own `CSR_BUILDER`s would be lost after every
/// solve, and every group's pattern sorted again (on the small 1D/2D models that made 4
/// threads slower than 1, `docs/results/small1d2d-threads.md`). Worker `t` takes slot `t`'s
/// builder for its run and hands it back. The groups' assignment to workers is fixed (largest
/// first, to the least-loaded), so a group usually returns to the slot that kept its pattern.
/// A builder only caches: which one a group meets never changes its matrix.
static WORKER_BUILDERS: std::sync::Mutex<Vec<CsrBuilder>> = std::sync::Mutex::new(Vec::new());

/// Runs `f` on this thread with worker slot `t`'s kept patterns as its `CSR_BUILDER`.
fn with_worker_builder<R>(t: usize, f: impl FnOnce() -> R) -> R {
    let taken = {
        let mut slots = WORKER_BUILDERS.lock().unwrap_or_else(|e| e.into_inner());
        if slots.len() <= t {
            slots.resize_with(t + 1, CsrBuilder::new);
        }
        std::mem::take(&mut slots[t])
    };
    CSR_BUILDER.with(|b| *b.borrow_mut() = taken);
    let r = f();
    let back = CSR_BUILDER.with(|b| std::mem::take(&mut *b.borrow_mut()));
    WORKER_BUILDERS.lock().unwrap_or_else(|e| e.into_inner())[t] = back;
    r
}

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

/// Isolated volumes below which their scalar solves are not shared among threads.
pub const PARALLEL_MIN_SCALARS: usize = 512;

/// One group's levels and the result of its solve.
type GroupResult = (Vec<f64>, Result<NewtonStats, SolveError>);

/// Connected volumes below which a solve's groups are not shared among threads: thread
/// start-up (about 90 µs for three threads, `docs/results/implicit-threads.md`) would cost
/// more than the work. At 256 it made plane_h20 (722 cells) 18 % slower on 4 threads.
pub const PARALLEL_MIN_ROWS: usize = 2048;

/// Limits and tolerances for [`solve`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonOptions {
    /// Absolute part of the convergence test, as a level, m. Volume `i` has converged when its
    /// residual `|V_i(η_i) + (T η)_i − b_i|` is at most
    /// `atol_level · A_i + rtol · scale_i + ATOL_FLOOR`, where `A_i` is the volume's full plan
    /// area (so the test means the same thing for a 1 cm² cell and a 1 ha pond) and `scale_i`
    /// is the sum of the magnitudes of the terms in the residual.
    pub atol_level: f64,
    /// Relative part of the convergence test: round-off grows with the size of the terms.
    pub rtol: f64,
    /// Outer (concave-part) iteration limit.
    pub max_outer: usize,
    /// Inner (Newton) iteration limit per outer step.
    pub max_inner: usize,
    /// Linear solver settings for each Newton step.
    pub cg: CgOptions,
    /// Start the outer iteration from the starting levels rather than from each volume's lowest
    /// point (spec 5.2, step 2). The tangent of `Q` lies below `Q` wherever it is taken, so the
    /// first outer solution is still at or below the true solution; if that first inner problem
    /// cannot be solved, the iteration restarts from the lowest points.
    pub warm_start: bool,
    /// With a warm start, first try at most this many steps of plain Newton on `V` itself
    /// (spec 5.2.1, step 2a). The nested iteration takes over, from the starting levels, as soon
    /// as the largest residual ratio fails to fall. `0` turns the plain phase off.
    pub plain_newton_steps: usize,
    /// Threads over which the independent groups of a solve are shared (spec 5.3). The levels
    /// do not depend on it: each group is solved alone, and the groups are merged in order.
    pub threads: usize,
}

impl NewtonOptions {
    /// The linear solver settings, with this solve's threads (spec 5.3).
    #[must_use]
    pub fn cg_shared(&self) -> CgOptions {
        CgOptions {
            threads: self.threads,
            ..self.cg
        }
    }
}

impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            atol_level: 1e-12,
            rtol: 1e-12,
            max_outer: 100,
            max_inner: 100,
            // Each Newton step needs an accurate step, not an exact one: the Newton loop's own
            // test (atol, rtol) decides convergence. 1e-10 of the current residual keeps the
            // step error far below MONO_SLACK and the final residual at round-off.
            cg: CgOptions {
                rtol: 1e-10,
                atol: 0.0,
                max_iter: 10_000,
                direct_rows: 0,
                threads: 1,
            },
            warm_start: true,
            plain_newton_steps: PLAIN_NEWTON_STEPS,
            threads: 1,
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
    /// Largest final residual relative to its volume's tolerance (at most 1 when converged).
    pub max_residual_ratio: f64,
    /// Whether every outer iterate was at or above the previous one (spec 5.2.1, step 2).
    pub outer_monotone: bool,
    /// Whether, within each outer step, every inner iterate after the first lay at or above
    /// the inner solution (spec 5.2.1, step 3). Checked as the theorem states it: the inner
    /// residual is non-negative within the solver tolerance, which for this class of systems
    /// implies the iterate is at or above the solution. (Comparing raw levels is not robust:
    /// in ill-conditioned systems round-off moves levels by more than any fixed slack.)
    pub inner_monotone: bool,
    /// Linear solves (Newton steps) actually done, including any of a warm start that was
    /// abandoned for a cold one: the solver's work, for performance measurement.
    pub linear_solves: usize,
    /// Conjugate-gradient iterations over all those linear solves.
    pub cg_iterations: usize,
    /// Of the linear solves, those of the plain-Newton phase (step 2a), kept or abandoned.
    pub plain_linear_solves: usize,
    /// Of the conjugate-gradient iterations, those of the plain-Newton phase.
    pub plain_cg_iterations: usize,
    /// Of the plain-Newton linear solves, the local ones: on the rows still away from the
    /// solution and their neighbours only (step 2a).
    pub local_linear_solves: usize,
    /// Linear solves whose conjugate gradient stopped short of its tolerance (at its
    /// iteration limit), whether or not Newton then accepted the step.
    pub unconverged_linear_solves: usize,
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

/// Smallest absolute tolerance on any volume's residual, m³ (for volumes with no plan area).
pub const ATOL_FLOOR: f64 = 1e-15;

/// The inner iteration stops at this fraction of the tolerance, so that its solution passes
/// the outer test with a margin. The inner residual (`P` less the tangent of `Q`) and the
/// outer one (`V`) are rounded differently. With the full tolerance on both, an inner solution
/// at the edge of its test failed the outer test by a few parts in 10⁵, and the next inner
/// iteration, starting there, accepted it again without a step: the outer iteration stalled
/// until its limit (a pipe surcharging under a free-surface reach, spec 5.2.1).
const INNER_FRACTION: f64 = 0.5;
/// Inner steps allowed to the first, warm-started outer iteration before it restarts cold.
/// Converging inner iterations took at most 7 steps on the Bellinge snapshots.
const WARM_MAX_INNER: usize = 20;

/// Plain Newton steps tried from a warm start before the nested iteration (spec 5.2.1, step
/// 2a). On the Bellinge fast-loop snapshots a plain phase that converged took at most 7.
pub const PLAIN_NEWTON_STEPS: usize = 8;

/// Plain Newton moves only the rows still away from the solution, and their neighbours, in
/// systems of at least this many volumes (spec 5.2.1, step 2a). Smaller systems, every 1D
/// network tested among them, take whole-system steps as before.
pub const LOCAL_MIN_ROWS: usize = 4096;
/// A row is still away from the solution while its residual ratio exceeds this.
const LOCAL_RATIO: f64 = 1e-3;
/// Rings of neighbours added around those rows.
const LOCAL_RINGS: usize = 1;
/// Local steps only while the rows they move are at most this share of the system.
const LOCAL_MAX_SHARE: f64 = 0.25;
/// Steps of either kind allowed, as a multiple of the whole-system steps allowed.
const LOCAL_STEPS_FACTOR: usize = 4;

/// Each volume's conducting links and anchors, as positions in the edge and anchor lists, in
/// list order (spec 5.2.1, step 2a).
struct Incidence {
    start: Vec<usize>,
    edges: Vec<usize>,
    anchor_start: Vec<usize>,
    anchors: Vec<usize>,
}

impl Incidence {
    fn new(n: usize, live: &[&Edge], anchors: &[(usize, f64, f64)]) -> Self {
        let mut count = vec![0usize; n + 1];
        for e in live {
            count[e.a + 1] += 1;
            if e.b != e.a {
                count[e.b + 1] += 1;
            }
        }
        for i in 0..n {
            count[i + 1] += count[i];
        }
        let start = count.clone();
        let mut fill = count;
        let mut edges = vec![0; start[n]];
        for (k, e) in live.iter().enumerate() {
            edges[fill[e.a]] = k;
            fill[e.a] += 1;
            if e.b != e.a {
                edges[fill[e.b]] = k;
                fill[e.b] += 1;
            }
        }
        let mut acount = vec![0usize; n + 1];
        for &(i, _, _) in anchors {
            acount[i + 1] += 1;
        }
        for i in 0..n {
            acount[i + 1] += acount[i];
        }
        let anchor_start = acount.clone();
        let mut afill = acount;
        let mut list = vec![0; anchor_start[n]];
        for (k, &(i, _, _)) in anchors.iter().enumerate() {
            list[afill[i]] = k;
            afill[i] += 1;
        }
        Self {
            start,
            edges,
            anchor_start,
            anchors: list,
        }
    }

    /// The volumes joined to `i` by a conducting link.
    fn neighbours<'a>(&'a self, i: usize, live: &'a [&Edge]) -> impl Iterator<Item = usize> + 'a {
        self.edges[self.start[i]..self.start[i + 1]]
            .iter()
            .map(move |&k| if live[k].a == i { live[k].b } else { live[k].a })
    }

    /// Row `i` of the whole-system flux pass (`f`, `mag`), alone: the same terms in the same
    /// order, so bit for bit the same values.
    #[allow(clippy::too_many_arguments)]
    fn flux_row(
        &self,
        i: usize,
        x: &[f64],
        live: &[&Edge],
        anchors: &[(usize, f64, f64)],
        datum: f64,
        f: &mut [f64],
        mag: &mut [f64],
    ) {
        let (mut fi, mut mi) = (0.0, 0.0);
        for &k in &self.edges[self.start[i]..self.start[i + 1]] {
            let e = live[k];
            let v = e.w * (x[e.a] - x[e.b]);
            if e.a == i {
                fi += v;
            }
            if e.b == i {
                fi -= v;
            }
            let m = v.abs() + 1e-2 * e.w * (x[e.a].abs() + x[e.b].abs());
            mi += m;
            if e.a == e.b {
                mi += m;
            }
        }
        for &k in &self.anchors[self.anchor_start[i]..self.anchor_start[i + 1]] {
            let (_, w, head) = anchors[k];
            let v = w * (x[i] - (head - datum));
            fi += v;
            mi += v.abs() + 1e-2 * w * (x[i].abs() + (head - datum).abs());
        }
        f[i] = fi;
        mag[i] = mi;
    }
}

/// How far above its bed each volume's inner iteration starts, m.
const START_ABOVE_BED: f64 = 1e-6;

/// Relative offset at which the inner iteration reads the slope of `P` (just above the
/// iterate, so at a kink it takes the right derivative).
const SLOPE_PROBE: f64 = 1e-12;

/// Relative slack when judging monotonicity, to ignore round-off.
const MONO_SLACK: f64 = 1e-9;

/// [`solve`], leaving out the still volumes first. A volume is still when no conducting link
/// or anchor touches it (`w > 0`), `b_i = 0`, and its starting level is finite and at or below
/// `beds[i]`, a lower bound on its bed (`VolumeFn::bottom`). [`solve`] would hold such a volume
/// to its scalar solve, which for `b_i = 0` keeps a level at or below the bed (spec 5.2.1,
/// step 4), so its level is left as it is and the rest are solved without it.
///
/// The levels, statistics and errors are those of [`solve`] on the whole system, bit for bit.
/// The volumes left are taken in their order, with their conducting links and anchors in
/// theirs, so the connected groups, the order in which they are numbered and the system each
/// group is solved as are unchanged; an isolated volume's scalar solve depends on that volume
/// alone. An infeasible volume is reported by its index in the whole system. On a mostly dry
/// surface most volumes are still, and touching each one's geometry on every solve cost more
/// than the solve of the wet ones (`docs/results/still-volumes.md`).
///
/// # Errors
///
/// As [`solve`].
pub fn solve_with_beds<V: std::borrow::Borrow<VolumeFn>>(
    volumes: &[V],
    beds: &[f64],
    edges: &[Edge],
    anchors: &[(usize, f64, f64)],
    b: &[f64],
    eta: &mut [f64],
    opts: &NewtonOptions,
) -> Result<NewtonStats, SolveError> {
    still_left_out(volumes, beds, None, edges, anchors, b, eta, opts)
}

/// [`solve_with_beds`], given each volume's `VolumeFn::bottom` and `VolumeFn::full_area`
/// exactly in `bottoms` and `full_areas`, as the step keeps them for its fixed volume
/// functions. `beds` is as for [`solve_with_beds`]. Neither is evaluated again on any solve of
/// the step's passes: a manhole's bottom and full area walk all its parts. The levels,
/// statistics and errors are those of [`solve_with_beds`], bit for bit.
///
/// # Errors
///
/// As [`solve`].
#[allow(clippy::too_many_arguments)]
pub fn solve_with_known<V: std::borrow::Borrow<VolumeFn>>(
    volumes: &[V],
    beds: &[f64],
    bottoms: &[f64],
    full_areas: &[f64],
    edges: &[Edge],
    anchors: &[(usize, f64, f64)],
    b: &[f64],
    eta: &mut [f64],
    opts: &NewtonOptions,
) -> Result<NewtonStats, SolveError> {
    if bottoms.len() != volumes.len() || full_areas.len() != volumes.len() {
        return Err(SolveError::BadInput(
            "volumes, bottoms and full areas must have equal length".into(),
        ));
    }
    still_left_out(
        volumes,
        beds,
        Some((bottoms, full_areas)),
        edges,
        anchors,
        b,
        eta,
        opts,
    )
}

#[allow(clippy::too_many_arguments)]
fn still_left_out<V: std::borrow::Borrow<VolumeFn>>(
    volumes: &[V],
    beds: &[f64],
    known: Option<(&[f64], &[f64])>,
    edges: &[Edge],
    anchors: &[(usize, f64, f64)],
    b: &[f64],
    eta: &mut [f64],
    opts: &NewtonOptions,
) -> Result<NewtonStats, SolveError> {
    let n = volumes.len();
    if b.len() != n || eta.len() != n || beds.len() != n {
        return Err(SolveError::BadInput(
            "volumes, beds, b and eta must have equal length".into(),
        ));
    }
    // The same checks as `solve`, in the same order, so that bad input is reported alike.
    let mut live = vec![false; n];
    for &(i, w, head) in anchors {
        if i >= n || !(w.is_finite() && w >= 0.0) || !head.is_finite() {
            return Err(SolveError::BadInput(format!(
                "invalid anchor ({i}, {w}, {head})"
            )));
        }
        if w > 0.0 {
            live[i] = true;
        }
    }
    for e in edges {
        if e.a >= n || e.b >= n || e.a == e.b || !(e.w.is_finite() && e.w >= 0.0) {
            return Err(SolveError::BadInput(format!("invalid edge {e:?}")));
        }
        if e.w > 0.0 {
            live[e.a] = true;
            live[e.b] = true;
        }
    }
    // A still volume's scalar solve keeps its level only if its tolerance is not negative.
    let tolerance_ok = opts.atol_level >= 0.0 && opts.rtol >= 0.0;
    let keep: Vec<usize> = (0..n)
        .filter(|&i| {
            let still = !live[i] && b[i] == 0.0 && eta[i].is_finite() && eta[i] <= beds[i];
            !(still && tolerance_ok)
        })
        .collect();
    if keep.len() == n {
        return match known {
            Some((bottoms, fulls)) => solve_known_beds(
                volumes,
                bottoms,
                Some(fulls),
                edges,
                anchors,
                b,
                eta,
                opts,
                false,
            ),
            None => solve(volumes, edges, anchors, b, eta, opts),
        };
    }
    let mut local = vec![usize::MAX; n];
    for (k, &i) in keep.iter().enumerate() {
        local[i] = k;
    }
    let sub_volumes: Vec<&VolumeFn> = keep.iter().map(|&i| volumes[i].borrow()).collect();
    let mut sub_edges: Vec<Edge> = Vec::with_capacity(edges.len());
    sub_edges.extend(edges.iter().filter(|e| e.w > 0.0).map(|e| Edge {
        a: local[e.a],
        b: local[e.b],
        w: e.w,
    }));
    let sub_anchors: Vec<(usize, f64, f64)> = anchors
        .iter()
        .filter(|a| a.1 > 0.0)
        .map(|&(i, w, head)| (local[i], w, head))
        .collect();
    let sub_b: Vec<f64> = keep.iter().map(|&i| b[i]).collect();
    let mut sub_eta: Vec<f64> = keep.iter().map(|&i| eta[i]).collect();
    let r = match known {
        Some((bottoms, fulls)) => {
            let sub_bottoms: Vec<f64> = keep.iter().map(|&i| bottoms[i]).collect();
            let sub_fulls: Vec<f64> = keep.iter().map(|&i| fulls[i]).collect();
            solve_known_beds(
                &sub_volumes,
                &sub_bottoms,
                Some(&sub_fulls),
                &sub_edges,
                &sub_anchors,
                &sub_b,
                &mut sub_eta,
                opts,
                false,
            )
        }
        None => solve(
            &sub_volumes,
            &sub_edges,
            &sub_anchors,
            &sub_b,
            &mut sub_eta,
            opts,
        ),
    };
    for (k, &i) in keep.iter().enumerate() {
        eta[i] = sub_eta[k];
    }
    r.map_err(|e| match e {
        SolveError::Infeasible { index, target } => SolveError::Infeasible {
            index: keep[index],
            target,
        },
        e => e,
    })
}

/// Solves `V(η) + T η = b`. On entry `eta` holds the starting levels (normally the previous
/// time level); on success it holds the solution.
///
/// `anchors` lists links from a volume to fixed-head boundaries as `(volume, w, head)`. Each
/// adds `w (η_volume − head)` to that volume's equation: `w` to `T`'s diagonal, and the head
/// term kept separate so that residuals are computed from level differences, not from large
/// absolute levels. Pass an empty slice for none.
///
/// # Errors
///
/// [`SolveError`] on bad input, an infeasible isolated volume, or non-convergence.
pub fn solve<V: std::borrow::Borrow<VolumeFn>>(
    volumes: &[V],
    edges: &[Edge],
    anchors: &[(usize, f64, f64)],
    b: &[f64],
    eta: &mut [f64],
    opts: &NewtonOptions,
) -> Result<NewtonStats, SolveError> {
    let beds: Vec<f64> = volumes.iter().map(|v| v.borrow().bottom()).collect();
    solve_known_beds(volumes, &beds, None, edges, anchors, b, eta, opts, false)
}

/// [`solve`], given each volume's `VolumeFn::bottom` in `beds`, exactly. A manhole's bottom is
/// the lowest of its parts, found by a search; found once in [`solve`], it is handed to each
/// group's solve rather than found again there. `one_group`: the volumes are one connected
/// group, every one of them joined by a conducting link or anchor (a group's own solve).
#[allow(clippy::too_many_arguments)]
fn solve_known_beds<V: std::borrow::Borrow<VolumeFn>>(
    volumes: &[V],
    beds: &[f64],
    full_areas: Option<&[f64]>,
    edges: &[Edge],
    anchors: &[(usize, f64, f64)],
    b: &[f64],
    eta: &mut [f64],
    opts: &NewtonOptions,
    one_group: bool,
) -> Result<NewtonStats, SolveError> {
    let n = volumes.len();
    debug_assert!(
        beds.len() == n
            && (0..n).all(|i| beds[i].to_bits() == volumes[i].borrow().bottom().to_bits()),
        "beds must be the volumes' bottoms"
    );
    if b.len() != n || eta.len() != n {
        return Err(SolveError::BadInput(
            "volumes, b and eta must have equal length".into(),
        ));
    }
    let mut connected = vec![false; n];
    for &(i, w, head) in anchors {
        if i >= n || !(w.is_finite() && w >= 0.0) || !head.is_finite() {
            return Err(SolveError::BadInput(format!(
                "invalid anchor ({i}, {w}, {head})"
            )));
        }
        if w > 0.0 {
            connected[i] = true;
        }
    }
    for e in edges {
        if e.a >= n || e.b >= n || e.a == e.b || !(e.w.is_finite() && e.w >= 0.0) {
            return Err(SolveError::BadInput(format!("invalid edge {e:?}")));
        }
        if e.w > 0.0 {
            connected[e.a] = true;
            connected[e.b] = true;
        }
    }
    if b.iter().chain(eta.iter()).any(|x| !x.is_finite()) {
        return Err(SolveError::BadInput(
            "non-finite b or starting level".into(),
        ));
    }
    // Absolute tolerance of a volume: a level tolerance over its full plan area.
    // Given in `full_areas`, exactly, when the caller keeps them.
    debug_assert!(full_areas.is_none_or(|f| f.len() == n
        && (0..n).all(|i| f[i].to_bits() == volumes[i].borrow().full_area().to_bits())));
    let atol_of = |i: usize, v: &VolumeFn| {
        let full = full_areas.map_or_else(|| v.full_area(), |f| f[i]);
        opts.atol_level * full + ATOL_FLOOR
    };

    // Step 4: isolated volumes are scalar equations, each solved alone. On a wet surface
    // whose cells do not yet conduct, most volumes are such, and each solve is a bisection, so
    // they are shared among threads as the groups below are: in fixed contiguous blocks, and
    // applied in order, so the levels do not depend on the number of threads.
    let isolated: Vec<usize> = (0..n).filter(|&i| !connected[i]).collect();
    let iso_volumes: Vec<&VolumeFn> = isolated.iter().map(|&i| volumes[i].borrow()).collect();
    let scalar = |k: usize| {
        let (i, v) = (isolated[k], iso_volumes[k]);
        let tol = atol_of(i, v) + opts.rtol * b[i].abs();
        solve_scalar(v, b[i], eta[i], tol)
    };
    let threads = opts.threads.max(1);
    let solved: Vec<Option<f64>> = if threads == 1 || isolated.len() < PARALLEL_MIN_SCALARS {
        (0..isolated.len()).map(scalar).collect()
    } else {
        let block = isolated.len().div_ceil(threads);
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..isolated.len())
                .step_by(block)
                .map(|lo| {
                    let scalar = &scalar;
                    let hi = (lo + block).min(isolated.len());
                    s.spawn(move || (lo..hi).map(scalar).collect::<Vec<_>>())
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().expect("a solver thread panicked"))
                .collect()
        })
    };
    for (k, x) in solved.into_iter().enumerate() {
        let i = isolated[k];
        eta[i] = x.ok_or(SolveError::Infeasible {
            index: i,
            target: b[i],
        })?;
    }

    // Iterates are held relative to a datum (the lowest connected bottom), so that rounding
    // in representing levels scales with depths, not with absolute elevations.
    let datum = (0..n)
        .filter(|&i| connected[i])
        .map(|i| beds[i])
        .fold(f64::INFINITY, f64::min);
    let datum = if datum.is_finite() { datum } else { 0.0 };

    // The iteration, with its final test, runs over each group of connected volumes on its
    // own (spec 5.2.1, step 4); an isolated volume is held to its scalar solve above. On a
    // mostly dry surface the connected volumes are a small part of the system, in many
    // separate groups, and each group's iteration stops when that group has converged. The
    // groups may be shared among threads; each is solved alone and the results are merged in
    // group order, so the levels do not depend on the number of threads (spec 5.3).
    let m = connected.iter().filter(|&&c| c).count();
    // Groups of volumes joined by conducting links, numbered by their first volume. The
    // system is block diagonal over them, so each is solved on its own, to its own test
    // (spec 5.2.1, step 4).
    // `components(n, edges)` once: the iteration below groups the volumes alike. A call on
    // one group, all of it connected, is one component.
    debug_assert!(!one_group || m == n);
    let comp_of = if one_group {
        vec![0; n]
    } else {
        components(n, edges)
    };
    if !one_group {
        let mut label = vec![usize::MAX; n];
        let mut members: Vec<Vec<usize>> = Vec::new();
        for i in (0..n).filter(|&i| connected[i]) {
            let r = comp_of[i];
            if label[r] == usize::MAX {
                label[r] = members.len();
                members.push(Vec::new());
            }
            members[label[r]].push(i);
        }
        if m > 0 && (m < n || members.len() > 1) {
            let mut local = vec![usize::MAX; n];
            for set in &members {
                for (k, &i) in set.iter().enumerate() {
                    local[i] = k;
                }
            }
            // Each group's links, sized by a count first.
            let mut counts = vec![(0usize, 0usize); members.len()];
            for e in edges.iter().filter(|e| e.w > 0.0) {
                counts[label[comp_of[e.a]]].0 += 1;
            }
            for &(i, _, _) in anchors.iter().filter(|a| a.1 > 0.0) {
                counts[label[comp_of[i]]].1 += 1;
            }
            let mut sub_edges: Vec<Vec<Edge>> =
                counts.iter().map(|c| Vec::with_capacity(c.0)).collect();
            for e in edges.iter().filter(|e| e.w > 0.0) {
                sub_edges[label[comp_of[e.a]]].push(Edge {
                    a: local[e.a],
                    b: local[e.b],
                    w: e.w,
                });
            }
            let mut sub_anchors: Vec<Vec<(usize, f64, f64)>> =
                counts.iter().map(|c| Vec::with_capacity(c.1)).collect();
            for &(i, w, head) in anchors.iter().filter(|a| a.1 > 0.0) {
                sub_anchors[label[comp_of[i]]].push((local[i], w, head));
            }
            // Each group alone: its levels and its result.
            let group_volumes: Vec<Vec<&VolumeFn>> = members
                .iter()
                .map(|set| set.iter().map(|&i| volumes[i].borrow()).collect())
                .collect();
            let solve_group = |c: usize, opts: &NewtonOptions| {
                let set = &members[c];
                let sub_volumes = &group_volumes[c];
                let sub_b = pooled_from(set.iter().map(|&i| b[i]));
                let sub_beds = pooled_from(set.iter().map(|&i| beds[i]));
                let sub_fulls = full_areas.map(|f| pooled_from(set.iter().map(|&i| f[i])));
                let mut sub_eta: Vec<f64> = set.iter().map(|&i| eta[i]).collect();
                let r = solve_known_beds(
                    sub_volumes,
                    &sub_beds,
                    sub_fulls.as_ref().map(|f| &f[..]),
                    &sub_edges[c],
                    &sub_anchors[c],
                    &sub_b,
                    &mut sub_eta,
                    opts,
                    true,
                );
                if newton_debug() {
                    if let Ok(st) = &r {
                        eprintln!(
                            "NWT {} {} {} {} {}",
                            set.len(),
                            st.outer,
                            st.inner,
                            st.plain_linear_solves,
                            st.linear_solves
                        );
                    } else {
                        eprintln!("NWT {} ERR", set.len());
                    }
                }
                (sub_eta, r)
            };
            let ng = members.len();
            let threads = opts.threads.clamp(1, ng);
            let mut results: Vec<Option<GroupResult>> = (0..ng).map(|_| None).collect();
            // A group large enough to share its own linear solves among the threads
            // (PARALLEL_CG_ROWS) has them, and the groups are solved one after another;
            // otherwise the groups are shared, each solved on one thread.
            let largest = members.iter().map(Vec::len).max().unwrap_or(0);
            if threads == 1 || m < PARALLEL_MIN_ROWS || largest >= PARALLEL_CG_ROWS {
                for (c, slot) in results.iter_mut().enumerate() {
                    *slot = Some(solve_group(c, opts));
                }
            } else {
                let one = NewtonOptions {
                    threads: 1,
                    ..*opts
                };
                // Largest groups first, each to the least-loaded thread: a fixed assignment.
                let mut order: Vec<usize> = (0..ng).collect();
                order.sort_by_key(|&c| std::cmp::Reverse(members[c].len()));
                let mut load = vec![0usize; threads];
                let mut share: Vec<Vec<usize>> = vec![Vec::new(); threads];
                for c in order {
                    let t = (0..threads).min_by_key(|&t| load[t]).expect("threads");
                    load[t] += members[c].len();
                    share[t].push(c);
                }
                let done: Vec<Vec<(usize, GroupResult)>> = std::thread::scope(|s| {
                    let handles: Vec<_> = share
                        .iter()
                        .enumerate()
                        .map(|(t, cs)| {
                            let solve_group = &solve_group;
                            let one = &one;
                            s.spawn(move || {
                                with_worker_builder(t, || {
                                    cs.iter().map(|&c| (c, solve_group(c, one))).collect()
                                })
                            })
                        })
                        .collect();
                    handles
                        .into_iter()
                        .map(|h| h.join().expect("a solver thread panicked"))
                        .collect()
                });
                for (c, r) in done.into_iter().flatten() {
                    results[c] = Some(r);
                }
            }
            // Merged in group order, whatever the threads.
            let mut total: Option<NewtonStats> = None;
            let mut failed = false;
            for (c, slot) in results.into_iter().enumerate() {
                let (sub_eta, r) = slot.expect("every group solved");
                for (k, &i) in members[c].iter().enumerate() {
                    eta[i] = sub_eta[k];
                }
                let st = match r {
                    Ok(st) => st,
                    Err(SolveError::NotConverged(st)) => {
                        failed = true;
                        st
                    }
                    Err(e) => return Err(e),
                };
                total = Some(match total {
                    None => st,
                    Some(t) => NewtonStats {
                        outer: t.outer + st.outer,
                        inner: t.inner + st.inner,
                        max_residual: t.max_residual.max(st.max_residual),
                        max_residual_ratio: t.max_residual_ratio.max(st.max_residual_ratio),
                        outer_monotone: t.outer_monotone && st.outer_monotone,
                        inner_monotone: t.inner_monotone && st.inner_monotone,
                        linear_solves: t.linear_solves + st.linear_solves,
                        cg_iterations: t.cg_iterations + st.cg_iterations,
                        plain_linear_solves: t.plain_linear_solves + st.plain_linear_solves,
                        plain_cg_iterations: t.plain_cg_iterations + st.plain_cg_iterations,
                        local_linear_solves: t.local_linear_solves + st.local_linear_solves,
                        unconverged_linear_solves: t.unconverged_linear_solves
                            + st.unconverged_linear_solves,
                    },
                });
            }
            let total = total.expect("at least one component");
            return if failed {
                Err(SolveError::NotConverged(total))
            } else {
                Ok(total)
            };
        }
    }
    // The matrix T and what the linear solves keep of it, built at the first linear solve: a
    // group whose starting levels already pass the final test (most groups of a small
    // network step, `docs/results/solve-setup.md`) needs none of it. The positions repeat from
    // step to step, so the sorted pattern is kept (bit-identical to
    // `SymmetricCsr::from_entries`).
    let build = || {
        // T's entries, listed here rather than before the groups are split: a call that splits
        // into groups never builds its whole matrix.
        // Sized once: growing it entry by entry cost a small solve more than its arithmetic.
        let mut entries: Vec<(usize, usize, f64)> =
            Vec::with_capacity(n + anchors.len() + 3 * edges.len());
        entries.extend((0..n).map(|i| (i, i, 0.0)));
        entries.extend(
            anchors
                .iter()
                .filter(|a| a.1 > 0.0)
                .map(|&(i, w, _)| (i, i, w)),
        );
        for e in edges.iter().filter(|e| e.w > 0.0) {
            entries.extend([(e.a, e.a, e.w), (e.b, e.b, e.w), (e.a, e.b, -e.w)]);
        }
        let t = CSR_BUILDER.with(|b| b.borrow_mut().build(n, &entries));
        Matrices {
            diag_pos: t.diagonal_positions(),
            t_diag: t.diagonal(),
            m: t.clone(),
            t,
            // One multigrid for every linear solve of this solve: the matrix keeps T and
            // changes only its diagonal from one to the next (spec 5.1).
            mg: Multigrid::default(),
        }
    };
    let mut mats: Option<Matrices> = None;
    let atol = pooled_from((0..n).map(|i| atol_of(i, volumes[i].borrow())));
    for x in eta.iter_mut() {
        *x -= datum;
    }
    // V, P and Q together: a conduit's flow area once for all three (bit-identical).
    // Each volume's last V, P and Q and the level they were taken at. A row whose level has not
    // moved since (a row held by a local step, the outer test at the levels the inner iteration
    // left) takes them again instead of evaluating its geometry: the same function at the same
    // level, so the values are bit-identical (spec 5.2.1). On the f74f360 Bellinge deck half of
    // all evaluations repeated the last one at the same level (`docs/results/hydra-ideas.md`).
    let memo: RefCell<Vec<Option<KeptVpq>>> = RefCell::new(vec![None; n]);
    let vpq = |i: usize, y: f64| {
        let at = y + datum;
        let mut m = memo.borrow_mut();
        match m[i] {
            Some((bits, v, p, q)) if bits == at.to_bits() => (v, p, q),
            _ => {
                let (v, p, q) = volumes[i].borrow().vpq(at);
                m[i] = Some((at.to_bits(), v, p, q));
                (v, p, q)
            }
        }
    };
    let big_p = |i: usize, y: f64| volumes[i].borrow().p(y + datum);
    let big_q = |i: usize, y: f64| volumes[i].borrow().q(y + datum);
    let p_slope = |i: usize, y: f64| volumes[i].borrow().p_slope(y + datum);
    let q_slope = |i: usize, y: f64| volumes[i].borrow().q_slope(y + datum);
    // p and q together: a part's piece found once for both (bit-identical).
    let pq_slope = |i: usize, y: f64| volumes[i].borrow().pq_slope(y + datum);
    // Each volume's bottom, once: a manhole's is the lowest of its parts, found by a search.
    let bottoms = pooled_from(beds.iter().map(|&z| z - datum));
    let bottom = |i: usize| bottoms[i];

    // (T y)_i from level differences, and the size of its terms for the tolerance: the flux
    // magnitudes plus w (|y_a| + |y_b|), which bounds the rounding from representing levels.
    // Only edges that conduct: a dry face (w = 0) adds a zero flux and a zero magnitude, and
    // on a mostly dry surface such faces are most of the list.
    let mut live: Vec<&Edge> = Vec::with_capacity(edges.len());
    live.extend(edges.iter().filter(|e| e.w > 0.0));
    let flux = |x: &[f64], f: &mut [f64], mag: &mut [f64]| {
        f.fill(0.0);
        mag.fill(0.0);
        for e in &live {
            let v = e.w * (x[e.a] - x[e.b]);
            f[e.a] += v;
            f[e.b] -= v;
            // Rounding of the difference is a few ulps of w |y|; 1e-2 · rtol (1e-12) gives about
            // 45 ulps of headroom without letting a very large w inflate the tolerance.
            let m = v.abs() + 1e-2 * e.w * (x[e.a].abs() + x[e.b].abs());
            mag[e.a] += m;
            mag[e.b] += m;
        }
        for &(i, w, head) in anchors {
            let v = w * (x[i] - (head - datum));
            f[i] += v;
            mag[i] += v.abs() + 1e-2 * w * (x[i].abs() + (head - datum).abs());
        }
    };

    // Connected groups without a boundary and without water: the exact solution is a common
    // level at or below the group's lowest bed (V = 0 and T η = 0), provided every b_i is 0
    // there. Such groups are taken out of the iteration, whose matrix would be singular on
    // them (all storage slopes zero).
    let group = comp_of;
    let mut grp_anchored = vec![false; n];
    let mut grp_water = pooled(n, 0.0);
    let mut grp_scale = pooled(n, 0.0);
    let mut grp_bottom = pooled(n, f64::INFINITY);
    let mut grp_atol = pooled(n, 0.0);
    // Every member within its own tolerance of empty: the outer test judges each volume by
    // its own tolerance, so the group test must too (a group's summed tolerance let a cell
    // holding 2.7e-12 m³, above its own 1e-12 m³, be emptied, and the outer iteration then
    // could never pass; spec 5.2).
    let mut grp_each_dry = vec![true; n];
    for &(i, w, _) in anchors {
        if w > 0.0 {
            grp_anchored[group[i]] = true;
        }
    }
    for i in (0..n).filter(|&i| connected[i]) {
        let g = group[i];
        grp_water[g] += b[i];
        grp_scale[g] += b[i].abs();
        grp_atol[g] += atol[i];
        grp_bottom[g] = grp_bottom[g].min(bottom(i));
        grp_each_dry[g] &= b[i].abs() <= atol[i];
    }
    let empty: Vec<usize> = (0..n)
        .filter(|&i| {
            let g = group[i];
            connected[i]
                && !grp_anchored[g]
                && grp_each_dry[g]
                && grp_water[g].abs() <= grp_atol[g] + opts.rtol * grp_scale[g]
        })
        .collect();
    for i in empty {
        // Every member is within its own tolerance of empty (grp_each_dry), and that is
        // within the group's: nothing to report here.
        debug_assert!(b[i].abs() <= grp_atol[group[i]] + opts.rtol * grp_scale[group[i]]);
        eta[i] = grp_bottom[group[i]];
        connected[i] = false; // solved; excluded from the iteration below
    }

    let start = pooled_from(eta.iter().copied());
    // A warm start takes the first tangent at the starting levels (spec 5.2, step 2). Where the
    // starting level lies above the solution the first inner problem need not be monotone, so
    // it gets a short limit, and on any failure the iteration restarts cold.
    let mut warm = opts.warm_start;
    let mut stats = NewtonStats {
        outer: 0,
        inner: 0,
        max_residual: f64::INFINITY,
        max_residual_ratio: f64::INFINITY,
        outer_monotone: true,
        inner_monotone: true,
        linear_solves: 0,
        cg_iterations: 0,
        plain_linear_solves: 0,
        plain_cg_iterations: 0,
        local_linear_solves: 0,
        unconverged_linear_solves: 0,
    };
    // Each linear solve's matrix is T plus a diagonal: one copy of T (`Matrices::m`), its
    // diagonal reset in place for each solve.
    let mut f = pooled(n, 0.0);
    let mut mag = pooled(n, 0.0);
    let mut r = pooled(n, 0.0);
    let mut ratio = pooled(n, 0.0);
    // Each Newton step's diagonal, right-hand side and correction, refilled in place.
    let mut d = pooled(n, 0.0);
    let mut rhs = pooled(n, 0.0);
    let mut delta = pooled(n, 0.0);

    // Step 2a: from a warm start, plain Newton on V itself, which converges quadratically from
    // a good start. It has no monotonicity guarantee (a kink can make it cycle), so it stops as
    // soon as the largest residual ratio fails to fall, and the nested iteration then runs
    // from the starting levels as if it had not been tried. It accepts only by the final test.
    if warm && opts.plain_newton_steps > 0 {
        // A volume below its bed starts at its bed: there V's right derivative is its plan
        // area, so the first step sees the storage that water arriving fills. Below the bed
        // the slope is zero, and the first step was spent reaching the bed (spec 5.2.1).
        let mut x = pooled_from((0..n).map(|i| {
            if connected[i] {
                start[i].max(bottom(i))
            } else {
                start[i]
            }
        }));
        // Local steps (spec 5.2.1, step 2a): in a large system, each volume's conducting links
        // and anchors in the order the whole-system flux takes them, so that one volume's flux
        // can be recomputed alone, bit for bit as the whole-system pass gives it.
        let local = (n >= LOCAL_MIN_ROWS).then(|| Incidence::new(n, &live, anchors));
        let row =
            |i: usize, x: &[f64], f: &[f64], mag: &[f64], r: &mut [f64], ratio: &mut [f64]| {
                if connected[i] {
                    let (v, pv, qv) = vpq(i, x[i]);
                    r[i] = v + f[i] - b[i];
                    // The scale of the final test below.
                    let scale = pv.abs() + qv.abs() + mag[i] + b[i].abs();
                    ratio[i] = r[i].abs() / (atol[i] + opts.rtol * scale);
                } else {
                    r[i] = 0.0;
                    ratio[i] = 0.0;
                }
            };
        let mut best = f64::INFINITY;
        let mut steps = 0;
        let mut whole_steps = 0;
        // Rows whose level or a neighbour's moved in the last step; `None`: every row.
        let mut dirty: Option<Vec<usize>> = None;
        // The last step was local; a local step that fails to lower the largest residual ratio
        // is followed by a whole-system step rather than ending the phase.
        let mut was_local = false;
        let mut force_whole = false;
        let mut mark = vec![false; if local.is_some() { n } else { 0 }];
        let mut sub_index = vec![usize::MAX; if local.is_some() { n } else { 0 }];
        loop {
            match (&dirty, &local) {
                (Some(rows), Some(inc)) => {
                    for &i in rows {
                        inc.flux_row(i, &x, &live, anchors, datum, &mut f, &mut mag);
                        row(i, &x, &f, &mag, &mut r, &mut ratio);
                    }
                }
                _ => {
                    flux(&x, &mut f, &mut mag);
                    for i in 0..n {
                        row(i, &x, &f, &mag, &mut r, &mut ratio);
                    }
                }
            }
            let worst = max_abs(&ratio);
            if worst <= 1.0 {
                stats.outer = 1;
                stats.inner = steps;
                stats.max_residual = max_abs(&r);
                stats.max_residual_ratio = worst;
                restore(eta, &x, datum);
                return Ok(stats);
            }
            if worst.is_nan()
                || whole_steps == opts.plain_newton_steps
                || steps == LOCAL_STEPS_FACTOR * opts.plain_newton_steps
            {
                break;
            }
            if worst >= best {
                if !was_local {
                    break;
                }
                force_whole = true;
            } else {
                best = worst;
            }
            let Matrices {
                t,
                diag_pos,
                t_diag,
                m,
                mg,
            } = mats.get_or_insert_with(&build);
            // V's right derivative, as in the inner iteration's slope at a kink, except at a
            // volume at or below its bed that holds too little for its outflow (`r > 0`): the
            // step lowers it, and below the bed `V` is flat, so its slope there is the left
            // one, zero. The plan area held such a step to a fraction of the way down, and a
            // whole linear solve was spent on it (spec 5.2.1, step 2a). Only where the volume's
            // links give its row a diagonal of their own, so that the row is not zero.
            let slope = |i: usize| -> f64 {
                if !connected[i] {
                    1.0 // decoupled identity row; its residual is zero
                } else if r[i] > 0.0 && x[i] <= bottom(i) && t_diag[i] > 0.0 {
                    0.0
                } else {
                    let y = x[i] + SLOPE_PROBE * (1.0 + x[i].abs());
                    let (p, q) = pq_slope(i, y);
                    (p - q).max(0.0)
                }
            };
            // The rows still away from the solution and their neighbours, when few: only they
            // move, the others held at their levels (spec 5.2.1, step 2a).
            let active: Option<Vec<usize>> = if force_whole {
                None
            } else {
                local.as_ref().and_then(|inc| {
                    let mut act: Vec<usize> = (0..n)
                        .filter(|&i| connected[i] && ratio[i] > LOCAL_RATIO)
                        .collect();
                    for &i in &act {
                        mark[i] = true;
                    }
                    let mut from = 0;
                    for _ in 0..LOCAL_RINGS {
                        let to = act.len();
                        for k in from..to {
                            for j in inc.neighbours(act[k], &live) {
                                if connected[j] && !mark[j] {
                                    mark[j] = true;
                                    act.push(j);
                                }
                            }
                        }
                        from = to;
                    }
                    for &i in &act {
                        mark[i] = false;
                    }
                    (act.len() as f64 <= LOCAL_MAX_SHARE * n as f64).then_some(act)
                })
            };
            force_whole = false;
            let (cg, bad) = if let Some(mut act) = active {
                // The principal submatrix on the active rows; the others' corrections are 0.
                act.sort_unstable();
                for (k, &i) in act.iter().enumerate() {
                    sub_index[i] = k;
                }
                let mut entries = Vec::with_capacity(act.len() * 5);
                for (k, &i) in act.iter().enumerate() {
                    let mut diag = false;
                    for (j, aij) in t.row(i) {
                        let kj = sub_index[j];
                        if kj == usize::MAX || kj > k {
                            continue;
                        }
                        if j == i {
                            diag = true;
                            entries.push((k, k, aij + slope(i)));
                        } else {
                            entries.push((k, kj, aij));
                        }
                    }
                    if !diag {
                        entries.push((k, k, slope(i)));
                    }
                }
                let sub = inundate_linalg::SymmetricCsr::from_entries(act.len(), &entries);
                let sub_rhs: Vec<f64> = act.iter().map(|&i| -r[i]).collect();
                let mut sub_delta = vec![0.0; act.len()];
                let cg = inundate_linalg::solve(&sub, &sub_rhs, &mut sub_delta, opts.cg_shared());
                let bad =
                    !cg.residual.is_finite() || cg.residual > 0.5 * inundate_linalg::norm(&sub_rhs);
                delta.fill(0.0);
                for (k, &i) in act.iter().enumerate() {
                    delta[i] = sub_delta[k];
                    sub_index[i] = usize::MAX;
                }
                // The rows whose flux the step changes: the active ones and their neighbours.
                let inc = local.as_ref().expect("local steps");
                let mut rows = act.clone();
                for &i in &act {
                    mark[i] = true;
                }
                for &i in &act {
                    for j in inc.neighbours(i, &live) {
                        if !mark[j] {
                            mark[j] = true;
                            rows.push(j);
                        }
                    }
                }
                for &i in &rows {
                    mark[i] = false;
                }
                dirty = Some(rows);
                was_local = true;
                stats.local_linear_solves += 1;
                (cg, bad)
            } else {
                for (i, di) in d.iter_mut().enumerate() {
                    *di = slope(i);
                }
                m.set_diagonal(t, diag_pos, &d);
                for (h, v) in rhs.iter_mut().zip(r.iter()) {
                    *h = -v;
                }
                delta.fill(0.0);
                let cg = solve_reusing(m, &rhs, &mut delta, opts.cg_shared(), mg);
                let bad =
                    !cg.residual.is_finite() || cg.residual > 0.5 * inundate_linalg::norm(&rhs);
                dirty = None;
                was_local = false;
                whole_steps += 1;
                (cg, bad)
            };
            stats.linear_solves += 1;
            stats.cg_iterations += cg.iterations;
            stats.plain_linear_solves += 1;
            stats.plain_cg_iterations += cg.iterations;
            stats.unconverged_linear_solves += usize::from(!cg.converged);
            if bad {
                break;
            }
            for i in 0..n {
                if delta[i] == 0.0 {
                    continue;
                }
                let from = x[i];
                x[i] += delta[i];
                // A step that would carry a dry volume above its bed stops at the bed. Below
                // it the volume's storage slope is zero, so the step knows nothing of the
                // storage it is filling and can overshoot by metres; from the bed, the next
                // step uses the right derivative, the volume's plan area.
                if connected[i] && from < bottom(i) && x[i] > bottom(i) {
                    x[i] = bottom(i);
                }
            }
            steps += 1;
        }
    }

    // What only the nested iteration uses, made once plain Newton has not settled the group.
    // Per group: whether every slope in it is zero (see the inner iteration).
    let mut flat = vec![false; n];
    let all_convex = volumes.iter().all(|v| v.borrow().is_convex());
    // Step 2: the outer iteration starts from each volume's lowest point, where q = 0.
    let cold = pooled_from((0..n).map(|i| {
        if connected[i] {
            bottom(i).min(start[i])
        } else {
            start[i]
        }
    }));
    let mut eta_m = pooled_from(if warm { start.iter() } else { cold.iter() }.copied());
    'outer: while stats.outer < opts.max_outer {
        stats.outer += 1;
        let Matrices {
            t, diag_pos, m, mg, ..
        } = mats.get_or_insert_with(&build);
        let qm = pooled_from((0..n).map(|i| q_slope(i, eta_m[i])));
        let big_qm = pooled_from((0..n).map(|i| big_q(i, eta_m[i])));
        // Step 3: Newton on the convex inner problem, from at or above eta^m.
        // Strictly above each bed (by START_ABOVE_BED, which survives rounding through the
        // datum), so every storage slope in a group holding water is positive at the first step
        // and the matrix is non-singular. Newton's first step lands at or above the solution
        // from any start, so the offset does not matter.
        let mut x = pooled_from((0..n).map(|i| {
            if connected[i] {
                eta_m[i].max(start[i]).max(bottom(i) + START_ABOVE_BED)
            } else {
                start[i]
            }
        }));
        let mut steps = 0;
        let mut last_cg = 0.0;
        loop {
            flux(&x, &mut f, &mut mag);
            for i in 0..n {
                if connected[i] {
                    let pv = big_p(i, x[i]);
                    let lin = big_qm[i] + qm[i] * (x[i] - eta_m[i]);
                    r[i] = pv - lin + f[i] - b[i];
                    let scale = pv.abs() + lin.abs() + mag[i] + b[i].abs();
                    ratio[i] = r[i].abs() / (atol[i] + opts.rtol * scale);
                } else {
                    r[i] = 0.0;
                    ratio[i] = 0.0;
                }
            }
            // The invariant, allowing for the previous step's linear-solve error (inexact
            // Newton: that error enters the new residual with either sign).
            if steps >= 1
                && (0..n).any(|i| {
                    r[i] < 0.0
                        && r[i].abs() > r[i].abs() / ratio[i].max(f64::MIN_POSITIVE) + last_cg
                })
            {
                stats.inner_monotone = false;
            }
            if max_abs(&ratio) <= INNER_FRACTION {
                break;
            }
            if warm && steps == WARM_MAX_INNER.min(opts.max_inner) {
                warm = false;
                eta_m.clone_from(&cold);
                stats.outer = 0;
                stats.inner = 0;
                stats.inner_monotone = true;
                continue 'outer;
            }
            if steps == opts.max_inner {
                stats.max_residual = max_abs(&r);
                stats.max_residual_ratio = max_abs(&ratio);
                restore(eta, &x, datum);
                return Err(SolveError::NotConverged(stats));
            }
            for (i, di) in d.iter_mut().enumerate() {
                *di = if connected[i] {
                    // The slope just above the iterate: the right derivative of P at a
                    // kink. Any subgradient keeps the step at or above the solution
                    // (convexity), and the right one keeps a cell that has just reached
                    // its bed from getting a zero diagonal, which made Newton cycle on
                    // near-dry cells (spec 5.2.1).
                    (p_slope(i, x[i] + SLOPE_PROBE * (1.0 + x[i].abs())) - qm[i]).max(0.0)
                } else {
                    1.0 // decoupled identity row; its residual is zero
                };
            }
            // A group with no boundary whose every volume has a zero slope, all at or below
            // their beds, has T alone for its matrix, which is singular (spec 5.2.1, flat
            // groups). Each such volume takes its slope just above its bed instead.
            flat.fill(true);
            for i in (0..n).filter(|&i| connected[i]) {
                flat[group[i]] &= d[i] <= 0.0;
            }
            for i in (0..n).filter(|&i| connected[i]) {
                if flat[group[i]] && !grp_anchored[group[i]] && x[i] <= bottom(i) {
                    let at = bottom(i);
                    d[i] = (p_slope(i, at + SLOPE_PROBE * (1.0 + at.abs())) - qm[i]).max(0.0);
                }
            }
            m.set_diagonal(t, diag_pos, &d);
            for (h, v) in rhs.iter_mut().zip(r.iter()) {
                *h = -v;
            }
            delta.fill(0.0);
            let cg = solve_reusing(m, &rhs, &mut delta, opts.cg_shared(), mg);
            stats.linear_solves += 1;
            stats.cg_iterations += cg.iterations;
            stats.unconverged_linear_solves += usize::from(!cg.converged);
            // A linear solve that falls short of its tolerance is acceptable if it still
            // reduced the residual substantially; Newton's own test decides convergence.
            if !cg.residual.is_finite() || cg.residual > 0.5 * inundate_linalg::norm(&rhs) {
                if warm {
                    warm = false;
                    eta_m.clone_from(&cold);
                    stats.outer = 0;
                    stats.inner = 0;
                    stats.inner_monotone = true;
                    continue 'outer;
                }
                stats.max_residual = max_abs(&r);
                stats.max_residual_ratio = max_abs(&ratio);
                restore(eta, &x, datum);
                return Err(SolveError::NotConverged(stats));
            }
            last_cg = cg.residual;
            for i in 0..n {
                x[i] += delta[i];
            }
            steps += 1;
            stats.inner += 1;
        }
        if stats.outer > 1
            && x.iter()
                .zip(eta_m.iter())
                .any(|(a, b)| *a < *b - MONO_SLACK * (1.0 + b.abs()))
        {
            stats.outer_monotone = false;
        }
        // Any solution of a tangent problem is at or below the true solution, so from here on
        // the outer iterates increase monotonically whichever start was used.
        warm = false;
        eta_m = x;
        // Outer convergence: the true residual.
        flux(&eta_m, &mut f, &mut mag);
        for i in 0..n {
            let (v, pv, qv) = vpq(i, eta_m[i]);
            r[i] = v + if connected[i] { f[i] } else { 0.0 } - b[i];
            // The same scale as the inner test (P and Q evaluated separately), so an inner
            // solution that passes its test cannot fail this one through scale alone.
            let scale = pv.abs() + qv.abs() + mag[i] + b[i].abs();
            ratio[i] = r[i].abs() / (atol[i] + opts.rtol * scale);
        }
        stats.max_residual = max_abs(&r);
        stats.max_residual_ratio = max_abs(&ratio);
        if stats.max_residual_ratio <= 1.0 || all_convex {
            restore(eta, &eta_m, datum);
            if stats.max_residual_ratio <= 1.0 {
                return Ok(stats);
            }
            return Err(SolveError::NotConverged(stats));
        }
    }
    restore(eta, &eta_m, datum);
    Err(SolveError::NotConverged(stats))
}

/// A volume's level, by bit pattern, and its `V`, `P` and `Q` there (spec 5.2.1).
type KeptVpq = (u64, f64, f64, f64);

thread_local! {
    /// Working vectors of finished solves, for the next solve on this thread to reuse.
    static POOL: RefCell<Vec<Vec<f64>>> = const { RefCell::new(Vec::new()) };
}

/// Most working vectors the pool keeps per thread.
const POOL_MAX: usize = 32;

/// A working vector of a solve, `n` copies of `value` as `vec![value; n]` gives, taken from
/// the thread's pool and returned to it when dropped. A small group's solve allocated a score
/// of such vectors, and allocating them cost more than its arithmetic
/// (`docs/results/solve-setup.md`).
struct Pooled(Vec<f64>);

/// A working vector holding what `values` yields, as `collect` gives it.
fn pooled_from(values: impl Iterator<Item = f64>) -> Pooled {
    let mut v = POOL.with(|p| p.borrow_mut().pop()).unwrap_or_default();
    v.clear();
    v.extend(values);
    Pooled(v)
}

fn pooled(n: usize, value: f64) -> Pooled {
    let mut v = POOL.with(|p| p.borrow_mut().pop()).unwrap_or_default();
    v.clear();
    v.resize(n, value);
    Pooled(v)
}

impl std::ops::Deref for Pooled {
    type Target = Vec<f64>;
    fn deref(&self) -> &Vec<f64> {
        &self.0
    }
}

impl std::ops::DerefMut for Pooled {
    fn deref_mut(&mut self) -> &mut Vec<f64> {
        &mut self.0
    }
}

impl Drop for Pooled {
    fn drop(&mut self) {
        let v = std::mem::take(&mut self.0);
        // `try_with`: a vector dropped while the thread ends is freed instead.
        let _ = POOL.try_with(|p| {
            if let Ok(mut p) = p.try_borrow_mut()
                && p.len() < POOL_MAX
            {
                p.push(v);
            }
        });
    }
}

/// Whether `NEWTON_DEBUG` is set: each group's size and work go to standard error. Read once:
/// looking the variable up for every group cost more than many groups' solves.
fn newton_debug() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("NEWTON_DEBUG").is_some())
}

/// The water-level matrix `T` of a solve and what its linear solves keep of it.
struct Matrices {
    t: inundate_linalg::SymmetricCsr,
    diag_pos: Vec<usize>,
    t_diag: Vec<f64>,
    /// `T` plus each linear solve's diagonal, reset in place.
    m: inundate_linalg::SymmetricCsr,
    mg: Multigrid,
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
    // The bracket shrinks to two adjacent levels, `V(lo) < target ≤ V(hi)`, and the answer is
    // `hi`: the lowest representable level that holds the target, whatever route finds it.
    // Newton's step from `hi` (where `V ≥ target`), kept strictly inside the bracket, with its
    // neighbouring level tested to close the bracket at once, gets there in a few volume
    // evaluations; bisection, the fallback when Newton's step leaves the bracket, took about
    // 55 (`docs/results/drexel-step-overheads.md`).
    let mut v_hi = v.volume(hi);
    for _ in 0..400 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        let slope = v.slope(hi);
        let newton = hi - (v_hi - target) / slope;
        let x = if slope > 0.0 && newton > lo && newton < hi {
            newton
        } else {
            mid
        };
        let vx = v.volume(x);
        if vx < target {
            lo = x;
            let up = x.next_up();
            if up < hi {
                let v_up = v.volume(up);
                if v_up >= target {
                    hi = up;
                    v_hi = v_up;
                } else {
                    lo = up;
                }
            }
        } else {
            hi = x;
            v_hi = vx;
            let down = x.next_down();
            if down > lo {
                if v.volume(down) < target {
                    lo = down;
                } else {
                    hi = down;
                    v_hi = v.volume(down);
                }
            }
        }
    }
    Some(hi)
}

/// Connected components of the graph of conducting links (union–find); isolated volumes are
/// their own component.
fn components(n: usize, edges: &[Edge]) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    for e in edges.iter().filter(|e| e.w > 0.0) {
        let (a, b) = (find(&mut parent, e.a), find(&mut parent, e.b));
        if a != b {
            parent[a] = b;
        }
    }
    (0..n).map(|i| find(&mut parent, i)).collect()
}

/// Writes the iterate back as absolute levels.
fn restore(eta: &mut [f64], y: &[f64], datum: f64) {
    for (e, y) in eta.iter_mut().zip(y) {
        *e = y + datum;
    }
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

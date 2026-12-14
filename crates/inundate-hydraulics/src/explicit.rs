//! An explicit 2D surface with local time steps (design `docs/design/explicit-surface.md`,
//! spec 4.5): local inertial faces (Bates et al. 2010) on the subgrid faces of spec 3.2,
//! cells in power-of-two time-step tiers (Sanders 2008), every face transfer moving the same
//! volume out of one cell and into the other.
//!
//! A prototype, off by default: the implicit surface of [`crate::step`] is the engine's own.

use std::sync::atomic::Ordering::Relaxed;
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicU64, AtomicUsize};

use inundate_geom::{Pixels, VolumeFn};

use crate::step::{End, Network};

/// Settings of the explicit surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExplicitOptions {
    /// Number of time-step tiers `M`: tier `m` steps at `2^m` base steps (1: one global step).
    pub levels: u32,
    /// Courant number `α` of the face limit `α L / (√(g h) + |u|)`.
    pub cfl: f64,
    /// Threads for the face and cell passes (results do not depend on it).
    pub threads: usize,
    /// In a coupled run, the least plan area of the island of cells, around each cell that
    /// exchanges with a network node, that the network step solves with it, m² (spec 4.5).
    pub island_area: f64,
}

impl Default for ExplicitOptions {
    fn default() -> Self {
        Self {
            levels: 4,
            cfl: 0.7,
            threads: 1,
            island_area: 300.0,
        }
    }
}

/// One end of a surface face.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    /// A surface cell (index among the surface's cells).
    Cell(usize),
    /// A fixed head, m.
    Head(f64),
}

/// A pixel function, with a fast path for one pixel (a cell or face of one subgrid pixel).
#[derive(Debug, Clone)]
enum Geom {
    /// One pixel: its level and its area (or width).
    One(f64, f64),
    /// Several pixels.
    Many(Pixels),
}

impl Geom {
    fn new(p: &Pixels) -> Self {
        p.single()
            .map_or_else(|| Self::Many(p.clone()), |(z, a)| Self::One(z, a))
    }

    /// Volume (or flow area) and wet area (or width) at level `eta`.
    #[inline]
    fn volume_slope(&self, eta: f64) -> (f64, f64) {
        match self {
            Self::One(z, a) => {
                if eta > *z {
                    (a * (eta - z), *a)
                } else {
                    (0.0, if eta == *z { *a } else { 0.0 })
                }
            }
            Self::Many(p) => (p.volume(eta), p.slope(eta)),
        }
    }

    #[inline]
    fn volume(&self, eta: f64) -> f64 {
        match self {
            Self::One(z, a) => (a * (eta - z)).max(0.0),
            Self::Many(p) => p.volume(eta),
        }
    }

    /// The lowest pixel level.
    fn bottom(&self) -> f64 {
        match self {
            Self::One(z, _) => *z,
            Self::Many(p) => p.bottom(),
        }
    }

    /// The whole plan area.
    fn area(&self) -> f64 {
        match self {
            Self::One(_, a) => *a,
            Self::Many(p) => p.slope(f64::INFINITY),
        }
    }

    #[inline]
    fn level(&self, v: f64) -> f64 {
        match self {
            Self::One(z, a) => z + v.max(0.0) / a,
            Self::Many(p) => p.level(v),
        }
    }
}

#[derive(Debug, Clone)]
struct EFace {
    from: Side,
    to: Side,
    length: f64,
    n2: f64,
    section: Geom,
}

/// A face as seen from one of its cells.
#[derive(Debug, Clone, Copy)]
struct Adj {
    face: usize,
    /// The cell at the face's other end, or [`NO_CELL`] for a fixed head.
    other: usize,
    /// Whether this cell is the face's `from` end.
    from: bool,
}

/// Share of its stable step that a cell's tier may use when a cycle is planned: the rest is
/// room for the flow to change before a face's limit falls below its step and the next cycle
/// must be planned again.
const TIER_MARGIN: f64 = 0.75;

/// Least cells per thread: below it [`ExplicitSurface::advance`] uses fewer threads.
const MIN_CELLS_PER_THREAD: usize = 1000;

/// No cell: a fixed head.
const NO_CELL: usize = usize::MAX;

/// What one call of [`ExplicitSurface::advance`] did.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ExplicitReport {
    /// Base steps taken.
    pub base_steps: usize,
    /// Face updates (the work).
    pub face_updates: usize,
    /// Cycles planned (tiers assigned).
    pub plans: usize,
    /// Smallest base step, s.
    pub min_base_dt: f64,
    /// Volume that entered through fixed-head faces, m³.
    pub boundary_inflow: f64,
    /// Volume that left through fixed-head faces, m³.
    pub boundary_outflow: f64,
    /// Volume of negative sources a cell could not supply, m³ (not taken).
    pub unmet_sinks: f64,
    /// Face transfers the outflow limiter scaled down.
    pub limited: usize,
}

/// The surface cells and faces of a [`Network`], for explicit stepping.
#[derive(Debug, Clone)]
pub struct ExplicitSurface {
    /// Index of the first surface cell among the network's volumes.
    pub first: usize,
    /// Index of the first face among the network's links.
    pub first_link: usize,
    cells: Vec<Geom>,
    faces: Vec<EFace>,
    /// Per cell, the faces that touch it: `adj[adj_start[c]..adj_start[c + 1]]`.
    adj_start: Vec<usize>,
    adj: Vec<Adj>,
}

impl ExplicitSurface {
    /// The surface of `net`: volumes from `first` on (each a pixel volume function) and every
    /// 2D face, except those `frozen` marks (if given): another solver moves their water, and
    /// this one leaves their flows as they are. Links that are not faces (conduits,
    /// structures) are not part of it.
    ///
    /// # Errors
    ///
    /// If a surface volume is not a pixel volume function, or a face ends at a volume below
    /// `first`.
    pub fn new(net: &Network, first: usize, frozen: &[bool]) -> Result<Self, String> {
        let cells = net.volumes[first..]
            .iter()
            .enumerate()
            .map(|(c, v)| match v {
                VolumeFn::Pixels(p) => Ok(Geom::new(p)),
                _ => Err(format!(
                    "surface volume {} is not a pixel volume",
                    first + c
                )),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let side = |e: End| match e {
            End::Volume(i) if i >= first => Ok(Side::Cell(i - first)),
            End::Volume(i) => Err(format!("a 2D face ends at network volume {i}")),
            End::Head(h) => Ok(Side::Head(h)),
        };
        let mut faces = Vec::with_capacity(net.faces.len());
        let mut count = vec![0usize; cells.len() + 1];
        for (k, f) in net.faces.iter().enumerate() {
            let (from, to) = (side(f.from)?, side(f.to)?);
            if frozen.get(k).copied().unwrap_or(false) {
                // Kept as a face with no cells, so that face numbers match the network's.
                faces.push(EFace {
                    from: Side::Head(0.0),
                    to: Side::Head(0.0),
                    length: f.length,
                    n2: 0.0,
                    section: Geom::One(0.0, 0.0),
                });
                continue;
            }
            for s in [from, to] {
                if let Side::Cell(c) = s {
                    count[c + 1] += 1;
                }
            }
            faces.push(EFace {
                from,
                to,
                length: f.length,
                n2: f.n * f.n,
                section: Geom::new(&f.section),
            });
        }
        for c in 0..cells.len() {
            count[c + 1] += count[c];
        }
        let adj_start = count.clone();
        let mut fill = count;
        let mut adj = vec![
            Adj {
                face: 0,
                other: NO_CELL,
                from: false,
            };
            adj_start[cells.len()]
        ];
        for (k, f) in faces.iter().enumerate() {
            for (s, other, from) in [(f.from, f.to, true), (f.to, f.from, false)] {
                if let Side::Cell(c) = s {
                    adj[fill[c]] = Adj {
                        face: k,
                        other: match other {
                            Side::Cell(n) => n,
                            Side::Head(_) => NO_CELL,
                        },
                        from,
                    };
                    fill[c] += 1;
                }
            }
        }
        Ok(Self {
            first,
            first_link: net.conduits.len() + net.structures.len(),
            cells,
            faces,
            adj_start,
            adj,
        })
    }

    /// Number of surface cells.
    #[must_use]
    pub fn cells(&self) -> usize {
        self.cells.len()
    }

    /// Advances the surface over `dt` from the levels in `eta` (the whole network's, cells
    /// from [`Self::first`]) and the face flows in `q` (the whole network's links, faces from
    /// [`Self::first_link`]), with `sources[c]` m³/s on surface cell `c` held over the step.
    ///
    /// Each base step has three passes, each split among `opts.threads` threads in fixed
    /// contiguous blocks: the faces due take their new flows from the current levels; each
    /// cell they touch finds the factor that keeps its outflow within what it holds; and each
    /// such cell gathers its faces' transfers in a fixed order and takes its new level. Every
    /// value has one writer and every sum a fixed order, so the result does not depend on
    /// the number of threads.
    pub fn advance(
        &self,
        eta: &mut [f64],
        q: &mut [f64],
        sources: &[f64],
        dt: f64,
        g: f64,
        opts: &ExplicitOptions,
    ) -> ExplicitReport {
        let nc = self.cells.len();
        let nf = self.faces.len();
        let eta = &mut eta[self.first..self.first + nc];
        let q = &mut q[self.first_link..self.first_link + nf];
        // Below about a thousand cells a thread, a pass costs less than its barrier.
        let threads = opts.threads.clamp(1, (nc / MIN_CELLS_PER_THREAD).max(1));
        let sh = Shared::new(self, eta, q, threads);
        let ctx = Ctx {
            s: self,
            sh: &sh,
            sources,
            dt,
            g,
            opts,
            threads,
        };
        let (base_steps, min_base_dt) = if threads == 1 {
            ctx.run(0)
        } else {
            std::thread::scope(|scope| {
                for t in 1..threads {
                    let ctx = &ctx;
                    scope.spawn(move || ctx.run(t));
                }
                ctx.run(0)
            })
        };
        for (k, v) in q.iter_mut().enumerate() {
            *v = sh.q[k].get() * sh.scale[k].get();
        }
        for (c, v) in eta.iter_mut().enumerate() {
            *v = sh.eta[c].get();
        }
        let mut rep = ExplicitReport {
            base_steps,
            min_base_dt,
            face_updates: sh.updates.into_inner(),
            limited: sh.limited.into_inner(),
            plans: sh.plans.into_inner(),
            ..ExplicitReport::default()
        };
        for (k, f) in self.faces.iter().enumerate() {
            // Volume moved from `from` to `to`: into the model from a head at `from`, out of
            // it to a head at `to`.
            let v = sh.bflux[k].get();
            let into = match (f.from, f.to) {
                (Side::Head(_), Side::Cell(_)) => v,
                (Side::Cell(_), Side::Head(_)) => -v,
                _ => 0.0,
            };
            if into > 0.0 {
                rep.boundary_inflow += into;
            } else {
                rep.boundary_outflow -= into;
            }
        }
        rep.unmet_sinks = sh.unmet.iter().map(Af::get).sum();
        rep
    }

    /// A face's flow area and wet width at the higher of its two levels (spec 3.2).
    fn face_geometry_at(&self, f: &EFace, eta: &[Af]) -> (f64, f64) {
        let top = level_at(f.from, eta).max(level_at(f.to, eta));
        f.section.volume_slope(top)
    }
}

/// An `f64` that threads share: each is written by one thread in a pass and read by others
/// only after a barrier.
#[derive(Debug)]
struct Af(AtomicU64);

impl Af {
    fn new(v: f64) -> Self {
        Self(AtomicU64::new(v.to_bits()))
    }

    #[inline]
    fn get(&self) -> f64 {
        f64::from_bits(self.0.load(Relaxed))
    }

    #[inline]
    fn set(&self, v: f64) {
        self.0.store(v.to_bits(), Relaxed);
    }
}

/// A barrier that spins briefly, then yields: a pass on a small mesh takes microseconds, less
/// than a sleeping barrier takes to wake.
#[derive(Debug)]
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
        use std::sync::atomic::Ordering::{AcqRel, Acquire, Release};
        if self.n == 1 {
            return;
        }
        let gen0 = self.generation.load(Acquire);
        if self.count.fetch_add(1, AcqRel) + 1 == self.n {
            self.count.store(0, Relaxed);
            self.generation.fetch_add(1, Release);
        } else {
            let mut spins = 0u32;
            while self.generation.load(Acquire) == gen0 {
                if spins < 4000 {
                    spins += 1;
                    std::hint::spin_loop();
                } else {
                    std::thread::yield_now();
                }
            }
        }
    }
}

/// One cycle's lists: the faces of each tier, and the cells by the lowest tier of their faces
/// (or their own tier, without faces): the cells that a base step of that tier touches.
#[derive(Debug, Default)]
struct Lists {
    faces: Vec<Vec<usize>>,
    cells: Vec<Vec<usize>>,
}

impl Lists {
    fn reset(&mut self, levels: usize) {
        self.faces.resize_with(levels, Vec::new);
        self.cells.resize_with(levels, Vec::new);
        for v in self.faces.iter_mut().chain(self.cells.iter_mut()) {
            v.clear();
        }
    }
}

/// State the threads share during [`ExplicitSurface::advance`], cell and face indices local.
struct Shared {
    eta: Vec<Af>,
    vol: Vec<Af>,
    q: Vec<Af>,
    /// Each face's limiter factor from its last transfer, applied to its flow before its next
    /// update (or at the end).
    scale: Vec<Af>,
    factor: Vec<Af>,
    face_dt: Vec<Af>,
    cell_dt: Vec<Af>,
    /// Cell tiers, two buffers for the smoothing sweeps.
    tier: [Vec<AtomicU8>; 2],
    face_tier: Vec<AtomicU8>,
    /// Volume each face to a fixed head moved, positive from `from` to `to`, m³.
    bflux: Vec<Af>,
    unmet: Vec<Af>,
    /// Each thread's least cell limit in the cycle being planned.
    mins: Vec<Af>,
    /// Each thread's lists for its block of faces and cells, and the merged lists.
    part: Vec<std::sync::Mutex<Lists>>,
    lists: std::sync::RwLock<Lists>,
    barrier: SpinBarrier,
    /// Set by a face whose limit fell below its step: the next cycle is planned again.
    replan: AtomicBool,
    plans: AtomicUsize,
    updates: AtomicUsize,
    limited: AtomicUsize,
}

impl Shared {
    fn new(s: &ExplicitSurface, eta: &[f64], q: &[f64], threads: usize) -> Self {
        let (nc, nf) = (s.cells.len(), s.faces.len());
        let afs = |n: usize, v: f64| (0..n).map(|_| Af::new(v)).collect::<Vec<_>>();
        let tiers = |n: usize| (0..n).map(|_| AtomicU8::new(0)).collect::<Vec<_>>();
        Self {
            eta: eta.iter().map(|&v| Af::new(v)).collect(),
            vol: (0..nc)
                .map(|c| Af::new(s.cells[c].volume(eta[c])))
                .collect(),
            q: q.iter().map(|&v| Af::new(v)).collect(),
            scale: afs(nf, 1.0),
            factor: afs(nc, 1.0),
            face_dt: afs(nf, f64::INFINITY),
            cell_dt: afs(nc, f64::INFINITY),
            tier: [tiers(nc), tiers(nc)],
            face_tier: tiers(nf),
            bflux: afs(nf, 0.0),
            unmet: afs(nc, 0.0),
            mins: afs(threads, f64::INFINITY),
            part: (0..threads)
                .map(|_| std::sync::Mutex::new(Lists::default()))
                .collect(),
            lists: std::sync::RwLock::new(Lists::default()),
            barrier: SpinBarrier::new(threads),
            replan: AtomicBool::new(false),
            plans: AtomicUsize::new(0),
            updates: AtomicUsize::new(0),
            limited: AtomicUsize::new(0),
        }
    }
}

struct Ctx<'a> {
    s: &'a ExplicitSurface,
    sh: &'a Shared,
    sources: &'a [f64],
    dt: f64,
    g: f64,
    opts: &'a ExplicitOptions,
    threads: usize,
}

/// Thread `t`'s block of `n` items.
fn block(n: usize, t: usize, threads: usize) -> std::ops::Range<usize> {
    n * t / threads..n * (t + 1) / threads
}

impl Ctx<'_> {
    /// Thread `t`'s part of the sync step. Returns the base steps taken and the least base
    /// step.
    fn run(&self, t: usize) -> (usize, f64) {
        let (s, sh) = (self.s, self.sh);
        let levels = self.opts.levels.clamp(1, 16) as usize;
        let cycle = 1usize << (levels - 1);
        let (nc, nf) = (s.cells.len(), s.faces.len());
        let (cells, faces) = (block(nc, t, self.threads), block(nf, t, self.threads));
        let mut time = 0.0;
        let (mut base_steps, mut min_delta) = (0, f64::INFINITY);
        let (mut planned, mut delta, mut cur) = (false, 0.0, 0);
        loop {
            let left = self.dt - time;
            if left <= self.dt * 1e-12 {
                break;
            }
            // Plan the cycle: at the start, and again once a face's limit falls below its
            // tier's step. Every thread takes the same decision.
            let need = !planned || sh.replan.load(Relaxed);
            sh.barrier.wait();
            if need {
                planned = true;
                if t == 0 {
                    sh.plans.fetch_add(1, Relaxed);
                }
                if t == 0 {
                    sh.replan.store(false, Relaxed);
                }
                // Plan the cycle. Face limits: from the current state in the first cycle and for
                // faces that were dry; otherwise each face's limit from its last update.
                for k in faces.clone() {
                    if time > 0.0 && sh.face_dt[k].get().is_finite() {
                        continue;
                    }
                    self.face_limit(k, left);
                }
                sh.barrier.wait();
                let mut least = f64::INFINITY;
                for c in cells.clone() {
                    let d = s.adj[s.adj_start[c]..s.adj_start[c + 1]]
                        .iter()
                        .map(|a| sh.face_dt[a.face].get())
                        .fold(f64::INFINITY, f64::min);
                    sh.cell_dt[c].set(d);
                    least = least.min(d);
                }
                sh.mins[t].set(least);
                sh.barrier.wait();
                let dmin = sh.mins.iter().map(Af::get).fold(f64::INFINITY, f64::min);
                #[allow(clippy::cast_precision_loss)]
                let span = cycle as f64;
                let cycles = if dmin.is_finite() {
                    (left / (span * TIER_MARGIN * dmin)).ceil().max(1.0)
                } else {
                    1.0
                };
                delta = left / (cycles * span);
                // Tiers: the highest each cell's limit allows, then (Jacobi sweeps) no more than
                // one above any neighbour's.
                #[allow(clippy::cast_possible_truncation)]
                let top = (levels - 1) as u8;
                for c in cells.clone() {
                    let r = TIER_MARGIN * sh.cell_dt[c].get() / delta;
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let m = if r.is_finite() {
                        r.log2().floor().max(0.0).min(f64::from(top)) as u8
                    } else {
                        top
                    };
                    sh.tier[0][c].store(m, Relaxed);
                }
                sh.barrier.wait();
                cur = 0;
                for _ in 1..levels {
                    let (from, to) = (&sh.tier[cur], &sh.tier[1 - cur]);
                    for c in cells.clone() {
                        let mut m = from[c].load(Relaxed);
                        for a in &s.adj[s.adj_start[c]..s.adj_start[c + 1]] {
                            if a.other != NO_CELL {
                                m = m.min(from[a.other].load(Relaxed) + 1);
                            }
                        }
                        to[c].store(m, Relaxed);
                    }
                    cur = 1 - cur;
                    sh.barrier.wait();
                }
                let tier = &sh.tier[cur];
                {
                    let mut part = sh.part[t].lock().expect("not poisoned");
                    part.reset(levels);
                    for k in faces.clone() {
                        let f = &s.faces[k];
                        let m = match (f.from, f.to) {
                            (Side::Cell(a), Side::Cell(b)) => {
                                tier[a].load(Relaxed).min(tier[b].load(Relaxed))
                            }
                            (Side::Cell(a), Side::Head(_)) | (Side::Head(_), Side::Cell(a)) => {
                                tier[a].load(Relaxed)
                            }
                            (Side::Head(_), Side::Head(_)) => u8::MAX,
                        };
                        sh.face_tier[k].store(m, Relaxed);
                        if m != u8::MAX {
                            part.faces[m as usize].push(k);
                        }
                    }
                }
                sh.barrier.wait();
                {
                    let mut part = sh.part[t].lock().expect("not poisoned");
                    for c in cells.clone() {
                        let own = tier[c].load(Relaxed);
                        let adj = &s.adj[s.adj_start[c]..s.adj_start[c + 1]];
                        if adj.is_empty() && self.sources[c] == 0.0 {
                            continue; // no faces and no source: never touched
                        }
                        let m = adj
                            .iter()
                            .map(|a| sh.face_tier[a.face].load(Relaxed))
                            .fold(own, u8::min);
                        part.cells[m as usize].push(c);
                    }
                }
                sh.barrier.wait();
                if t == 0 {
                    let mut lists = sh.lists.write().expect("not poisoned");
                    lists.reset(levels);
                    for p in &sh.part {
                        let p = p.lock().expect("not poisoned");
                        for m in 0..levels {
                            lists.faces[m].extend_from_slice(&p.faces[m]);
                            lists.cells[m].extend_from_slice(&p.cells[m]);
                        }
                    }
                }
                sh.barrier.wait();
            }
            let tier = &sh.tier[cur];
            let lists = sh.lists.read().expect("not poisoned");
            for step in 0..cycle {
                let due = if step == 0 {
                    levels - 1
                } else {
                    (step.trailing_zeros() as usize).min(levels - 1)
                };
                // Pass 1: new flows of the faces due.
                let mut updates = 0;
                for m in 0..=due {
                    #[allow(clippy::cast_precision_loss)]
                    let dtm = delta * (1u64 << m) as f64;
                    let list = &lists.faces[m];
                    let mine = block(list.len(), t, self.threads);
                    updates += mine.len();
                    for &k in &list[mine] {
                        self.update_face(k, dtm);
                    }
                }
                sh.updates.fetch_add(updates, Relaxed);
                sh.barrier.wait();
                // Pass 2: each touched cell's limiter factor.
                for m in 0..=due {
                    let list = &lists.cells[m];
                    for &c in &list[block(list.len(), t, self.threads)] {
                        self.limit(c, due, delta);
                    }
                }
                sh.barrier.wait();
                // Pass 3: transfers, sources and levels.
                let mut limited = 0;
                for m in 0..=due {
                    let list = &lists.cells[m];
                    for &c in &list[block(list.len(), t, self.threads)] {
                        limited += self.gather(tier, c, due, delta);
                    }
                }
                if limited > 0 {
                    sh.limited.fetch_add(limited, Relaxed);
                }
                sh.barrier.wait();
                base_steps += 1;
            }
            drop(lists);
            min_delta = min_delta.min(delta);
            #[allow(clippy::cast_precision_loss)]
            {
                time += delta * cycle as f64;
            }
        }
        (base_steps, min_delta)
    }

    /// Face `k`'s stable step from the current state.
    fn face_limit(&self, k: usize, left: f64) {
        let (s, sh) = (self.s, self.sh);
        let f = &s.faces[k];
        if matches!((f.from, f.to), (Side::Head(_), Side::Head(_))) {
            return;
        }
        let (a, w) = s.face_geometry_at(f, &sh.eta);
        let qk = sh.q[k].get() * sh.scale[k].get();
        sh.face_dt[k].set(if a > 0.0 && w > 0.0 {
            self.opts.cfl * f.length / ((self.g * a / w).sqrt() + (qk / a).abs())
        } else {
            // A dry face may wet before its next update: by the water of a cell beside it, or
            // the rain on one over the rest of the sync step. Its limit is taken at the
            // deepest either could bring, so its first wet update is within its limit.
            let mut h = 0.0_f64;
            for side in [f.from, f.to] {
                if let Side::Cell(c) = side {
                    let cell = &s.cells[c];
                    let rain = self.sources[c].max(0.0) * left / cell.area();
                    h = h.max((sh.eta[c].get() - cell.bottom()).max(0.0) + rain);
                }
            }
            if h > 0.0 {
                self.opts.cfl * f.length / (self.g * h).sqrt()
            } else {
                f64::INFINITY
            }
        });
    }

    /// The step of a face of tier `m`.
    #[inline]
    fn tier_dt(&self, k: usize, delta: f64) -> (usize, f64) {
        let m = self.sh.face_tier[k].load(Relaxed) as usize;
        if m > 16 {
            return (m, 0.0);
        }
        #[allow(clippy::cast_precision_loss)]
        (m, delta * (1u32 << m) as f64)
    }

    /// A face's new flow over `dtm` from the current levels, and its limit.
    fn update_face(&self, k: usize, dtm: f64) {
        let (s, sh, g) = (self.s, self.sh, self.g);
        let f = &s.faces[k];
        let qk = sh.q[k].get() * sh.scale[k].get();
        sh.scale[k].set(1.0);
        let (a, w) = s.face_geometry_at(f, &sh.eta);
        if a > 0.0 && w > 0.0 {
            let r = a / w;
            let grad = (level_at(f.to, &sh.eta) - level_at(f.from, &sh.eta)) / f.length;
            // Friction implicit in the new flow's magnitude: `Q + c Q |Q| = P`, with `P` the
            // flow after inertia and gravity, solved exactly. It holds a face at its friction
            // balance at any step, including the first step of a face that starts from rest,
            // where friction lagged from `|Q^k| = 0` would be none at all.
            let c = g * dtm * f.n2 / (a * r * r.cbrt());
            let p = qk - g * a * dtm * grad;
            let qn = 2.0 * p / (1.0 + (1.0 + 4.0 * c * p.abs()).sqrt());
            sh.q[k].set(qn);
            let limit = self.opts.cfl * f.length / ((g * r).sqrt() + (qn / a).abs());
            sh.face_dt[k].set(limit);
            if limit < dtm {
                sh.replan.store(true, Relaxed);
            }
        } else {
            sh.q[k].set(0.0);
            sh.face_dt[k].set(f64::INFINITY);
        }
    }

    /// Cell `c`'s limiter factor: the share of its outflow over its faces due that it holds.
    fn limit(&self, c: usize, due: usize, delta: f64) {
        let (s, sh) = (self.s, self.sh);
        let mut out = 0.0;
        for a in &s.adj[s.adj_start[c]..s.adj_start[c + 1]] {
            let (m, dtm) = self.tier_dt(a.face, delta);
            if m > due {
                continue;
            }
            // Positive: out of this cell.
            let v = sh.q[a.face].get() * dtm;
            let v = if a.from { v } else { -v };
            if v > 0.0 {
                out += v;
            }
        }
        let vol = sh.vol[c].get();
        sh.factor[c].set(if out > vol { vol / out } else { 1.0 });
    }

    /// Cell `c`'s transfers over its faces due, its source over its own step if due, and its
    /// new level. Returns how many of its outflows the limiter scaled.
    fn gather(&self, tier: &[AtomicU8], c: usize, due: usize, delta: f64) -> usize {
        let (s, sh) = (self.s, self.sh);
        let mut vol = sh.vol[c].get();
        let mut limited = 0;
        for a in &s.adj[s.adj_start[c]..s.adj_start[c + 1]] {
            let k = a.face;
            let (m, dtm) = self.tier_dt(k, delta);
            if m > due {
                continue;
            }
            // Positive: out of this cell.
            let mut v = sh.q[k].get() * dtm;
            if !a.from {
                v = -v;
            }
            if v == 0.0 {
                continue;
            }
            let up = if v > 0.0 { c } else { a.other };
            if up != NO_CELL {
                let fac = sh.factor[up].get();
                if fac < 1.0 {
                    v *= fac;
                    if up == c {
                        // The upwind cell's thread records the scaling, once.
                        sh.scale[k].set(fac);
                        limited += 1;
                    }
                }
            }
            vol -= v;
            if a.other == NO_CELL {
                // Recorded from `from` to `to`.
                let along = if a.from { v } else { -v };
                sh.bflux[k].set(sh.bflux[k].get() + along);
            }
        }
        let ct = tier[c].load(Relaxed) as usize;
        if self.sources[c] != 0.0 && ct <= due {
            #[allow(clippy::cast_precision_loss)]
            let add = self.sources[c] * delta * (1u64 << ct) as f64;
            vol += add;
        }
        if vol < 0.0 {
            // Only a sink the cell could not supply (the limiter keeps transfers within it).
            sh.unmet[c].set(sh.unmet[c].get() - vol);
            vol = 0.0;
        }
        sh.vol[c].set(vol);
        sh.eta[c].set(s.cells[c].level(vol));
        limited
    }
}

fn level_at(s: Side, eta: &[Af]) -> f64 {
    match s {
        Side::Cell(c) => eta[c].get(),
        Side::Head(h) => h,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::Face;

    /// Two cells of 1 m² side by side, one 1 m deep; the face between them is 1 m wide.
    fn pair(n: f64) -> Network {
        let cell = |z: f64| VolumeFn::Pixels(Pixels::new(&[(z, 1.0)]));
        Network {
            volumes: vec![cell(0.0), cell(0.0)],
            faces: vec![Face {
                from: End::Volume(0),
                to: End::Volume(1),
                length: 1.0,
                n,
                section: Pixels::new(&[(0.0, 1.0)]),
                prev: None,
                next: None,
                beyond: [None, None],
                side: [None, None],
                corner: [[None, None], [None, None]],
            }],
            ..Network::default()
        }
    }

    #[test]
    fn dam_break_pair_conserves_and_settles() {
        let net = pair(0.3);
        let s = ExplicitSurface::new(&net, 0, &[]).unwrap();
        for levels in [1, 4] {
            let opts = ExplicitOptions {
                levels,
                ..ExplicitOptions::default()
            };
            let (mut eta, mut q) = (vec![1.0, 0.0], vec![0.0]);
            for _ in 0..2000 {
                let r = s.advance(&mut eta, &mut q, &[0.0, 0.0], 1.0, 9.81, &opts);
                assert_eq!(r.unmet_sinks, 0.0);
            }
            assert!((eta[0] + eta[1] - 1.0).abs() < 1e-12, "{eta:?}");
            assert!(
                (eta[0] - 0.5).abs() < 1e-3 && (eta[1] - 0.5).abs() < 1e-3,
                "{eta:?}"
            );
        }
    }

    #[test]
    fn a_dry_cell_never_goes_negative() {
        let net = pair(0.0);
        let s = ExplicitSurface::new(&net, 0, &[]).unwrap();
        let (mut eta, mut q) = (vec![1e-4, 0.0], vec![0.0]);
        let r = s.advance(
            &mut eta,
            &mut q,
            &[-1.0, 0.0],
            1.0,
            9.81,
            &ExplicitOptions::default(),
        );
        assert!(eta[0] >= 0.0 && eta[1] >= 0.0);
        assert!((r.unmet_sinks - (1.0 - 1e-4)).abs() < 1e-6, "{r:?}");
    }
}

//! An explicit 2D surface with local time steps (design `docs/design/explicit-surface.md`,
//! spec 4.5): local inertial faces (Bates et al. 2010) on the subgrid faces of spec 3.2,
//! cells in power-of-two time-step tiers (Sanders 2008), every face transfer moving the same
//! volume out of one cell and into the other.
//!
//! A prototype, off by default: the implicit surface of [`crate::step`] is the engine's own.

use std::sync::atomic::Ordering::{AcqRel, Acquire, Relaxed, Release};
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, AtomicUsize};
use std::sync::{Arc, Mutex};

use inundate_geom::{Pixels, VolumeFn};

use crate::step::{End, Network, SD_FILM_DEPTH};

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
    /// Advection of momentum in the face update (spec 4.3's Stelling-Duinmeijer form, design
    /// Section 1); `false`: local inertial.
    pub advection: bool,
    /// A face's flow area at its upwind cell's level (the default; spec 3.2,
    /// `StepOptions::upwind_face_depth`).
    pub upwind_depth: bool,
    /// Show lower tiers' faces a higher-tier cell's level between its steps (design Section
    /// 2); off: its level at the start of its step.
    pub interpolate_between: bool,
}

impl Default for ExplicitOptions {
    fn default() -> Self {
        Self {
            levels: 4,
            cfl: 0.7,
            threads: 1,
            island_area: 300.0,
            advection: true,
            upwind_depth: true,
            interpolate_between: true,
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
    /// The length its stable step is taken over (spec 4.5 design Section 2).
    cfl_length: f64,
    n2: f64,
    section: Geom,
    /// The neighbours advection reads (spec 4.3): the faces beyond the `from` and `to` cells
    /// on the same axis, the known flows beyond them where there is no face, the parallel
    /// faces on either side, and the transverse faces of the momentum control volume.
    prev: Option<usize>,
    next: Option<usize>,
    beyond: [Option<f64>; 2],
    beyond_speed: [Option<f64>; 2],
    side: [Option<usize>; 2],
    corner: [[Option<usize>; 2]; 2],
    /// The face's own ends and section, kept for a face another solver moves (whose `from`,
    /// `to` and `section` above are empty), so that its velocity can be found for advection.
    ends: (Side, Side),
    real: Geom,
}

/// What one call of [`ExplicitSurface::advance`] did.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ExplicitReport {
    /// Base steps taken.
    pub base_steps: usize,
    /// Face updates (the work).
    pub face_updates: usize,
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
    /// Face updates whose new stable step fell below the step they took: the flow changed
    /// faster within a cycle than the tiers allowed for (the next cycle's tiers use the new
    /// limit).
    pub over_limit: usize,
}

/// The surface cells and faces of a [`Network`], for explicit stepping.
#[derive(Debug)]
pub struct ExplicitSurface {
    /// Index of the first surface cell among the network's volumes.
    pub first: usize,
    /// Index of the first face among the network's links.
    pub first_link: usize,
    geo: Arc<Geo>,
    /// Each face's fixed head, where it has one (`NaN` elsewhere): the network's at
    /// construction, changed by [`Self::set_head`].
    heads: Vec<f64>,
    /// The split into blocks, its threads and the state they share, for the last thread
    /// count used.
    plan: Mutex<Option<Box<Plan>>>,
}

impl Clone for ExplicitSurface {
    fn clone(&self) -> Self {
        Self {
            first: self.first,
            first_link: self.first_link,
            geo: Arc::clone(&self.geo),
            heads: self.heads.clone(),
            plan: Mutex::new(None),
        }
    }
}

/// The surface's cells and faces.
#[derive(Debug)]
struct Geo {
    cells: Vec<Geom>,
    faces: Vec<EFace>,
    /// Cells whose level another solver sets (`ExplicitSurface::with_held`): this one moves
    /// it within the step, then puts it back and counts the water its faces and sources
    /// brought.
    held: Vec<bool>,
    /// Per cell, the faces that touch it: `adj[adj_start[c]..adj_start[c + 1]]`.
    adj_start: Vec<usize>,
    adj: Vec<usize>,
    /// Per cell, the cells that share a face with it: `nbr[adj_start[c]..]` as for `adj`,
    /// `usize::MAX` where the face's other side is a fixed head.
    nbr: Vec<usize>,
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
                    cfl_length: f.length,
                    n2: 0.0,
                    section: Geom::One(0.0, 0.0),
                    prev: None,
                    next: None,
                    beyond: [None, None],
                    beyond_speed: [None, None],
                    side: [None, None],
                    corner: [[None, None], [None, None]],
                    ends: (from, to),
                    real: Geom::new(&f.section),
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
                cfl_length: if matches!((from, to), (Side::Head(_), _) | (_, Side::Head(_))) {
                    2.0 * f.length
                } else {
                    f.length
                },
                n2: f.n * f.n,
                section: Geom::new(&f.section),
                prev: f.prev,
                next: f.next,
                beyond: f.beyond,
                beyond_speed: f.beyond_speed,
                side: f.side,
                corner: f.corner,
                ends: (from, to),
                real: Geom::new(&f.section),
            });
        }
        for c in 0..cells.len() {
            count[c + 1] += count[c];
        }
        let adj_start = count.clone();
        let mut fill = count;
        let mut adj = vec![0; adj_start[cells.len()]];
        for (k, f) in faces.iter().enumerate() {
            for s in [f.from, f.to] {
                if let Side::Cell(c) = s {
                    adj[fill[c]] = k;
                    fill[c] += 1;
                }
            }
        }
        let nbr = (0..cells.len())
            .flat_map(|c| {
                let faces = &faces;
                adj[adj_start[c]..adj_start[c + 1]].iter().map(move |&k| {
                    match (faces[k].from, faces[k].to) {
                        (Side::Cell(x), Side::Cell(y)) => {
                            if x == c {
                                y
                            } else {
                                x
                            }
                        }
                        _ => usize::MAX,
                    }
                })
            })
            .collect();
        let heads = faces
            .iter()
            .map(|f| match (f.from, f.to) {
                (Side::Head(h), _) | (_, Side::Head(h)) => h,
                _ => f64::NAN,
            })
            .collect();
        Ok(Self {
            first,
            first_link: net.conduits.len() + net.structures.len(),
            heads,
            geo: Arc::new(Geo {
                held: vec![false; cells.len()],
                cells,
                faces,
                adj_start,
                adj,
                nbr,
            }),
            plan: Mutex::new(None),
        })
    }

    /// The same surface with the cells `held` marks held: [`Self::advance`] steps them as any
    /// cell, with an extra source of the caller's (`held_src`, the other solver's own rate of
    /// change of their water), so that their faces see their level move over the step; at the
    /// end it puts their levels back as they were, and reports the volume their faces and
    /// sources brought them (negative if they lost water), less the extra source, in
    /// `held_net` instead of adding it. Their outflows are still limited to what they hold
    /// (design Section 3: the split's network-step cells).
    ///
    /// # Panics
    ///
    /// If the surface is shared (a clone exists).
    #[must_use]
    pub fn with_held(mut self, held: &[bool]) -> Self {
        let geo = Arc::get_mut(&mut self.geo).expect("an unshared surface");
        for (c, h) in geo.held.iter_mut().enumerate() {
            *h = held.get(c).copied().unwrap_or(false);
        }
        self.plan = Mutex::new(None);
        self
    }

    /// Number of surface faces.
    #[must_use]
    pub fn faces(&self) -> usize {
        self.geo.faces.len()
    }

    /// Moves the fixed head of face `k` (counted from the first face) to `h`, m: a level
    /// boundary that varies in time (spec 7). A face without a fixed head is left alone.
    pub fn set_head(&mut self, k: usize, h: f64) {
        if self.heads[k].is_finite() {
            self.heads[k] = h;
        }
    }

    /// Number of surface cells.
    pub fn cells(&self) -> usize {
        self.geo.cells.len()
    }

    /// Surface cell `c`'s volume at level `eta`, m³.
    #[must_use]
    pub fn cell_volume(&self, c: usize, eta: f64) -> f64 {
        self.geo.cells[c].volume(eta)
    }

    /// Advances the surface over `dt` from the levels in `eta` (the whole network's, cells
    /// from [`Self::first`]) and the face flows in `q` (the whole network's links, faces from
    /// [`Self::first_link`]), with `sources.get(c)` m³/s on surface cell `c` held over the step.
    /// Held cells (`Self::with_held`) take `held_src.get(c)` m³/s more (none if it is
    /// empty), and their net water, without it, goes to `held_net`.
    ///
    /// With `opts.threads` above one, the cells are split into that many contiguous blocks,
    /// each stepped by its own thread (design Section 4). The levels and flows it leaves do not
    /// depend on the number of threads, bit for bit.
    #[allow(clippy::too_many_arguments)] // the state, the step and its outputs
    pub fn advance(
        &self,
        eta: &mut [f64],
        q: &mut [f64],
        sources: &[f64],
        dt: f64,
        g: f64,
        opts: &ExplicitOptions,
        held_net: &mut [f64],
        held_src: &[f64],
    ) -> ExplicitReport {
        let geo = &*self.geo;
        let nc = geo.cells.len();
        let nf = geo.faces.len();
        let eta = &mut eta[self.first..self.first + nc];
        let q = &mut q[self.first_link..self.first_link + nf];
        // Blocks of fewer cells cost more in meeting than they save.
        let threads = opts.threads.clamp(1, (nc / MIN_BLOCK_CELLS).max(1));
        let mut guard = self
            .plan
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if guard.as_ref().is_none_or(|p| p.threads != threads) {
            *guard = None; // its threads end first
            *guard = Some(Box::new(Plan::new(&self.geo, threads)));
        }
        let plan = guard.as_deref_mut().expect("a plan");
        let sh = &*plan.sh;
        // What the last advance left is kept where the network step and the driver did not
        // change it: a cell's volume (not recomputed from its level), and a face's flow,
        // advected velocity and stable step from its last update. Only the cells whose level
        // moved, and the faces at them or whose flow changed, start afresh.
        let primed = plan.primed;
        for (c, &e) in eta.iter().enumerate() {
            let moved = !primed || sh.eta.get(c).to_bits() != e.to_bits();
            plan.moved[c] = moved;
            if moved {
                sh.eta.set(c, e);
                sh.vol.set(c, geo.cells[c].volume(e));
            }
            let own = if geo.held[c] {
                held_src.get(c).copied().unwrap_or(0.0)
            } else {
                0.0
            };
            sh.src.set(c, sources[c] + own);
        }
        let moved = &plan.moved;
        let at_moved = |s: Side| matches!(s, Side::Cell(c) if moved[c]);
        // Only the faces at a fixed head carry boundary flow.
        for &k in &plan.heads {
            sh.inflow.set(k, 0.0);
            sh.outflow.set(k, 0.0);
        }
        // A face whose fixed head moved starts afresh, as one whose cell moved.
        let mut head_moved = vec![false; if primed { 0 } else { nf }];
        for &k in &plan.heads {
            let h = self.heads[k];
            if sh.head.get(k).to_bits() != h.to_bits() {
                sh.head.set(k, h);
                if primed {
                    head_moved.resize(nf, false);
                    head_moved[k] = true;
                }
            }
        }
        for (k, &x) in q.iter().enumerate() {
            let f = &geo.faces[k];
            if primed
                && sh.q.get(k).to_bits() == x.to_bits()
                && !head_moved.get(k).copied().unwrap_or(false)
                && ![f.from, f.to, f.ends.0, f.ends.1].into_iter().any(at_moved)
            {
                continue;
            }
            sh.q.set(k, x);
            sh.face_dt.set(k, f64::INFINITY);
            // What advection reads of the face: its flow and its velocity at the start.
            let lev = |s: Side| match s {
                Side::Cell(c) => eta[c],
                Side::Head(_) => self.heads[k],
            };
            // At the area the face update takes (spec 4.3): the higher level, or the upwind.
            let (l0, l1) = (lev(f.ends.0), lev(f.ends.1));
            let level = match (opts.upwind_depth, x) {
                (true, x) if x > 0.0 => l0,
                (true, x) if x < 0.0 => l1,
                _ => l0.max(l1),
            };
            let (a, w) = f.real.volume_slope(level);
            sh.qs.set(k, x);
            sh.us.set(k, advecting_velocity(x, a, w));
        }
        plan.primed = true;
        // A held cell's volume at the start: its faces' limiter draws on what it holds, and
        // its volume and level go back to these at the end.
        for (c, h) in held_net.iter_mut().enumerate() {
            *h = if geo.held[c] { sh.vol.get(c) } else { 0.0 };
        }
        let plan = &*plan;
        let job = Job { dt, g, opts: *opts };
        sh.post(Some(job), &plan.workers);
        let mut reports = vec![ExplicitReport::default(); threads];
        reports[0] = geo.block(
            sh,
            &Block {
                me: 0,
                cells: plan.bounds[0]..plan.bounds[1],
                faces: &plan.faces_of[0],
                edge: &plan.edges[0],
            },
            &job,
        );
        while sh.done.load(Acquire) + 1 < threads {
            std::hint::spin_loop();
        }
        for (me, r) in reports.iter_mut().enumerate().skip(1) {
            *r = *sh.reports[me]
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
        }
        let mut rep = reports[0];
        for r in &reports[1..] {
            rep.face_updates += r.face_updates;
            rep.limited += r.limited;
            rep.over_limit += r.over_limit;
        }
        // Sinks a cell could not supply are rare: the cells are summed, and cleared for the
        // next sync step, only when there were some.
        if sh.any_unmet.swap(false, Relaxed) {
            rep.unmet_sinks = (0..nc).map(|c| sh.unmet.get(c)).sum();
            for c in 0..nc {
                sh.unmet.set(c, 0.0);
            }
        }
        for &k in &plan.heads {
            rep.boundary_inflow += sh.inflow.get(k);
            rep.boundary_outflow += sh.outflow.get(k);
        }
        for (c, h) in held_net.iter_mut().enumerate() {
            if geo.held[c] {
                let v0 = *h;
                *h = sh.vol.get(c) - v0 - held_src.get(c).copied().unwrap_or(0.0) * dt;
                sh.vol.set(c, v0);
                sh.eta.set(c, eta[c]);
            }
        }
        for (c, e) in eta.iter_mut().enumerate() {
            *e = sh.eta.get(c);
        }
        for (k, x) in q.iter_mut().enumerate() {
            *x = sh.q.get(k);
        }
        rep
    }
}

impl Geo {
    /// The advective acceleration of face `f` (flow `q`, area `a`), m/s²: spec 4.3's
    /// Stelling-Duinmeijer form, normal and cross terms, from the neighbours' flows and
    /// velocities at the end of the last base step (`sh.qs`, `sh.us`) and the cells' volumes.
    fn advection(&self, f: &EFace, q: f64, a: f64, sh: &Shared) -> f64 {
        let u = q / a;
        // Beyond the last face: a fixed head continues this face's flow (zero gradient); a
        // known edge inflow enters at this face's area; a wall carries nothing.
        let beyond = |side: usize, end: Side| match (end, f.beyond[side]) {
            (Side::Head(_), _) => (q, u),
            (Side::Cell(_), Some(b)) => (b, f.beyond_speed[side].unwrap_or(b / a)),
            (Side::Cell(_), None) => (0.0, 0.0),
        };
        let (q_prev, u_prev) = f
            .prev
            .map_or_else(|| beyond(0, f.from), |k| (sh.qs.get(k), sh.us.get(k)));
        let (q_next, u_next) = f
            .next
            .map_or_else(|| beyond(1, f.to), |k| (sh.qs.get(k), sh.us.get(k)));
        let qbar_from = 0.5 * (q_prev + q);
        let qbar_to = 0.5 * (q + q_next);
        let flux_from = qbar_from * if qbar_from >= 0.0 { u_prev } else { u };
        let flux_to = qbar_to * if qbar_to >= 0.0 { u } else { u_next };
        // The mass of the momentum control volume: the mean of the two cells' cross-sections
        // along the face (a fixed head has none; the face's area stands in).
        let cross_section = |s: Side| match s {
            Side::Cell(c) => sh.vol.get(c) / f.length,
            Side::Head(_) => a,
        };
        let hbar = 0.5 * (cross_section(f.from) + cross_section(f.to));
        let (u_up, accelerating) = if q >= 0.0 {
            (u_prev, u > u_prev)
        } else {
            (u_next, u < u_next)
        };
        let normal = if accelerating {
            // A contraction: the energy-head form u ∂u/∂x, upwind.
            if q >= 0.0 {
                u * (u - u_up) / f.length
            } else {
                u * (u_up - u) / f.length
            }
        } else if hbar > 0.0 {
            ((flux_to - flux_from) - u * (qbar_to - qbar_from)) / (f.length * hbar)
        } else {
            0.0
        };
        let corner_q = |s: usize| {
            f.corner[s]
                .iter()
                .flatten()
                .map(|&c| 0.5 * sh.qs.get(c))
                .sum::<f64>()
        };
        let side_u = |s: usize| f.side[s].map_or(0.0, |k| sh.us.get(k));
        let (q_lo, q_hi) = (corner_q(0), corner_q(1));
        let cross = if (q_lo == 0.0 && q_hi == 0.0) || hbar <= 0.0 {
            0.0
        } else {
            let u_lo = if q_lo > 0.0 { side_u(0) } else { u };
            let u_hi = if q_hi >= 0.0 { u } else { side_u(1) };
            ((q_hi * u_hi - q_lo * u_lo) - u * (q_hi - q_lo)) / (f.length * hbar)
        };
        normal + cross
    }

    /// One block's part of [`Self::advance`]. Every block of the split runs it at once, on
    /// the same `sh`, so that the barriers match.
    #[allow(clippy::too_many_lines)]
    fn block(&self, sh: &Shared, b: &Block, job: &Job) -> ExplicitReport {
        let (dt, g, opts, sources) = (job.dt, job.g, &job.opts, &sh.src);
        let (eta, q, vol, face_dt) = (&sh.eta, &sh.q, &sh.vol, &sh.face_dt);
        let mine = |c: usize| b.cells.contains(&c);
        // A side's level: a cell's, or face `k`'s fixed head for this call.
        let lvl = |s: Side, k: usize| match s {
            Side::Cell(c) => eta.get(c),
            Side::Head(_) => sh.head.get(k),
        };
        // A copy of the flows of the faces this block shares but is not primary for: it
        // steps them as the primary does, from the same values, so the two copies agree.
        let mut local: Vec<f64> = b
            .faces
            .iter()
            .filter(|r| !r.primary())
            .map(|r| q.get(r.k as usize))
            .collect();
        let get_q = |r: FaceRef, local: &[f64]| {
            if r.primary() {
                q.get(r.k as usize)
            } else {
                local[r.copy as usize]
            }
        };
        let set_q = |r: FaceRef, v: f64, local: &mut [f64]| {
            if r.primary() {
                q.set(r.k as usize, v);
            } else {
                local[r.copy as usize] = v;
            }
        };
        let mut rep = ExplicitReport {
            min_base_dt: f64::INFINITY,
            ..ExplicitReport::default()
        };
        let levels = opts.levels.clamp(1, 16);
        let cycle = 1usize << (levels - 1);
        let mut by_tier: Vec<Vec<FaceRef>> = vec![Vec::new(); levels as usize];
        let mut cells_by_tier: Vec<Vec<usize>> = vec![Vec::new(); levels as usize];
        let mut out = vec![0.0; b.cells.len()];
        let base = b.cells.start;
        let (mut touched, mut was_touched) = (Vec::new(), Vec::new());
        let levels_n = opts.levels.clamp(1, 16) as usize;
        // Each own cell's transfers and sources since its own step began, applied when that
        // step ends (Sanders 2008): within its step a cell's level holds still, as the faces
        // of lower tiers beside it see it. `changed[m]`: the cells of tier `m` with some.
        let mut pending = vec![0.0; b.cells.len()];
        // Of `pending`, what the faces of each own cell's own tier moved (all at its step's
        // start), and the cells of a higher tier that a lower tier's face moved water into or
        // out of in this cycle (design Section 2, levels between steps).
        let mut pend_own = vec![0.0; b.cells.len()];
        let mut between: Vec<usize> = Vec::new();
        let mut is_between = vec![false; b.cells.len()];
        let mut changed: Vec<Vec<usize>> = vec![Vec::new(); levels_n];
        let mut dirty = vec![false; b.cells.len()];
        let (mut fell, mut visit, mut seen) = (Vec::new(), Vec::new(), vec![false; b.cells.len()]);
        let mut seeds = Vec::new();
        // The end of the steps of tiers 0 to `m_max`: each such cell takes its source over its
        // step and its pending transfers, and its new level.
        let end_steps = |m_max: usize,
                         delta: f64,
                         cells_by_tier: &[Vec<usize>],
                         changed: &mut [Vec<usize>],
                         pending: &mut [f64],
                         pend_own: &mut [f64],
                         dirty: &mut [bool]| {
            for (m, cells) in cells_by_tier.iter().enumerate().take(m_max + 1) {
                #[allow(clippy::cast_precision_loss)]
                let dtm = delta * (1u64 << m) as f64;
                for &c in cells {
                    pending[c - base] += sources.get(c) * dtm;
                    if !dirty[c - base] {
                        dirty[c - base] = true;
                        changed[m].push(c);
                    }
                }
            }
            for list in changed.iter_mut().take(m_max + 1) {
                for &c in list.iter() {
                    let mut v = vol.get(c) + pending[c - base];
                    // A held cell keeps a deficit: its volume goes back at the end, and the
                    // network step, which holds the cell, is given the water it gained.
                    if v < 0.0 && !self.held[c] {
                        // A sink the cell could not supply (the limiter keeps transfers
                        // within what a cell holds).
                        sh.unmet.set(c, sh.unmet.get(c) - v);
                        sh.any_unmet.store(true, Relaxed);
                        v = 0.0;
                    }
                    vol.set(c, v);
                    eta.set(c, self.cells[c].level(v.max(0.0)));
                    pending[c - base] = 0.0;
                    pend_own[c - base] = 0.0;
                    dirty[c - base] = false;
                }
                list.clear();
            }
        };
        let mut t = 0.0;
        while t < dt * (1.0 - 1e-12) {
            // Face limits: each face's limit from its last update; from the current state
            // for faces that were dry, and for those `advance` started afresh.
            for &r in b.faces {
                let k = r.k as usize;
                if !r.primary() || face_dt.get(k).is_finite() {
                    continue;
                }
                let f = &self.faces[k];
                let (l_from, l_to) = (lvl(f.from, k), lvl(f.to, k));
                let level = match (opts.upwind_depth, q.get(k)) {
                    (true, x) if x > 0.0 => l_from,
                    (true, x) if x < 0.0 => l_to,
                    _ => l_from.max(l_to),
                };
                let (a, w) = f.section.volume_slope(level);
                let lim = if a > 0.0 && w > 0.0 {
                    let h = a / w;
                    // A film carries no advection and sets no speed limit (spec 4.3, as the
                    // implicit surface's Courant limit): its flow over a vanishing area is
                    // no speed, and the outflow limiter keeps its cell from going below empty.
                    let u = if h >= SD_FILM_DEPTH {
                        (q.get(k) / a).abs()
                    } else {
                        0.0
                    };
                    opts.cfl * f.cfl_length / ((g * h).sqrt() + u)
                } else {
                    // A dry face may wet before its next update: by the water of a cell
                    // beside it, or the rain on one over the rest of the sync step. Its
                    // limit is taken at the deepest either could bring.
                    let mut h = 0.0_f64;
                    for s in [f.from, f.to] {
                        if let Side::Cell(c) = s {
                            let cell = &self.cells[c];
                            let rain = sources.get(c).max(0.0) * (dt - t) / cell.area();
                            h = h.max((eta.get(c) - cell.bottom()).max(0.0) + rain);
                        }
                    }
                    if h > 0.0 {
                        opts.cfl * f.cfl_length / (g * h).sqrt()
                    } else {
                        f64::INFINITY
                    }
                };
                face_dt.set(k, lim);
            }
            sh.barrier.wait();
            let mut my_min = f64::INFINITY;
            for c in b.cells.clone() {
                let d = self.adj[self.adj_start[c]..self.adj_start[c + 1]]
                    .iter()
                    .map(|&k| face_dt.get(k))
                    .fold(f64::INFINITY, f64::min);
                sh.cell_dt.set(c, d);
                my_min = my_min.min(d);
            }
            sh.dmin.set(b.me, my_min);
            sh.barrier.wait();
            let dmin = (0..sh.barrier.n)
                .map(|i| sh.dmin.get(i))
                .fold(f64::INFINITY, f64::min);
            let left = dt - t;
            #[allow(clippy::cast_precision_loss)]
            let span = cycle as f64;
            let cycles = if dmin.is_finite() {
                (left / (span * dmin)).ceil().max(1.0)
            } else {
                1.0
            };
            let delta = left / (cycles * span);
            rep.min_base_dt = rep.min_base_dt.min(delta);
            // Tiers, in two passes of in-place min sweeps (design Section 2).
            //
            // 1. Reach. A wave leaving a cell of tier `m` at its stable speed crosses up to
            //    `reach(m) = ⌈α 2^(M−1−m)⌉` cells (at most 14) in a cycle, so every cell within
            //    that many rings takes a tier no higher than `m`. Each cell keeps, for each
            //    tier `m`, its distance in rings to the nearest cell whose own tier is `m` or
            //    lower, up to 15 (four bits each in `sh.reach`); a sweep takes, tier by tier,
            //    the least of its own and its neighbours' plus one. That is a min-plus fixed
            //    point, reached in `reach(0)` sweeps. A cell's tier is then the least `m`
            //    whose distance is within `reach(m)`.
            // 2. Smoothing: no more than one above any neighbour, the fixed point
            //    `m_c = min_d (m_d + dist(c, d))`, reached in `M − 1` sweeps.
            //
            // The sweeps work in place: a value read during a sweep is the neighbour's value
            // from that sweep or the one before, never above the Jacobi iterate and never below
            // the fixed point, so after the sweeps every value is the fixed point whatever the
            // timing. A cell can only fall if a neighbour fell in the last sweep, so after the
            // first sweep only those cells, and cells on the block's edge, are visited.
            let tiers = &sh.tier;
            let dist = &sh.reach;
            // `reach(m)` for each tier, once per cycle.
            let mut reach = [0u64; 16];
            for (m, r) in reach.iter_mut().enumerate().take(levels as usize) {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let x = (opts.cfl * f64::from(1u32 << (levels as usize - 1 - m))).ceil() as u64;
                *r = x.min(14);
            }
            for c in b.cells.clone() {
                let r = sh.cell_dt.get(c) / delta;
                let m = if r.is_finite() {
                    floor_log2(r).min(levels - 1)
                } else {
                    levels - 1
                };
                // Distance 0 for tiers `m` and above, 15 (none within reach) below.
                let mut d = 0u64;
                for j in 0..m {
                    d |= 15 << (4 * j);
                }
                dist[c].store(d, Relaxed);
                if m + 1 < levels {
                    seeds.push(c);
                }
            }
            // Lanes of the tiers in use, and their low bits.
            let lanes = if levels >= 16 {
                u64::MAX
            } else {
                (1u64 << (4 * levels)) - 1
            };
            let ones = 0x1111_1111_1111_1111u64 & lanes;
            let spread = |c: usize| -> bool {
                let old = dist[c].load(Relaxed);
                if old == 0 {
                    return false; // tier 0: nothing nearer
                }
                // Lane-wise least of the neighbours' distances, then one more ring
                // (saturating at 15), then the least of that and the cell's own.
                let mut near = u64::MAX;
                for &n in &self.nbr[self.adj_start[c]..self.adj_start[c + 1]] {
                    if n != usize::MAX {
                        near = nibble_min(near, dist[n].load(Relaxed));
                    }
                }
                let full = ((near & 0x7777_7777_7777_7777) + 0x1111_1111_1111_1111)
                    & near
                    & 0x8888_8888_8888_8888;
                let next = (near + (ones & !(full >> 3))) & lanes;
                let d = nibble_min(old, next);
                if d != old {
                    dist[c].store(d, Relaxed);
                }
                d != old
            };
            let lower = |c: usize| -> bool {
                let old = tiers[c].load(Relaxed);
                let mut m = old;
                for &n in &self.nbr[self.adj_start[c]..self.adj_start[c + 1]] {
                    if n != usize::MAX {
                        m = m.min(tiers[n].load(Relaxed) + 1);
                    }
                }
                if m < old {
                    tiers[c].store(m, Relaxed);
                }
                m < old
            };
            #[allow(clippy::cast_possible_truncation)]
            for (pass, sweeps) in [(0, reach[0] as u32), (1, levels - 1)] {
                let rule: &dyn Fn(usize) -> bool = if pass == 0 { &spread } else { &lower };
                if pass == 1 {
                    // Distances to tiers, each block its own cells, once every block's reach
                    // sweeps are done.
                    sh.barrier.wait();
                    for c in b.cells.clone() {
                        let d = dist[c].load(Relaxed);
                        let m = (0..levels)
                            .find(|&j| (d >> (4 * j)) & 15 <= reach[j as usize])
                            .unwrap_or(levels - 1);
                        tiers[c].store(m, Relaxed);
                        // Only a tier two below the top lowers a neighbour.
                        if m + 2 < levels {
                            seeds.push(c);
                        }
                    }
                }
                // The first sweep visits the seeds and their neighbours: a cell none of whose
                // neighbours is a seed already holds the fixed point's value.
                std::mem::swap(&mut fell, &mut seeds);
                seeds.clear();
                for _ in 1..=sweeps {
                    sh.barrier.wait();
                    visit.clear();
                    for &c in b.edge.iter().chain(&fell) {
                        for &n in std::iter::once(&c)
                            .chain(&self.nbr[self.adj_start[c]..self.adj_start[c + 1]])
                        {
                            if mine(n) && !seen[n - base] {
                                seen[n - base] = true;
                                visit.push(n);
                            }
                        }
                    }
                    visit.sort_unstable();
                    fell.clear();
                    for &c in &visit {
                        seen[c - base] = false;
                        if rule(c) {
                            fell.push(c);
                        }
                    }
                }
            }
            sh.barrier.wait();
            let tier = |c: usize| tiers[c].load(Relaxed);
            for v in &mut by_tier {
                v.clear();
            }
            for v in &mut cells_by_tier {
                v.clear();
            }
            for &r in b.faces {
                let f = &self.faces[r.k as usize];
                let m = match (f.from, f.to) {
                    (Side::Cell(a), Side::Cell(c)) => tier(a).min(tier(c)),
                    (Side::Cell(a), Side::Head(_)) | (Side::Head(_), Side::Cell(a)) => tier(a),
                    (Side::Head(_), Side::Head(_)) => continue,
                };
                by_tier[m as usize].push(r);
            }
            for c in b.cells.clone() {
                if sources.get(c) != 0.0 {
                    cells_by_tier[tier(c) as usize].push(c);
                }
            }
            for step in 0..cycle {
                sh.barrier.wait();
                // Tiers 0 to `due` step now.
                let due = if step == 0 {
                    levels as usize - 1
                } else {
                    (step.trailing_zeros() as usize).min(levels as usize - 1)
                };
                // The limiter's factors of the last step go back to one (no other block
                // reads them in this phase).
                for &c in &was_touched {
                    sh.factor.set(c, 1.0);
                }
                was_touched.clear();
                // New flows of the faces due, from the current levels, and each own cell's
                // outflow over them.
                for m in 0..=due {
                    #[allow(clippy::cast_precision_loss)]
                    let dtm = delta * (1u64 << m) as f64;
                    for &fr in &by_tier[m] {
                        let k = fr.k as usize;
                        let f = &self.faces[k];
                        let mut qk = get_q(fr, &local);
                        // Each level read once: they are atomics, whose loads are not merged.
                        let (l_from, l_to) = (lvl(f.from, k), lvl(f.to, k));
                        // The flow area at the higher level, or at the upwind one (spec 4.3).
                        let level = match (opts.upwind_depth, qk) {
                            (true, q) if q > 0.0 => l_from,
                            (true, q) if q < 0.0 => l_to,
                            _ => l_from.max(l_to),
                        };
                        let (a, w) = f.section.volume_slope(level);
                        if fr.primary() {
                            sh.fa.set(k, a);
                            sh.fw.set(k, w);
                        }
                        if a > 0.0 && w > 0.0 {
                            let r = a / w;
                            let grad = (l_to - l_from) / f.length;
                            if opts.advection && r >= SD_FILM_DEPTH {
                                // The velocity is the state (spec 4.3, as on the implicit
                                // surface): the face carries its last velocity into its new
                                // area. A face that deepens as a front arrives keeps its speed.
                                let u = sh.us.get(k);
                                if u != 0.0 {
                                    qk = u * a;
                                }
                                qk -= dtm * a * self.advection(f, qk, a, sh);
                            }
                            // Friction implicit in the new flow's magnitude,
                            // `Q + c Q |Q| = P` with `P` the flow after inertia and gravity,
                            // solved exactly. It holds a face at its friction balance at
                            // any step, and it acts on the first step of a face that starts
                            // from rest, where friction lagged from `|Q^k| = 0` is none.
                            let p = qk - g * a * dtm * grad;
                            // On a film so thin that `A R^{4/3}` underflows, friction holds
                            // the flow at rest; without friction there is no term (the
                            // quotient would be 0 / 0, a NaN that emptied the cell).
                            let den = a * r * cbrt_pos(r);
                            qk = if f.n2 == 0.0 {
                                p
                            } else if den > 0.0 && den.is_normal() {
                                let c = g * dtm * f.n2 / den;
                                2.0 * p / (1.0 + (1.0 + 4.0 * c * p.abs()).sqrt())
                            } else {
                                0.0
                            };
                            if fr.primary() {
                                let lim = opts.cfl * f.cfl_length
                                    / ((g * r).sqrt()
                                        + if r >= SD_FILM_DEPTH {
                                            (qk / a).abs()
                                        } else {
                                            0.0
                                        });
                                face_dt.set(k, lim);
                                if lim < dtm {
                                    rep.over_limit += 1;
                                }
                            }
                        } else {
                            qk = 0.0;
                            if fr.primary() {
                                face_dt.set(k, f64::INFINITY);
                            }
                        }
                        set_q(fr, qk, &mut local);
                        let v = qk * dtm;
                        if let Side::Cell(c) = upwind(f, v)
                            && mine(c)
                        {
                            if out[c - base] == 0.0 {
                                touched.push(c);
                            }
                            out[c - base] += v.abs();
                        }
                        if fr.primary() {
                            rep.face_updates += 1;
                        }
                    }
                }
                // Limiter: no cell gives more than it holds.
                for &c in &touched {
                    let o = out[c - base];
                    let v = (vol.get(c) + pending[c - base]).max(0.0);
                    sh.factor.set(c, if o > v { v / o } else { 1.0 });
                }
                sh.barrier.wait();
                // Transfers, into and out of this block's cells.
                for m in 0..=due {
                    #[allow(clippy::cast_precision_loss)]
                    let dtm = delta * (1u64 << m) as f64;
                    for &fr in &by_tier[m] {
                        let k = fr.k as usize;
                        let f = &self.faces[k];
                        let qk = get_q(fr, &local);
                        let mut v = qk * dtm;
                        let mut q_end = qk;
                        if v != 0.0
                            && let Side::Cell(c) = upwind(f, v)
                        {
                            let fc = sh.factor.get(c);
                            if fc < 1.0 {
                                q_end = qk * fc;
                                set_q(fr, q_end, &mut local);
                                v *= fc;
                                if fr.primary() {
                                    rep.limited += 1;
                                }
                            }
                        }
                        // What advection reads of the face at the next base step: its flow
                        // and velocity now (after the next barrier, as every face's update).
                        if opts.advection && fr.primary() {
                            sh.qs.set(k, q_end);
                            sh.us
                                .set(k, advecting_velocity(q_end, sh.fa.get(k), sh.fw.get(k)));
                        }
                        if v == 0.0 {
                            continue;
                        }
                        for (s, sign) in [(f.from, -1.0), (f.to, 1.0)] {
                            match s {
                                Side::Cell(c) if mine(c) => {
                                    pending[c - base] += sign * v;
                                    let tc = tiers[c].load(Relaxed) as usize;
                                    if tc == m {
                                        pend_own[c - base] += sign * v;
                                    } else if !is_between[c - base] {
                                        is_between[c - base] = true;
                                        between.push(c);
                                    }
                                    if !dirty[c - base] {
                                        dirty[c - base] = true;
                                        changed[tc].push(c);
                                    }
                                }
                                Side::Cell(_) => {}
                                Side::Head(_) => {
                                    let into = -sign * v;
                                    if into > 0.0 {
                                        sh.inflow.set(k, sh.inflow.get(k) + into);
                                    } else {
                                        sh.outflow.set(k, sh.outflow.get(k) - into);
                                    }
                                }
                            }
                        }
                    }
                }
                for &c in &touched {
                    out[c - base] = 0.0;
                }
                std::mem::swap(&mut touched, &mut was_touched);
                // The cells whose own step ends now take their transfers and sources. Applied
                // at once instead, as each face stepped, a cell's level moved within its step:
                // a steady inflow left its cell's reported level low by about the source's
                // volume over half a step, and a tier boundary biased the levels beside it
                // (A1F-001: 3 cm at the inflow, 6 mm downstream; `docs/results/explicit-surface.md`).
                let ending = if step + 1 == cycle {
                    levels_n - 1
                } else {
                    ((step + 1).trailing_zeros() as usize).min(levels_n - 1)
                };
                end_steps(
                    ending,
                    delta,
                    &cells_by_tier,
                    &mut changed,
                    &mut pending,
                    &mut pend_own,
                    &mut dirty,
                );
                // A cell whose step goes on, beside a lower tier's faces, shows those faces
                // its level at the time of their next update: its own tier's transfers and its
                // source in proportion to the part of its step gone by, and the lower tier's
                // transfers so far. Held at its level from the start of its step, it answered
                // them late, and in deep, still water, where friction vanishes, that delay grew
                // cell-to-cell level noise (`docs/results/lts-levels-between-steps.md`). In a steady
                // state the level shown is the cell's own, so steady states are unchanged.
                if opts.interpolate_between {
                    for &c in &between {
                        let m = tiers[c].load(Relaxed) as usize;
                        if m <= ending {
                            continue; // its step ended: its level is its own
                        }
                        let span = 1usize << m;
                        #[allow(clippy::cast_precision_loss)]
                        let phi = ((step + 1) % span) as f64 / span as f64;
                        #[allow(clippy::cast_precision_loss)]
                        let dtm = delta * span as f64;
                        let own = pend_own[c - base] + sources.get(c) * dtm;
                        let low = pending[c - base] - pend_own[c - base];
                        let v = (vol.get(c) + phi * own + low).max(0.0);
                        eta.set(c, self.cells[c].level(v));
                    }
                }
                if ending + 1 >= levels_n {
                    for &c in &between {
                        is_between[c - base] = false;
                    }
                    between.clear();
                } else {
                    between.retain(|&c| {
                        let keep = (tiers[c].load(Relaxed) as usize) > ending;
                        if !keep {
                            is_between[c - base] = false;
                        }
                        keep
                    });
                }
                rep.base_steps += 1;
            }
            sh.barrier.wait();
            #[allow(clippy::cast_precision_loss)]
            {
                t += delta * cycle as f64;
            }
        }
        // The limiter's factors of the last step go back to one, for the next sync step.
        for &c in &was_touched {
            sh.factor.set(c, 1.0);
        }
        rep
    }
}

/// `⌊log₂ r⌋` for a finite `r`, and 0 below 2: the exponent of `r`'s binary form, exact
/// (a tier, Section 2 of `docs/design/explicit-surface.md`). The library `log2` costs far
/// more, and within an ulp below a power of two could round up to it.
fn floor_log2(r: f64) -> u32 {
    if r < 2.0 {
        0
    } else {
        // `r` is at least 2, so normal, with a biased exponent of at least 1024.
        #[allow(clippy::cast_possible_truncation)]
        let biased = (r.to_bits() >> 52) as u32 & 0x7ff;
        biased - 1023
    }
}

/// Floats that the blocks of [`ExplicitSurface::advance`] share, as relaxed atomics: each is
/// written by one block and read by others only across a [`SpinBarrier`].
#[derive(Debug)]
struct Floats(Vec<AtomicU64>);

impl Floats {
    fn filled(n: usize, v: f64) -> Self {
        Self((0..n).map(|_| AtomicU64::new(v.to_bits())).collect())
    }

    #[inline]
    fn get(&self, i: usize) -> f64 {
        f64::from_bits(self.0[i].load(Relaxed))
    }

    #[inline]
    fn set(&self, i: usize, v: f64) {
        self.0[i].store(v.to_bits(), Relaxed);
    }
}

impl From<&[f64]> for Floats {
    fn from(v: &[f64]) -> Self {
        Self(v.iter().map(|x| AtomicU64::new(x.to_bits())).collect())
    }
}

impl FromIterator<f64> for Floats {
    fn from_iter<I: IntoIterator<Item = f64>>(it: I) -> Self {
        Self(
            it.into_iter()
                .map(|x| AtomicU64::new(x.to_bits()))
                .collect(),
        )
    }
}

/// The lane-wise least of two words of sixteen four-bit lanes.
fn nibble_min(a: u64, b: u64) -> u64 {
    const LOW: u64 = 0x0F0F_0F0F_0F0F_0F0F;
    const HIGH: u64 = 0x8080_8080_8080_8080;
    // Even and odd lanes apart, each in an eight-bit lane with a spare top bit: `a - b` with
    // that bit set leaves it set where `a >= b`.
    let half = |x: u64, y: u64| {
        let ge = (((x | HIGH) - y) & HIGH) >> 7;
        let take_y = ge * 0xFF;
        (y & take_y) | (x & !take_y)
    };
    half(a & LOW, b & LOW) | (half((a >> 4) & LOW, (b >> 4) & LOW) << 4)
}

/// The state the blocks of one [`ExplicitSurface::advance`] share.
#[derive(Debug)]
struct Shared {
    eta: Floats,
    q: Floats,
    vol: Floats,
    /// Each cell's source over the call, m³/s.
    src: Floats,
    face_dt: Floats,
    cell_dt: Floats,
    tier: Vec<AtomicU32>,
    /// Per cell, its distance in rings (four bits per tier) to the nearest cell of each
    /// tier or lower, while tiers are assigned.
    reach: Vec<AtomicU64>,
    factor: Floats,
    unmet: Floats,
    /// Whether any cell has an unmet sink in this sync step.
    any_unmet: AtomicBool,
    inflow: Floats,
    outflow: Floats,
    /// Each face's fixed head, where it has one (`ExplicitSurface::heads`, for this call).
    head: Floats,
    /// Each face's flow and advecting velocity at the end of the last base step: what
    /// advection reads of a neighbour, so that it reads the same in every block.
    qs: Floats,
    us: Floats,
    /// The flow area and wet width of each face at its last update.
    fa: Floats,
    fw: Floats,
    dmin: Floats,
    barrier: SpinBarrier,
    /// The call the block threads are to run (`None`: end).
    job: Mutex<Option<Job>>,
    /// Calls posted so far.
    epoch: AtomicUsize,
    /// Block threads done with the current call.
    done: AtomicUsize,
    reports: Vec<Mutex<ExplicitReport>>,
}

impl Shared {
    /// Posts a call (or the end) to the block threads.
    fn post(&self, job: Option<Job>, threads: &[std::thread::JoinHandle<()>]) {
        *self
            .job
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = job;
        self.done.store(0, Relaxed);
        self.epoch.fetch_add(1, Release);
        for h in threads {
            h.thread().unpark();
        }
    }

    /// The next call posted after call `seen`, for a block thread: it spins for a while first,
    /// since calls come every sync step, then sleeps until woken.
    fn next_job(&self, seen: &mut usize) -> Option<Job> {
        let start = std::time::Instant::now();
        let mut spins = 0u32;
        loop {
            let e = self.epoch.load(Acquire);
            if e != *seen {
                *seen = e;
                return *self
                    .job
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
            }
            spins = spins.wrapping_add(1);
            if !spins.is_multiple_of(256) || start.elapsed() < SPIN_BEFORE_SLEEP {
                std::hint::spin_loop();
            } else {
                std::thread::park();
            }
        }
    }
}

/// The fewest cells a block takes.
const MIN_BLOCK_CELLS: usize = 1000;

/// How long a block thread waits for the next call before it sleeps.
const SPIN_BEFORE_SLEEP: std::time::Duration = std::time::Duration::from_millis(5);

/// One block of cells: its thread, its cells, and the faces that touch them.
struct Block<'a> {
    me: usize,
    cells: std::ops::Range<usize>,
    faces: &'a [FaceRef],
    /// The block's cells that share a face with another block's.
    edge: &'a [usize],
}

/// A face a block steps: its number, and where the block keeps its own copy of the face's
/// flow (`u32::MAX`: the block is the face's primary and steps the shared flow).
#[derive(Debug, Clone, Copy)]
struct FaceRef {
    k: u32,
    copy: u32,
}

impl FaceRef {
    #[inline]
    fn primary(self) -> bool {
        self.copy == u32::MAX
    }
}

/// A split of the surface into blocks, with the state they share and a thread for each block
/// but the first (which the caller's thread steps).
#[derive(Debug)]
struct Plan {
    threads: usize,
    bounds: Vec<usize>,
    faces_of: Arc<Vec<Vec<FaceRef>>>,
    edges: Arc<Vec<Vec<usize>>>,
    sh: Arc<Shared>,
    workers: Vec<std::thread::JoinHandle<()>>,
    /// Whether `sh` holds the state an earlier advance left (Section 2 of the design: what
    /// is kept between sync steps).
    primed: bool,
    /// Scratch: the cells whose level differs from the one the last advance left.
    moved: Vec<bool>,
    /// The faces with a fixed head on a side, in increasing order: the only ones whose
    /// boundary inflow and outflow can be other than zero.
    heads: Vec<usize>,
}

impl Plan {
    /// The split into `threads` blocks of contiguous cells. Each face belongs to the block of
    /// its first cell side (its primary), and is also stepped, on a private copy of its flow,
    /// by the block of its other side if that differs.
    fn new(geo: &Arc<Geo>, threads: usize) -> Self {
        let (nc, nf) = (geo.cells.len(), geo.faces.len());
        let bounds: Vec<usize> = (0..=threads).map(|i| i * nc / threads).collect();
        let block = |c: usize| bounds.partition_point(|&b| b <= c) - 1;
        let mut faces_of: Vec<Vec<FaceRef>> = vec![Vec::new(); threads];
        let mut copies = vec![0u32; threads];
        for (k, f) in geo.faces.iter().enumerate() {
            let sides: Vec<usize> = [f.from, f.to]
                .into_iter()
                .filter_map(|s| match s {
                    Side::Cell(c) => Some(block(c)),
                    Side::Head(_) => None,
                })
                .collect();
            #[allow(clippy::cast_possible_truncation)]
            let k32 = k as u32;
            if let Some(&p) = sides.first() {
                faces_of[p].push(FaceRef {
                    k: k32,
                    copy: u32::MAX,
                });
                if let Some(&o) = sides.get(1)
                    && o != p
                {
                    faces_of[o].push(FaceRef {
                        k: k32,
                        copy: copies[o],
                    });
                    copies[o] += 1;
                }
            }
        }
        let sh = Arc::new(Shared {
            eta: Floats::filled(nc, 0.0),
            q: Floats::filled(nf, 0.0),
            vol: Floats::filled(nc, 0.0),
            src: Floats::filled(nc, 0.0),
            face_dt: Floats::filled(nf, f64::INFINITY),
            cell_dt: Floats::filled(nc, 0.0),
            tier: (0..nc).map(|_| AtomicU32::new(0)).collect(),
            reach: (0..nc).map(|_| AtomicU64::new(0)).collect(),
            factor: Floats::filled(nc, 1.0),
            unmet: Floats::filled(nc, 0.0),
            any_unmet: AtomicBool::new(false),
            inflow: Floats::filled(nf, 0.0),
            head: geo
                .faces
                .iter()
                .map(|f| match (f.from, f.to) {
                    (Side::Head(h), _) | (_, Side::Head(h)) => h,
                    _ => f64::NAN,
                })
                .collect(),
            qs: Floats::filled(nf, 0.0),
            us: Floats::filled(nf, 0.0),
            fa: Floats::filled(nf, 0.0),
            fw: Floats::filled(nf, 0.0),
            outflow: Floats::filled(nf, 0.0),
            dmin: Floats::filled(threads, f64::INFINITY),
            barrier: SpinBarrier::new(threads),
            job: Mutex::new(None),
            epoch: AtomicUsize::new(0),
            done: AtomicUsize::new(0),
            reports: (0..threads)
                .map(|_| Mutex::new(ExplicitReport::default()))
                .collect(),
        });
        let faces_of = Arc::new(faces_of);
        let edges: Arc<Vec<Vec<usize>>> = Arc::new(
            (0..threads)
                .map(|b| {
                    (bounds[b]..bounds[b + 1])
                        .filter(|&c| {
                            geo.nbr[geo.adj_start[c]..geo.adj_start[c + 1]]
                                .iter()
                                .any(|&n| n != usize::MAX && block(n) != b)
                        })
                        .collect()
                })
                .collect(),
        );
        let workers = (1..threads)
            .map(|me| {
                let (geo, sh, faces_of, edges) = (
                    Arc::clone(geo),
                    Arc::clone(&sh),
                    Arc::clone(&faces_of),
                    Arc::clone(&edges),
                );
                let cells = bounds[me]..bounds[me + 1];
                std::thread::spawn(move || {
                    let mut seen = 0;
                    while let Some(job) = sh.next_job(&mut seen) {
                        let b = Block {
                            me,
                            cells: cells.clone(),
                            faces: &faces_of[me],
                            edge: &edges[me],
                        };
                        let r = geo.block(&sh, &b, &job);
                        *sh.reports[me]
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner) = r;
                        sh.done.fetch_add(1, AcqRel);
                    }
                })
            })
            .collect();
        Self {
            threads,
            bounds,
            faces_of,
            edges,
            sh,
            workers,
            primed: false,
            moved: vec![false; nc],
            heads: geo
                .faces
                .iter()
                .enumerate()
                .filter(|(_, f)| matches!(f.from, Side::Head(_)) || matches!(f.to, Side::Head(_)))
                .map(|(k, _)| k)
                .collect(),
        }
    }
}

impl Drop for Plan {
    fn drop(&mut self) {
        // No job (`None`) ends the threads.
        self.sh.post(None, &self.workers);
        for h in self.workers.drain(..) {
            let _ = h.join();
        }
    }
}

/// One call of [`ExplicitSurface::advance`], as the block threads receive it.
#[derive(Debug, Clone, Copy)]
struct Job {
    dt: f64,
    g: f64,
    opts: ExplicitOptions,
}

/// A barrier that spins: the blocks meet twice per base step, too often to sleep. Its
/// acquire and release order the relaxed accesses of [`Floats`] between phases.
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
        if self.n == 1 {
            return;
        }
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

/// The velocity a face carries into its neighbours' advection: its flow over its area, or
/// zero on a dry face or a film (spec 4.3, `SD_FILM_DEPTH`).
fn advecting_velocity(q: f64, area: f64, width: f64) -> f64 {
    if area > 0.0 && width > 0.0 && area / width >= SD_FILM_DEPTH {
        q / area
    } else {
        0.0
    }
}

/// `x^(1/3)` for a positive normal `x`, to within a unit or two in the last place: a
/// bit-level first guess (within 4 %) and three Halley steps, each cubing the relative error.
/// Plain IEEE arithmetic, so the same on every platform; the library's `cbrt` was an eighth of
/// the surface's work.
#[inline]
fn cbrt_pos(x: f64) -> f64 {
    let mut y = f64::from_bits(x.to_bits() / 3 + (0x2A9F_7893_u64 << 32));
    for _ in 0..3 {
        let y3 = y * y * y;
        y *= (y3 + 2.0 * x) / (2.0 * y3 + x);
    }
    y
}

/// The side a transfer of volume `v` (positive from `from` to `to`) leaves.
fn upwind(f: &EFace, v: f64) -> Side {
    if v >= 0.0 { f.from } else { f.to }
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
                beyond_speed: [None, None],
                side: [None, None],
                corner: [[None, None], [None, None]],
            }],
            ..Network::default()
        }
    }

    #[test]
    fn nibble_min_is_the_least_of_each_lane() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        for _ in 0..2000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let y = x.rotate_left(29) ^ 0x5555_AAAA_0F0F_F0F0;
            let want = (0..16).fold(0u64, |acc, j| {
                acc | (((x >> (4 * j)) & 15).min((y >> (4 * j)) & 15) << (4 * j))
            });
            assert_eq!(nibble_min(x, y), want);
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
                let r = s.advance(
                    &mut eta,
                    &mut q,
                    &[0.0, 0.0],
                    1.0,
                    9.81,
                    &opts,
                    &mut [],
                    &[],
                );
                assert_eq!(r.unmet_sinks, 0.0);
            }
            assert!((eta[0] + eta[1] - 1.0).abs() < 1e-12, "{eta:?}");
            assert!(
                (eta[0] - 0.5).abs() < 1e-3 && (eta[1] - 0.5).abs() < 1e-3,
                "{eta:?}"
            );
        }
    }

    /// A 64 × 64 grid of 1 m² cells on a slope, a mound of water in one corner.
    fn grid() -> Network {
        let n = 64;
        let cell = |z: f64| VolumeFn::Pixels(Pixels::new(&[(z, 1.0)]));
        let mut volumes = Vec::new();
        for j in 0..n {
            for i in 0..n {
                #[allow(clippy::cast_precision_loss)]
                volumes.push(cell(0.01 * (i + j) as f64));
            }
        }
        let face = |a: usize, b: usize, z: f64| Face {
            from: End::Volume(a),
            to: End::Volume(b),
            length: 1.0,
            n: 0.03,
            section: Pixels::new(&[(z, 1.0)]),
            prev: None,
            next: None,
            beyond: [None, None],
            beyond_speed: [None, None],
            side: [None, None],
            corner: [[None, None], [None, None]],
        };
        let mut faces = Vec::new();
        for j in 0..n {
            for i in 0..n {
                #[allow(clippy::cast_precision_loss)]
                let z = 0.01 * (i + j + 1) as f64;
                if i + 1 < n {
                    faces.push(face(j * n + i, j * n + i + 1, z));
                }
                if j + 1 < n {
                    faces.push(face(j * n + i, (j + 1) * n + i, z));
                }
            }
        }
        Network {
            volumes,
            faces,
            ..Network::default()
        }
    }

    #[test]
    fn threads_do_not_change_the_result() {
        let net = grid();
        let s = ExplicitSurface::new(&net, 0, &[]).unwrap();
        let start: Vec<f64> = (0..64 * 64)
            .map(|c| {
                let (i, j) = (c % 64, c / 64);
                #[allow(clippy::cast_precision_loss)]
                let z = 0.01 * (i + j) as f64;
                if i < 16 && j < 16 { z + 0.5 } else { z }
            })
            .collect();
        let mut rain = vec![0.0; 64 * 64];
        rain[64 * 40 + 40] = 0.2;
        rain[64 * 10 + 50] = -0.05;
        let run = |threads: usize| {
            let opts = ExplicitOptions {
                threads,
                ..ExplicitOptions::default()
            };
            let (mut eta, mut q) = (start.clone(), vec![0.0; net.faces.len()]);
            let mut reps = Vec::new();
            for _ in 0..30 {
                reps.push(s.advance(&mut eta, &mut q, &rain, 2.0, 9.81, &opts, &mut [], &[]));
            }
            (eta, q, reps)
        };
        let one = run(1);
        assert!(one.2.iter().map(|r| r.face_updates).sum::<usize>() > 0);
        for threads in [2, 3, 4] {
            let other = run(threads);
            assert!(
                one.0
                    .iter()
                    .zip(&other.0)
                    .all(|(a, b)| a.to_bits() == b.to_bits()),
                "levels differ at {threads} threads"
            );
            assert!(
                one.1
                    .iter()
                    .zip(&other.1)
                    .all(|(a, b)| a.to_bits() == b.to_bits()),
                "flows differ at {threads} threads"
            );
            assert_eq!(one.2, other.2, "reports differ at {threads} threads");
        }
    }

    #[test]
    fn floor_log2_is_exact() {
        for k in 1..60_u32 {
            let p = 2.0_f64.powi(i32::try_from(k).unwrap());
            assert_eq!(floor_log2(p), k);
            assert_eq!(floor_log2(p * (1.0 + f64::EPSILON)), k);
            assert_eq!(floor_log2(p * (1.0 - f64::EPSILON / 2.0)), k - 1);
        }
        assert_eq!(floor_log2(0.0), 0);
        assert_eq!(floor_log2(1.999), 0);
        assert_eq!(floor_log2(3.0), 1);
    }

    #[test]
    fn cbrt_pos_matches_the_library() {
        let mut x = 1e-300_f64;
        let mut worst = 0.0_f64;
        while x < 1e300 {
            for k in 0..17 {
                let v = x * (1.0 + f64::from(k) / 17.0);
                let (a, b) = (cbrt_pos(v), v.cbrt());
                worst = worst.max(((a - b) / b).abs());
            }
            x *= 1.37;
        }
        assert!(worst <= 4.0 * f64::EPSILON, "{worst:e}");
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
            &mut [],
            &[],
        );
        assert!(eta[0] >= 0.0 && eta[1] >= 0.0);
        assert!((r.unmet_sinks - (1.0 - 1e-4)).abs() < 1e-6, "{r:?}");
    }

    /// A held cell's level goes back at the end; the water its face brings or takes, and its
    /// own source, are counted in `held_net`, exactly what the free cell lost or gained, and
    /// it gives no more than it holds. The extra source moves it within the step but is not
    /// counted.
    #[test]
    fn a_held_cell_keeps_its_level_and_counts_its_water() {
        let net = pair(0.03);
        let s = ExplicitSurface::new(&net, 0, &[])
            .unwrap()
            .with_held(&[false, true]);
        let (mut eta, mut q) = (vec![0.5, 0.1], vec![0.0]);
        let mut held = vec![0.0; 2];
        let opts = ExplicitOptions::default();
        let r = s.advance(
            &mut eta,
            &mut q,
            &[0.0, 0.01],
            1.0,
            9.81,
            &opts,
            &mut held,
            &[],
        );
        assert_eq!(eta[1], 0.1);
        // (Within the step the held cell fills, and the flow turns back.)
        assert!(eta[0] < 0.5 && q[0] != 0.0, "{eta:?} {q:?}");
        let lost = 0.5 - eta[0];
        assert!((held[1] - (lost + 0.01)).abs() < 1e-12, "{held:?} {lost}");
        assert_eq!(held[0], 0.0);
        assert_eq!(r.unmet_sinks, 0.0);
        // Next step from the same held level: the cell's volume went back to its level's.
        let r2 = s.advance(
            &mut eta,
            &mut q,
            &[0.0, 0.0],
            1.0,
            9.81,
            &opts,
            &mut held,
            &[],
        );
        assert_eq!(eta[1], 0.1);
        assert!(held[1] > 0.0 && r2.unmet_sinks == 0.0);
        // A held cell that drains into a dry one gives at most what it holds.
        let (mut eta, mut q) = (vec![0.0, 0.002], vec![0.0]);
        let s = ExplicitSurface::new(&net, 0, &[])
            .unwrap()
            .with_held(&[false, true]);
        for _ in 0..50 {
            s.advance(
                &mut eta,
                &mut q,
                &[0.0, 0.0],
                1.0,
                9.81,
                &opts,
                &mut held,
                &[],
            );
            assert!(held[1] >= -0.002 - 1e-15, "{held:?}");
            assert!((eta[0] + held[1]).abs() < 1e-15, "{eta:?} {held:?}");
            eta[0] = 0.0;
        }
        // An extra source draws the held cell down within the step: the free cell beside it,
        // level with it at the start, drains into it; only that water is counted.
        let s = ExplicitSurface::new(&net, 0, &[])
            .unwrap()
            .with_held(&[false, true]);
        let (mut eta, mut q) = (vec![0.1, 0.1], vec![0.0]);
        let r = s.advance(
            &mut eta,
            &mut q,
            &[0.0, 0.0],
            1.0,
            9.81,
            &opts,
            &mut held,
            &[0.0, -0.05],
        );
        assert_eq!(eta[1], 0.1);
        assert!(eta[0] < 0.1 && q[0] > 0.0, "{eta:?} {q:?}");
        assert!((held[1] - (0.1 - eta[0])).abs() < 1e-12, "{held:?} {eta:?}");
        assert_eq!(r.unmet_sinks, 0.0);
    }
}

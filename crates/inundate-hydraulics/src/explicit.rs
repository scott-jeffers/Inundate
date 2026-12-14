//! An explicit 2D surface with local time steps (design `docs/design/explicit-surface.md`,
//! spec 4.5): local inertial faces (Bates et al. 2010) on the subgrid faces of spec 3.2,
//! cells in power-of-two time-step tiers (Sanders 2008), every face transfer moving the same
//! volume out of one cell and into the other.
//!
//! A prototype, off by default: the implicit surface of [`crate::step`] is the engine's own.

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
    adj: Vec<usize>,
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
        let mut adj = vec![0; adj_start[cells.len()]];
        for (k, f) in faces.iter().enumerate() {
            for s in [f.from, f.to] {
                if let Side::Cell(c) = s {
                    adj[fill[c]] = k;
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
    #[allow(clippy::too_many_lines)]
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
        let eta = &mut eta[self.first..self.first + nc];
        let q = &mut q[self.first_link..self.first_link + self.faces.len()];
        let mut vol: Vec<f64> = (0..nc).map(|c| self.cells[c].volume(eta[c])).collect();
        let mut rep = ExplicitReport {
            min_base_dt: f64::INFINITY,
            ..ExplicitReport::default()
        };
        let levels = opts.levels.clamp(1, 16);
        let cycle = 1usize << (levels - 1);
        let mut face_dt = vec![f64::INFINITY; self.faces.len()];
        let mut cell_dt = vec![0.0; nc];
        let mut tier = vec![0u32; nc];
        let mut by_tier: Vec<Vec<usize>> = vec![Vec::new(); levels as usize];
        let mut cells_by_tier: Vec<Vec<usize>> = vec![Vec::new(); levels as usize];
        let mut out = vec![0.0; nc];
        let mut factor = vec![1.0; nc];
        let mut dirty = vec![false; nc];
        let (mut touched, mut changed) = (Vec::new(), Vec::new());
        let mut t = 0.0;
        while t < dt * (1.0 - 1e-12) {
            // Face limits: from the current state in the first cycle, and for faces that were
            // dry; otherwise each face's limit from its last update.
            for (k, f) in self.faces.iter().enumerate() {
                if t > 0.0 && face_dt[k].is_finite() {
                    continue;
                }
                let (a, w) = self.face_geometry(f, eta);
                face_dt[k] = if a > 0.0 && w > 0.0 {
                    let h = a / w;
                    opts.cfl * f.length / ((g * h).sqrt() + (q[k] / a).abs())
                } else {
                    // A dry face may wet before its next update: by the water of a cell beside
                    // it, or the rain on one over the rest of the sync step. Its limit is taken
                    // at the deepest either could bring.
                    let mut h = 0.0_f64;
                    for s in [f.from, f.to] {
                        if let Side::Cell(c) = s {
                            let cell = &self.cells[c];
                            let rain = sources[c].max(0.0) * (dt - t) / cell.area();
                            h = h.max((eta[c] - cell.bottom()).max(0.0) + rain);
                        }
                    }
                    if h > 0.0 {
                        opts.cfl * f.length / (g * h).sqrt()
                    } else {
                        f64::INFINITY
                    }
                };
            }
            for c in 0..nc {
                cell_dt[c] = self.adj[self.adj_start[c]..self.adj_start[c + 1]]
                    .iter()
                    .map(|&k| face_dt[k])
                    .fold(f64::INFINITY, f64::min);
            }
            let dmin = cell_dt.iter().copied().fold(f64::INFINITY, f64::min);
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
            // Tiers: the highest each cell's limit allows, then no more than one above any
            // neighbour's.
            for c in 0..nc {
                let r = cell_dt[c] / delta;
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let m = if r.is_finite() {
                    (r.log2().floor().max(0.0) as u32).min(levels - 1)
                } else {
                    levels - 1
                };
                tier[c] = m;
            }
            for _ in 1..levels {
                let mut changed = false;
                for f in &self.faces {
                    if let (Side::Cell(a), Side::Cell(b)) = (f.from, f.to) {
                        if tier[a] > tier[b] + 1 {
                            tier[a] = tier[b] + 1;
                            changed = true;
                        } else if tier[b] > tier[a] + 1 {
                            tier[b] = tier[a] + 1;
                            changed = true;
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
            for v in &mut by_tier {
                v.clear();
            }
            for v in &mut cells_by_tier {
                v.clear();
            }
            for (k, f) in self.faces.iter().enumerate() {
                let m = match (f.from, f.to) {
                    (Side::Cell(a), Side::Cell(b)) => tier[a].min(tier[b]),
                    (Side::Cell(a), Side::Head(_)) | (Side::Head(_), Side::Cell(a)) => tier[a],
                    (Side::Head(_), Side::Head(_)) => continue,
                };
                by_tier[m as usize].push(k);
            }
            for c in 0..nc {
                if sources[c] != 0.0 {
                    cells_by_tier[tier[c] as usize].push(c);
                }
            }
            for step in 0..cycle {
                // Tiers 0 to `due` step now.
                let due = if step == 0 {
                    levels as usize - 1
                } else {
                    (step.trailing_zeros() as usize).min(levels as usize - 1)
                };
                // Sources over each cell's own step.
                for m in 0..=due {
                    #[allow(clippy::cast_precision_loss)]
                    let dtm = delta * (1u64 << m) as f64;
                    for &c in &cells_by_tier[m] {
                        let add = sources[c] * dtm;
                        if vol[c] + add < 0.0 {
                            rep.unmet_sinks += -(vol[c] + add);
                            vol[c] = 0.0;
                        } else {
                            vol[c] += add;
                        }
                        eta[c] = self.cells[c].level(vol[c]);
                    }
                }
                // New flows of the faces due, from the current levels, and each cell's
                // outflow over them.
                for m in 0..=due {
                    #[allow(clippy::cast_precision_loss)]
                    let dtm = delta * (1u64 << m) as f64;
                    for &k in &by_tier[m] {
                        let f = &self.faces[k];
                        let (a, w) = self.face_geometry(f, eta);
                        if a > 0.0 && w > 0.0 {
                            let r = a / w;
                            let grad = (level(f.to, eta) - level(f.from, eta)) / f.length;
                            // Friction implicit in the new flow's magnitude, `Q + c Q |Q| = P`
                            // with `P` the flow after inertia and gravity, solved exactly. It
                            // holds a face at its friction balance at any step, and it acts on
                            // the first step of a face that starts from rest, where friction
                            // lagged from `|Q^k| = 0` is none at all.
                            let c = g * dtm * f.n2 / (a * r * r.cbrt());
                            let p = q[k] - g * a * dtm * grad;
                            q[k] = 2.0 * p / (1.0 + (1.0 + 4.0 * c * p.abs()).sqrt());
                            face_dt[k] = opts.cfl * f.length / ((g * r).sqrt() + (q[k] / a).abs());
                            if face_dt[k] < dtm {
                                rep.over_limit += 1;
                            }
                        } else {
                            q[k] = 0.0;
                            face_dt[k] = f64::INFINITY;
                        }
                        let v = q[k] * dtm;
                        if let Side::Cell(c) = upwind(f, v) {
                            if out[c] == 0.0 {
                                touched.push(c);
                            }
                            out[c] += v.abs();
                        }
                    }
                    rep.face_updates += by_tier[m].len();
                }
                // Limiter: no cell gives more than it holds.
                for &c in &touched {
                    factor[c] = if out[c] > vol[c] {
                        vol[c] / out[c]
                    } else {
                        1.0
                    };
                }
                // Transfers.
                for m in 0..=due {
                    #[allow(clippy::cast_precision_loss)]
                    let dtm = delta * (1u64 << m) as f64;
                    for &k in &by_tier[m] {
                        let f = &self.faces[k];
                        let mut v = q[k] * dtm;
                        if v == 0.0 {
                            continue;
                        }
                        if let Side::Cell(c) = upwind(f, v)
                            && factor[c] < 1.0
                        {
                            q[k] *= factor[c];
                            v *= factor[c];
                            rep.limited += 1;
                        }
                        for (s, sign) in [(f.from, -1.0), (f.to, 1.0)] {
                            match s {
                                Side::Cell(c) => {
                                    vol[c] = (vol[c] + sign * v).max(0.0);
                                    if !dirty[c] {
                                        dirty[c] = true;
                                        changed.push(c);
                                    }
                                }
                                Side::Head(_) => {
                                    let into = -sign * v;
                                    if into > 0.0 {
                                        rep.boundary_inflow += into;
                                    } else {
                                        rep.boundary_outflow -= into;
                                    }
                                }
                            }
                        }
                    }
                }
                for &c in &touched {
                    factor[c] = 1.0;
                    out[c] = 0.0;
                }
                touched.clear();
                for &c in &changed {
                    eta[c] = self.cells[c].level(vol[c]);
                    dirty[c] = false;
                }
                changed.clear();
                rep.base_steps += 1;
            }
            #[allow(clippy::cast_precision_loss)]
            {
                t += delta * cycle as f64;
            }
        }
        rep
    }

    /// A face's flow area and wet width at the higher of its two levels (spec 3.2).
    fn face_geometry(&self, f: &EFace, eta: &[f64]) -> (f64, f64) {
        let top = level(f.from, eta).max(level(f.to, eta));
        f.section.volume_slope(top)
    }
}

fn level(s: Side, eta: &[f64]) -> f64 {
    match s {
        Side::Cell(c) => eta[c],
        Side::Head(h) => h,
    }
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

//! 2D meshes with subgrid terrain (design spec Section 3.2).
//!
//! Stage 2a provides a Cartesian grid. Each square cell of side `dx` holds `sub × sub` square
//! pixels whose bed levels are sampled from a bed function at the pixel centres; the cell's
//! volume function is `Σ a_p max(0, η − z_p)`. Each face between neighbouring cells holds
//! `sub` pixel segments of width `dx / sub`; a segment's level is the higher of the two pixels
//! that meet across it, so a ridge narrower than a cell still blocks flow. The domain edge is a
//! wall (no faces).

#![forbid(unsafe_code)]

use inundate_geom::{Pixels, VolumeFn};
use inundate_hydraulics::step::{End, Face, Network};

/// A Cartesian grid of `nx × ny` square cells of side `dx`, lower-left corner `(x0, y0)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grid {
    /// x of the left edge, m.
    pub x0: f64,
    /// y of the bottom edge, m.
    pub y0: f64,
    /// Cell side, m.
    pub dx: f64,
    /// Cells along x.
    pub nx: usize,
    /// Cells along y.
    pub ny: usize,
    /// Pixels per cell side (the subgrid resolution).
    pub sub: usize,
}

impl Grid {
    /// Index of cell `(i, j)`, `i` along x.
    #[must_use]
    pub fn cell(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }

    /// Centre of cell `(i, j)`.
    #[must_use]
    pub fn centre(&self, i: usize, j: usize) -> (f64, f64) {
        #[allow(clippy::cast_precision_loss)]
        (
            self.x0 + (i as f64 + 0.5) * self.dx,
            self.y0 + (j as f64 + 0.5) * self.dx,
        )
    }

    /// Number of cells.
    #[must_use]
    pub fn cells(&self) -> usize {
        self.nx * self.ny
    }

    /// Centre of pixel `(p, q)` of cell `(i, j)`.
    fn pixel_centre(&self, i: usize, j: usize, p: usize, q: usize) -> (f64, f64) {
        #[allow(clippy::cast_precision_loss)]
        let s = self.dx / self.sub as f64;
        #[allow(clippy::cast_precision_loss)]
        (
            self.x0 + i as f64 * self.dx + (p as f64 + 0.5) * s,
            self.y0 + j as f64 * self.dx + (q as f64 + 0.5) * s,
        )
    }
}

/// Builds the cells and faces of `grid` over the bed `bed(x, y)` with Manning's `n`.
///
/// # Panics
///
/// If the grid is empty, `dx` is not positive, `sub` is zero, or the bed is not finite.
#[must_use]
pub fn build(grid: &Grid, bed: impl Fn(f64, f64) -> f64, n: f64) -> Network {
    build_with_n(grid, bed, |_, _| n)
}

/// As [`build`], with Manning's n per cell, `n_cell(i, j)`: each face takes the mean of its
/// two cells' values (spec 7).
///
/// # Panics
///
/// As [`build`].
#[must_use]
pub fn build_with_n(
    grid: &Grid,
    bed: impl Fn(f64, f64) -> f64,
    n_cell: impl Fn(usize, usize) -> f64,
) -> Network {
    assert!(
        grid.nx > 0 && grid.ny > 0 && grid.dx > 0.0 && grid.sub > 0,
        "empty grid"
    );
    let m = grid.sub;
    #[allow(clippy::cast_precision_loss)]
    let s = grid.dx / m as f64;
    // Pixel beds, per cell, row-major within the cell: z[cell][q * m + p].
    let mut z = vec![vec![0.0; m * m]; grid.cells()];
    for j in 0..grid.ny {
        for i in 0..grid.nx {
            for q in 0..m {
                for p in 0..m {
                    let (x, y) = grid.pixel_centre(i, j, p, q);
                    let b = bed(x, y);
                    assert!(b.is_finite(), "bed not finite at ({x}, {y})");
                    z[grid.cell(i, j)][q * m + p] = b;
                }
            }
        }
    }
    let volumes = z
        .iter()
        .map(|cz| {
            VolumeFn::Pixels(Pixels::new(
                &cz.iter().map(|&b| (b, s * s)).collect::<Vec<_>>(),
            ))
        })
        .collect();
    // Faces: x-faces first (index xf(i, j) for the face east of cell (i, j)), then y-faces
    // (yf(i, j) for the face north of cell (i, j)), so each face can name its neighbours on
    // the same axis for advection.
    let nxf = (grid.nx - 1) * grid.ny;
    let xf = |i: usize, j: usize| j * (grid.nx - 1) + i;
    let yf = |i: usize, j: usize| nxf + j * grid.nx + i;
    let mut faces = Vec::new();
    for j in 0..grid.ny {
        for i in 0..grid.nx - 1 {
            let (c, e) = (grid.cell(i, j), grid.cell(i + 1, j));
            let n = 0.5 * (n_cell(i, j) + n_cell(i + 1, j));
            // Pixels of the right column of c and the left column of e, row by row.
            let seg: Vec<(f64, f64)> = (0..m)
                .map(|q| (z[c][q * m + m - 1].max(z[e][q * m]), s))
                .collect();
            faces.push(Face {
                from: End::Volume(c),
                to: End::Volume(e),
                length: grid.dx,
                n,
                section: Pixels::new(&seg),
                prev: (i > 0).then(|| xf(i - 1, j)),
                next: (i + 2 < grid.nx).then(|| xf(i + 1, j)),
                beyond: [None, None],
                beyond_speed: [None, None],
                // Transverse (y) neighbours, for the cross terms: positive northwards.
                side: [
                    (j > 0).then(|| xf(i, j - 1)),
                    (j + 1 < grid.ny).then(|| xf(i, j + 1)),
                ],
                corner: [
                    if j > 0 {
                        [Some(yf(i, j - 1)), Some(yf(i + 1, j - 1))]
                    } else {
                        [None, None]
                    },
                    if j + 1 < grid.ny {
                        [Some(yf(i, j)), Some(yf(i + 1, j))]
                    } else {
                        [None, None]
                    },
                ],
            });
        }
    }
    for j in 0..grid.ny - 1 {
        for i in 0..grid.nx {
            let (c, e) = (grid.cell(i, j), grid.cell(i, j + 1));
            let n = 0.5 * (n_cell(i, j) + n_cell(i, j + 1));
            let seg: Vec<(f64, f64)> = (0..m)
                .map(|p| (z[c][(m - 1) * m + p].max(z[e][p]), s))
                .collect();
            faces.push(Face {
                from: End::Volume(c),
                to: End::Volume(e),
                length: grid.dx,
                n,
                section: Pixels::new(&seg),
                prev: (j > 0).then(|| yf(i, j - 1)),
                next: (j + 2 < grid.ny).then(|| yf(i, j + 1)),
                beyond: [None, None],
                beyond_speed: [None, None],
                // Transverse (x) neighbours, for the cross terms: positive eastwards.
                side: [
                    (i > 0).then(|| yf(i - 1, j)),
                    (i + 1 < grid.nx).then(|| yf(i + 1, j)),
                ],
                corner: [
                    if i > 0 {
                        [Some(xf(i - 1, j)), Some(xf(i - 1, j + 1))]
                    } else {
                        [None, None]
                    },
                    if i + 1 < grid.nx {
                        [Some(xf(i, j)), Some(xf(i, j + 1))]
                    } else {
                        [None, None]
                    },
                ],
            });
        }
    }
    debug_assert!(
        faces.iter().all(|f| {
            f.prev.is_none_or(|p| faces[p].to == f.from)
                && f.next.is_none_or(|q| faces[q].from == f.to)
        }),
        "face neighbours must share cells"
    );
    debug_assert!(
        faces.iter().all(|f| {
            // A low corner face runs into this face's cell, a high one out of it.
            let ends = [f.from, f.to];
            (0..2).all(|e| {
                f.corner[0][e].is_none_or(|c| faces[c].to == ends[e])
                    && f.corner[1][e].is_none_or(|c| faces[c].from == ends[e])
            })
        }),
        "corner faces must bound the face's cells"
    );
    Network {
        volumes,
        faces,
        ..Network::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_and_flat_bed() {
        let g = Grid {
            x0: 0.0,
            y0: 0.0,
            dx: 2.0,
            nx: 3,
            ny: 2,
            sub: 4,
        };
        let net = build(&g, |_, _| 1.0, 0.0);
        assert_eq!(net.volumes.len(), 6);
        assert_eq!(net.faces.len(), 2 * 2 + 3); // 2 per row along x, 3 along y
        for (k, f) in net.faces.iter().enumerate() {
            if let Some(p) = f.prev {
                assert_eq!(net.faces[p].to, f.from, "face {k}");
            }
            if let Some(q) = f.next {
                assert_eq!(net.faces[q].from, f.to, "face {k}");
            }
        }
        assert!((net.volumes[0].volume(2.0) - 4.0).abs() < 1e-12); // 1 m deep over 4 m²
        assert!((net.faces[0].section.volume(2.0) - 2.0).abs() < 1e-12); // 1 m over 2 m
    }

    #[test]
    fn a_thin_ridge_blocks_the_face() {
        // A ridge along x = 1 (the face between the two cells), one pixel wide on each side.
        let g = Grid {
            x0: 0.0,
            y0: 0.0,
            dx: 1.0,
            nx: 2,
            ny: 1,
            sub: 8,
        };
        let net = build(
            &g,
            |x, _| {
                if (x - 1.0).abs() < 1.0 / 8.0 {
                    5.0
                } else {
                    0.0
                }
            },
            0.0,
        );
        assert_eq!(net.faces[0].section.volume(4.0), 0.0);
        assert!(net.volumes[0].volume(1.0) > 0.0);
    }
}

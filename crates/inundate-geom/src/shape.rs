//! EPA SWMM 5 cross-section shapes other than the circle and the trapezoid (design spec 3.3).
//!
//! Each shape is defined, as in EPA SWMM 5.2.4 (`xsect.c`, public domain), by its flow area,
//! hydraulic radius and top width against depth:
//! - **Closed-form shapes** (rectangular-triangular, rectangular-round, modified basket-handle,
//!   filled circular, parabolic, power-law) use exact geometry: the same areas as EPA SWMM,
//!   exact circular segments where EPA SWMM interpolates its circle tables, exact wetted
//!   perimeters, and the lid counted only when full, as for Inundate's closed rectangle.
//! - **Tabulated shapes** (egg, horseshoe, gothic, catenary, semi-elliptical, basket-handle,
//!   semi-circular, horizontal and vertical ellipse, arch) have no closed form: they *are* EPA
//!   SWMM's tables (`xsect.dat`), interpolated exactly as EPA SWMM's `lookup` and `invLookup`
//!   do, so their areas and hydraulic radii are EPA SWMM's own.
//!
//! Two widths are kept apart. [`Shape::width`] is the exact derivative of the area,
//! `dA/dh` (a right derivative), so a conduit's volume `L A(h)` and its surface area agree:
//! the volume function uses it. [`Shape::top_width`] is the free-surface width for the Froude
//! number and critical depth: for the tabulated shapes EPA SWMM's own width tables, which are
//! pointwise values where `dA/dh` of a 26- or 51-entry area table is only a mean over each
//! interval; for the others the same as `width`.
//!
//! Depths are split into **pieces** on which the width is monotone (and smooth), the knots of
//! [`ShapedVolume`]'s convex split.

use std::sync::{Arc, OnceLock};

use crate::swmm_tables as t;
use crate::{VolumeFn, circle_area, circle_perimeter};

/// The kind of a [`Shape`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShapeKind {
    /// `RECT_TRIANGULAR`: a rectangle over a triangular bottom.
    RectTriangular,
    /// `RECT_ROUND`: a rectangle over a circular-arc bottom.
    RectRound,
    /// `MODBASKETHANDLE`: a rectangle under a circular-arc top.
    ModBasket,
    /// `FILLED_CIRCULAR`: a circle with its bottom filled with sediment.
    FilledCircular,
    /// `PARABOLIC`: an open parabolic channel.
    Parabolic,
    /// `POWER`: an open channel whose width grows as a power of depth.
    Power,
    /// `EGG` (tabulated).
    Egg,
    /// `HORSESHOE` (tabulated).
    Horseshoe,
    /// `GOTHIC` (tabulated).
    Gothic,
    /// `CATENARY` (tabulated).
    Catenary,
    /// `SEMIELLIPTICAL` (tabulated).
    SemiElliptical,
    /// `BASKETHANDLE` (tabulated).
    BasketHandle,
    /// `SEMICIRCULAR` (tabulated).
    SemiCircular,
    /// `HORIZ_ELLIPSE` (tabulated).
    HorizEllipse,
    /// `VERT_ELLIPSE` (tabulated).
    VertEllipse,
    /// `ARCH` (tabulated).
    Arch,
    /// `CUSTOM`: a closed shape whose width is a polyline in depth, from a `SHAPE` curve.
    Custom,
    /// `IRREGULAR`: an open natural channel from a `[TRANSECTS]` station-elevation profile.
    Irregular,
}

/// How a tabulated shape's area and hydraulic radius are read from EPA SWMM's tables.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Table {
    /// `A/A_full` and `R/R_full` against `h/h_full` (`xsect.c`, `lookup`).
    Direct {
        a: &'static [f64],
        r: &'static [f64],
    },
    /// `h/h_full` against `A/A_full` (`invLookup`), and the section factor `S/S_full`
    /// against `A/A_full`, with `R = (S/A)^(3/2)` (`xsect_getRofA`).
    Inverse {
        y: &'static [f64],
        s: &'static [f64],
    },
}

const FT: f64 = 0.3048;

/// A cross-section shape (see the module docs). Dimensions are in metres.
#[derive(Debug, Clone, PartialEq)]
pub struct Shape {
    kind: ShapeKind,
    /// Full depth.
    y_full: f64,
    /// Top width (open shapes), the rectangle's width, or the widest width (tabulated).
    w: f64,
    /// Full area.
    a_full: f64,
    /// Full hydraulic radius (tabulated shapes).
    r_full: f64,
    /// Bottom part's depth: triangle (`RectTriangular`), arc (`RectRound`), top arc
    /// (`ModBasket`), sediment (`FilledCircular`).
    y_bot: f64,
    /// Arc radius (`RectRound`, `ModBasket`), diameter (`FilledCircular`), width exponent
    /// (`Power`), half-width coefficient (`Parabolic`), side slope (`RectTriangular`).
    aux: f64,
    /// `Custom` only: the width polyline (see [`CustomCurve`]).
    curve: Option<Arc<CustomCurve>>,
    /// `Irregular` only: the transect (see [`TransectCurve`]).
    transect: Option<Arc<TransectCurve>>,
    /// [`Shape::section_factor_peak`], found on first use.
    factor_peak: PeakCache,
}

/// A computed-once value that depends only on the rest of the shape, so it takes no part in
/// equality: two shapes are equal whether or not either has computed it.
#[derive(Debug, Clone, Default)]
struct PeakCache(OnceLock<f64>);

impl PartialEq for PeakCache {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// A `CUSTOM` shape's width polyline in metres, as pieces between its distinct depths
/// (`knots`): on piece `k` the width runs linearly from `w_lo[k]` at `knots[k]` to `w_hi[k]`
/// at `knots[k + 1]`. Where `w_hi[k − 1] ≠ w_lo[k]` the curve has a ledge (a jump in width)
/// at `knots[k]`. `area` and `perim` are the exact flow area and wetted perimeter (sides and
/// bottom, ledges below the knot, no lid) at each knot.
#[derive(Debug, Clone, PartialEq)]
pub struct CustomCurve {
    knots: Vec<f64>,
    w_lo: Vec<f64>,
    w_hi: Vec<f64>,
    area: Vec<f64>,
    perim: Vec<f64>,
}

impl CustomCurve {
    /// The piece holding `h` in `[0, full)`.
    fn piece(&self, h: f64) -> usize {
        self.knots
            .partition_point(|&v| v <= h)
            .saturating_sub(1)
            .min(self.knots.len() - 2)
    }

    /// Width on piece `k` at `h` (the piece's own line, so a knot gives the limit from inside).
    fn width_on(&self, k: usize, h: f64) -> f64 {
        let (y0, y1) = (self.knots[k], self.knots[k + 1]);
        self.w_lo[k] + (h - y0) / (y1 - y0) * (self.w_hi[k] - self.w_lo[k])
    }

    /// `∫ A dh` from `lo` to `hi`, `0 ≤ lo ≤ hi ≤ full`, exactly, piece by piece. On piece `k`
    /// the width is linear, so the area is the quadratic `A_k + w_k t + s_k t² / 2` of
    /// [`CustomCurve::area_perim`], `t` the depth above knot `k` and `s_k` the width's slope.
    fn area_integral(&self, lo: f64, hi: f64) -> f64 {
        let mut total = 0.0;
        let mut k = self.piece(lo);
        loop {
            let (y0, y1) = (self.knots[k], self.knots[k + 1]);
            let (ta, tb) = (lo.max(y0) - y0, hi.min(y1) - y0);
            if tb > ta {
                let w0 = self.w_lo[k];
                let sl = (self.w_hi[k] - w0) / (y1 - y0);
                total += (tb - ta)
                    * (self.area[k]
                        + 0.5 * w0 * (ta + tb)
                        + sl / 6.0 * (ta * ta + ta * tb + tb * tb));
            }
            if hi <= y1 || k + 2 >= self.knots.len() {
                break;
            }
            k += 1;
        }
        total
    }

    /// Exact area and wetted perimeter (no lid) at `h` in `[0, full]`.
    fn area_perim(&self, h: f64) -> (f64, f64) {
        let k = self.piece(h);
        let y0 = self.knots[k];
        let dy = h - y0;
        let (w0, w) = (self.w_lo[k], self.width_on(k, h));
        // A ledge at the piece's own knot is wetted once the water rises above it.
        let ledge = if k > 0 && dy > 0.0 {
            (self.w_lo[k] - self.w_hi[k - 1]).abs()
        } else {
            0.0
        };
        let side = 2.0 * dy.hypot(0.5 * (w - w0));
        (
            self.area[k] + 0.5 * (w0 + w) * dy,
            self.perim[k] + ledge + side,
        )
    }
}

/// An `IRREGULAR` section's transect (design spec 3.3): stations `x` and their depths `z`
/// above the lowest point, in metres, with vertical walls added at both ends up to the
/// highest point, as EPA SWMM 5.2.4 does (`transect.c`, `transect_validate`). Slice `k` runs
/// from station `k` to station `k + 1`; its Manning's n is `n[k]`.
///
/// Area, top width and wetted perimeter are exact for the polyline at any depth. Conveyance is
/// the sum over subsections, each `(1/n) A (A/P)^(2/3)`: a subsection is a run of wet slices
/// that ends at a station at or above the water, or at a bank station where n changes. The
/// section's hydraulic radius is the one that gives that conveyance with the channel's n,
/// `R = (K n / A)^(3/2)`, as in EPA SWMM, which tabulates it at 51 depths instead.
#[derive(Debug, Clone, PartialEq)]
pub struct TransectCurve {
    x: Vec<f64>,
    z: Vec<f64>,
    n: Vec<f64>,
    /// Whether a subsection ends at station `k` (a bank where n changes).
    bank: Vec<bool>,
    /// The channel's n (times the square root of the meander factor).
    n_channel: f64,
    /// The distinct station depths, from 0 to full.
    knots: Vec<f64>,
    /// Per knot `j`: the area at the knot, and the top width and its rate of change with depth
    /// on the piece above it. The top width is linear on each piece, so the area is the exact
    /// quadratic `A_j + W_j d + s_j d² / 2`, `d` the depth above the knot.
    tables: Vec<(f64, f64, f64)>,
}

impl TransectCurve {
    /// Fills [`TransectCurve::tables`] from the slices: the area at each knot by summing them
    /// (`slice`), and each piece's width at its low knot and its slope (`width_on`).
    fn tabulate(&mut self) {
        let slices = self.n.len();
        self.tables = (0..self.knots.len())
            .map(|j| {
                let k0 = self.knots[j];
                let area: f64 = (0..slices).map(|k| self.slice(k, k0).1).sum();
                if j + 1 == self.knots.len() {
                    return (area, 0.0, 0.0);
                }
                let k1 = self.knots[j + 1];
                let (mut width, mut slope) = (0.0, 0.0);
                for k in 0..slices {
                    let (lo, hi) = self.lo_hi(k);
                    let w = (self.x[k + 1] - self.x[k]).abs();
                    if hi <= k0 {
                        width += w;
                    } else if lo < k1 {
                        width += w * (k0 - lo) / (hi - lo);
                        slope += w / (hi - lo);
                    }
                }
                (area, width, slope)
            })
            .collect();
    }

    /// `∫ A dh` from `lo` to `hi`, `0 ≤ lo ≤ hi ≤ full`, exactly, piece by piece: on piece `j`
    /// the area is `A_j + W_j t + s_j t² / 2`, `t` the depth above knot `j`.
    fn area_integral(&self, lo: f64, hi: f64) -> f64 {
        let mut total = 0.0;
        let mut j = self.piece(lo);
        loop {
            let k0 = self.knots[j];
            let top = self.knots.get(j + 1).copied().unwrap_or(f64::INFINITY);
            let (ta, tb) = (lo.max(k0) - k0, hi.min(top) - k0);
            if tb > ta {
                let (a, w, sl) = self.tables[j];
                let dt = tb - ta;
                total += dt * (a + 0.5 * w * (ta + tb) + sl / 6.0 * (ta * ta + ta * tb + tb * tb));
            }
            if hi <= top || j + 2 >= self.knots.len() {
                break;
            }
            j += 1;
        }
        total
    }
    /// Slice `k`'s low and high depth.
    fn lo_hi(&self, k: usize) -> (f64, f64) {
        let (a, b) = (self.z[k], self.z[k + 1]);
        (a.min(b), a.max(b))
    }

    /// Slice `k`'s wetted width, area and wetted length at depth `h` (EPA SWMM's
    /// `getSliceGeom`): a slice is wet once the water is above its low end.
    fn slice(&self, k: usize, h: f64) -> (f64, f64, f64) {
        let (lo, hi) = self.lo_hi(k);
        if h <= lo {
            return (0.0, 0.0, 0.0);
        }
        let width = (self.x[k + 1] - self.x[k]).abs();
        let len = width.hypot(hi - lo);
        if h >= hi {
            (width, width * ((h - hi) + (h - lo)) / 2.0, len)
        } else {
            let r = (h - lo) / (hi - lo);
            (width * r, width * (hi - lo) / 2.0 * r * r, len * r)
        }
    }

    /// Area at `h` in `[0, full]`: exact for the polyline, from [`TransectCurve::tables`].
    fn area(&self, h: f64) -> f64 {
        if h <= 0.0 {
            return 0.0;
        }
        let j = self.piece(h);
        let (a, w, sl) = self.tables[j];
        let d = h - self.knots[j];
        a + d * (w + 0.5 * sl * d)
    }

    /// The top width on piece `j` (between knots `j` and `j + 1`) at `h`: a slice whose high
    /// end is at or below the piece is full width, one whose low end is at or above it dry,
    /// and any other spans the piece and is wet in proportion.
    fn width_on(&self, j: usize, h: f64) -> f64 {
        let (_, w, sl) = self.tables[j];
        w + sl * (h - self.knots[j])
    }

    fn piece(&self, h: f64) -> usize {
        self.knots
            .partition_point(|&v| v <= h)
            .saturating_sub(1)
            .min(self.knots.len() - 2)
    }

    /// Conveyance `K = Σ (1/n) A (A/P)^(2/3)` over the subsections at depth `h`.
    fn conveyance(&self, h: f64) -> f64 {
        let (mut k_sum, mut a, mut p) = (0.0, 0.0, 0.0);
        let slices = self.n.len();
        for k in 0..slices {
            let (_, ak, pk) = self.slice(k, h);
            a += ak;
            p += pk;
            // The run ends where its right station is at or above the water, at a bank, or
            // at the last slice.
            let ends = self.z[k + 1] >= h || self.bank[k + 1] || k + 1 == slices;
            if ends {
                if a > 0.0 && p > 0.0 {
                    k_sum += a * (a / p).powf(2.0 / 3.0) / self.n[k];
                }
                a = 0.0;
                p = 0.0;
            }
        }
        k_sum
    }
}

/// Positive and finite.
fn pos(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

impl Shape {
    /// The kind of shape.
    #[must_use]
    pub fn kind(&self) -> ShapeKind {
        self.kind
    }

    /// Full depth, m.
    #[must_use]
    pub fn depth(&self) -> f64 {
        self.y_full
    }

    /// The first depth of greatest section factor `A R^(2/3)` on a grid of 2000 depths below
    /// full, or just below full if that is greatest: the top of the depth range over which
    /// the Manning flow increases. Computed on first use and kept with the shape.
    #[must_use]
    pub fn section_factor_peak(&self) -> f64 {
        *self.factor_peak.0.get_or_init(|| {
            let d = self.depth();
            let factor = |h: f64| {
                let a = self.area(h);
                a * (a / self.perimeter(h)).powf(2.0 / 3.0)
            };
            let top = (1.0 - 1e-12) * d;
            let mut best = (top, factor(top));
            for i in 1..2000 {
                let h = d * f64::from(i) / 2000.0;
                let f = factor(h);
                if f > best.1 {
                    best = (h, f);
                }
            }
            best.0
        })
    }

    /// Full area, m².
    #[must_use]
    pub fn full_area(&self) -> f64 {
        self.a_full
    }

    /// Whether the shape is an open channel (no lid; closed at full depth as every
    /// Inundate section is).
    #[must_use]
    pub fn is_open(&self) -> bool {
        matches!(
            self.kind,
            ShapeKind::Parabolic | ShapeKind::Power | ShapeKind::Irregular
        )
    }

    /// `RECT_TRIANGULAR`: full `height`, `width`, and the bottom triangle's height.
    ///
    /// # Errors
    ///
    /// If a dimension is not positive or the triangle is taller than the section.
    pub fn rect_triangular(height: f64, width: f64, tri: f64) -> Result<Self, String> {
        if !(pos(height) && pos(width) && pos(tri) && tri <= height) {
            return Err("RECT_TRIANGULAR needs 0 < triangle height ≤ height and width > 0".into());
        }
        let s = width / (2.0 * tri);
        Ok(Self {
            kind: ShapeKind::RectTriangular,
            y_full: height,
            w: width,
            a_full: s * tri * tri + width * (height - tri),
            r_full: 0.0,
            y_bot: tri,
            aux: s,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// `RECT_ROUND`: full `height`, `width`, and the bottom arc's radius (at least half the
    /// width, as EPA SWMM sets it).
    ///
    /// # Errors
    ///
    /// If a dimension is not positive or the arc is deeper than the section.
    pub fn rect_round(height: f64, width: f64, radius: f64) -> Result<Self, String> {
        if !(pos(height) && pos(width) && radius.is_finite()) {
            return Err("RECT_ROUND needs a positive height and width".into());
        }
        let r = radius.max(0.5 * width);
        let y_bot = arc_rise(r, width);
        if y_bot > height {
            return Err("RECT_ROUND: the bottom arc is deeper than the section".into());
        }
        Ok(Self {
            kind: ShapeKind::RectRound,
            y_full: height,
            w: width,
            a_full: circle_area(2.0 * r, y_bot) + width * (height - y_bot),
            r_full: 0.0,
            y_bot,
            aux: r,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// `MODBASKETHANDLE`: full `height`, bottom `width`, and the top arc's radius (at least
    /// half the width, as EPA SWMM sets it; zero means half the width).
    ///
    /// # Errors
    ///
    /// If a dimension is not positive or the arc is deeper than the section.
    pub fn mod_basket(height: f64, width: f64, radius: f64) -> Result<Self, String> {
        if !(pos(height) && pos(width) && radius.is_finite()) {
            return Err("MODBASKETHANDLE needs a positive height and width".into());
        }
        let r = radius.max(0.5 * width);
        let y_bot = arc_rise(r, width);
        if y_bot > height {
            return Err("MODBASKETHANDLE: the top arc is deeper than the section".into());
        }
        Ok(Self {
            kind: ShapeKind::ModBasket,
            y_full: height,
            w: width,
            a_full: circle_area(2.0 * r, y_bot) + width * (height - y_bot),
            r_full: 0.0,
            y_bot,
            aux: r,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// `FILLED_CIRCULAR`: a circle of diameter `d` filled to depth `fill`.
    ///
    /// # Errors
    ///
    /// Unless `0 ≤ fill < d`.
    pub fn filled_circular(d: f64, fill: f64) -> Result<Self, String> {
        if !(pos(d) && fill.is_finite() && fill >= 0.0 && fill < d) {
            return Err(
                "FILLED_CIRCULAR needs a diameter > 0 and 0 ≤ filled depth < diameter".into(),
            );
        }
        Ok(Self {
            kind: ShapeKind::FilledCircular,
            y_full: d - fill,
            w: d,
            a_full: circle_area(d, d) - circle_area(d, fill),
            r_full: 0.0,
            y_bot: fill,
            aux: d,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// `PARABOLIC`: full `height` and top `width`.
    ///
    /// # Errors
    ///
    /// If a dimension is not positive.
    pub fn parabolic(height: f64, width: f64) -> Result<Self, String> {
        if !(pos(height) && pos(width)) {
            return Err("PARABOLIC needs a positive height and width".into());
        }
        let c = 0.5 * width / height.sqrt();
        Ok(Self {
            kind: ShapeKind::Parabolic,
            y_full: height,
            w: width,
            a_full: 4.0 / 3.0 * c * height.powf(1.5),
            r_full: 0.0,
            y_bot: 0.0,
            aux: c,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// `POWER`: full `height`, top `width`, and EPA SWMM's exponent `e`, the width growing as
    /// `h^(1/e)`.
    ///
    /// # Errors
    ///
    /// If a value is not positive.
    pub fn power(height: f64, width: f64, e: f64) -> Result<Self, String> {
        if !(pos(height) && pos(width) && pos(e)) {
            return Err("POWER needs a positive height, width and exponent".into());
        }
        let m = 1.0 / e;
        Ok(Self {
            kind: ShapeKind::Power,
            y_full: height,
            w: width,
            a_full: width * height / (m + 1.0),
            r_full: 0.0,
            y_bot: 0.0,
            aux: m,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// A tabulated shape given by its full `height` (egg, horseshoe, gothic, catenary,
    /// semi-elliptical, basket-handle, semi-circular), with EPA SWMM's full area and hydraulic
    /// radius (`xsect_setParams`).
    ///
    /// # Errors
    ///
    /// If the height is not positive, or `kind` is not one of these shapes.
    pub fn tabulated(kind: ShapeKind, height: f64) -> Result<Self, String> {
        if !pos(height) {
            return Err(format!("{kind:?} needs a positive height"));
        }
        // (A_full / y², R_full / y, W_max / y), xsect.c, xsect_setParams.
        let (a, r, w) = match kind {
            ShapeKind::Egg => (0.5105, 0.1931, 2.0 / 3.0),
            ShapeKind::Horseshoe => (0.8293, 0.2538, 1.0),
            ShapeKind::Gothic => (0.6554, 0.2269, 0.84),
            ShapeKind::Catenary => (0.70277, 0.23172, 0.9),
            ShapeKind::SemiElliptical => (0.785, 0.242, 1.0),
            ShapeKind::BasketHandle => (0.7862, 0.2464, 0.944),
            ShapeKind::SemiCircular => (1.2697, 0.2946, 1.64),
            k => return Err(format!("{k:?} is not given by its height alone")),
        };
        Ok(Self::table_shape(
            kind,
            height,
            w * height,
            a * height * height,
            r * height,
        ))
    }

    /// A horizontal or vertical ellipse or an arch of custom `height` and `width`, with EPA
    /// SWMM's full area and hydraulic radius for it (`xsect_setParams`). EPA SWMM computes
    /// them from one dimension: the height for the horizontal ellipse, the width for the
    /// vertical ellipse, both for the arch.
    ///
    /// # Errors
    ///
    /// If a dimension is not positive, or `kind` is not one of these shapes.
    pub fn ellipse_or_arch(kind: ShapeKind, height: f64, width: f64) -> Result<Self, String> {
        if !(pos(height) && pos(width)) {
            return Err(format!("{kind:?} needs a positive height and width"));
        }
        let (a, r) = match kind {
            ShapeKind::HorizEllipse => (1.2692 * height * height, 0.3061 * height),
            ShapeKind::VertEllipse => (1.2692 * width * width, 0.3061 * width),
            ShapeKind::Arch => (0.7879 * height * width, 0.2991 * height),
            k => return Err(format!("{k:?} is not an ellipse or arch")),
        };
        Ok(Self::table_shape(kind, height, width, a, r))
    }

    /// A standard elliptical or arch pipe by EPA SWMM's size code (1-based; `xsect.dat`).
    ///
    /// # Errors
    ///
    /// If the code is out of range, or `kind` is not one of these shapes.
    pub fn standard_size(kind: ShapeKind, code: usize) -> Result<Self, String> {
        let i = code.wrapping_sub(1);
        let inch = FT / 12.0;
        let (y, w, a, r) = match kind {
            ShapeKind::HorizEllipse | ShapeKind::VertEllipse if i < t::MINOR_AXIS_ELLIPSE.len() => {
                let (minor, major) = (t::MINOR_AXIS_ELLIPSE[i], t::MAJOR_AXIS_ELLIPSE[i]);
                let (y, w) = if kind == ShapeKind::HorizEllipse {
                    (minor, major)
                } else {
                    (major, minor)
                };
                (y, w, t::AFULL_ELLIPSE[i], t::RFULL_ELLIPSE[i])
            }
            ShapeKind::Arch if i < t::YFULL_ARCH.len() => (
                t::YFULL_ARCH[i],
                t::WMAX_ARCH[i],
                t::AFULL_ARCH[i],
                t::RFULL_ARCH[i],
            ),
            k => return Err(format!("{k:?}: no standard size {code}")),
        };
        Ok(Self::table_shape(
            kind,
            y * inch,
            w * inch,
            a * FT * FT,
            r * FT,
        ))
    }

    /// `CUSTOM`: full `height` and a `SHAPE` curve of `(depth / height, width / height)`
    /// points, depths non-decreasing (EPA SWMM 5.2.4, `shape.c`, public domain). The width is
    /// the curve's polyline exactly: as in EPA SWMM, a curve that starts above depth 0 starts
    /// from zero width at 0, and one that ends below full keeps its last width to full. Where
    /// a segment crosses full, Inundate cuts the polyline there; EPA SWMM instead moves the
    /// point above full down to full, changing the shape below it. EPA SWMM then samples
    /// area and hydraulic radius at 51 depths and interpolates; Inundate uses the exact area
    /// and wetted perimeter of the polyline. The section is closed: the top width counts in
    /// the perimeter when full.
    ///
    /// # Errors
    ///
    /// If the height is not positive, a point is not finite, a depth decreases or is negative,
    /// a width is negative, the first depth is not below 1, or the area is zero.
    pub fn custom(height: f64, curve: &[(f64, f64)]) -> Result<Self, String> {
        if !pos(height) {
            return Err("CUSTOM needs a positive height".into());
        }
        let Some(&(y_first, _)) = curve.first() else {
            return Err("CUSTOM shape curve is empty".into());
        };
        if !(0.0..1.0).contains(&y_first) {
            return Err("CUSTOM shape curve must start at a depth in [0, 1)".into());
        }
        let mut pts: Vec<(f64, f64)> = Vec::with_capacity(curve.len() + 2);
        if y_first > 0.0 {
            pts.push((0.0, 0.0));
        }
        for &(y, w) in curve {
            if !(y.is_finite() && w.is_finite()) || w < 0.0 {
                return Err("CUSTOM shape curve needs finite depths and widths ≥ 0".into());
            }
            if let Some(&(yl, wl)) = pts.last() {
                if y < yl {
                    return Err("CUSTOM shape curve depths must not decrease".into());
                }
                if y > 1.0 {
                    // Cut the segment at full depth.
                    if yl < 1.0 {
                        pts.push((1.0, wl + (1.0 - yl) / (y - yl) * (w - wl)));
                    }
                    break;
                }
            }
            pts.push((y, w));
        }
        if let Some(&(yl, wl)) = pts.last()
            && yl < 1.0
        {
            pts.push((1.0, wl));
        }
        let (mut knots, mut w_lo, mut w_hi) = (Vec::new(), Vec::new(), Vec::new());
        for pair in pts.windows(2) {
            let ((y0, w0), (y1, w1)) = (pair[0], pair[1]);
            if y1 > y0 {
                knots.push(height * y0);
                w_lo.push(height * w0);
                w_hi.push(height * w1);
            }
        }
        knots.push(height);
        if w_lo.is_empty() {
            return Err("CUSTOM shape curve has no depth".into());
        }
        let n = w_lo.len();
        let (mut area, mut perim) = (vec![0.0; n + 1], vec![0.0; n + 1]);
        perim[0] = w_lo[0];
        for k in 0..n {
            let dy = knots[k + 1] - knots[k];
            let ledge = if k > 0 {
                (w_lo[k] - w_hi[k - 1]).abs()
            } else {
                0.0
            };
            area[k + 1] = area[k] + 0.5 * (w_lo[k] + w_hi[k]) * dy;
            perim[k + 1] = perim[k] + ledge + 2.0 * dy.hypot(0.5 * (w_hi[k] - w_lo[k]));
        }
        let a_full = area[n];
        let w_max = w_lo.iter().chain(&w_hi).fold(0.0_f64, |m, &v| m.max(v));
        if !pos(a_full) {
            return Err("CUSTOM shape has no area".into());
        }
        let lid = w_hi[n - 1];
        let r_full = a_full / (perim[n] + lid);
        Ok(Self {
            kind: ShapeKind::Custom,
            y_full: height,
            w: w_max,
            a_full,
            r_full,
            y_bot: 0.0,
            aux: 0.0,
            curve: Some(Arc::new(CustomCurve {
                knots,
                w_lo,
                w_hi,
                area,
                perim,
            })),
            transect: None,
            factor_peak: PeakCache::default(),
        })
    }

    /// `IRREGULAR`: an open channel on a transect (design spec 3.3). `stations` are
    /// `(station, elevation)` in metres, left to right, already scaled and offset as the
    /// transect's X1 line asks; `n_left`, `n_right` and `n_channel` are its Manning's n (an
    /// overbank n of zero takes the channel's), `banks` the stations where the left overbank
    /// ends and the right one begins, and `meander` the main channel's length over the flood
    /// plain's (EPA SWMM's `Lfactor`; 0 means 1). As in EPA SWMM (`transect.c`, `link.c`), the
    /// channel's n is multiplied by `√meander`; use [`Shape::roughness`] as the conduit's n.
    /// Unlike EPA SWMM, a bank between two stations becomes a station (on the polyline), so
    /// the overbank n changes exactly there.
    ///
    /// # Errors
    ///
    /// If fewer than two stations are given, a value is not finite, stations decrease, an n is
    /// negative or the channel's is not positive, the left bank is right of the right bank, or
    /// the transect has no depth.
    pub fn transect(
        stations: &[(f64, f64)],
        n_left: f64,
        n_right: f64,
        n_channel: f64,
        banks: (f64, f64),
        meander: f64,
    ) -> Result<Self, String> {
        if stations.len() < 2 {
            return Err("a transect needs at least two stations".into());
        }
        if stations
            .iter()
            .any(|&(x, z)| !(x.is_finite() && z.is_finite()))
        {
            return Err("transect stations must be finite".into());
        }
        if stations.windows(2).any(|w| w[1].0 < w[0].0) {
            return Err("transect stations must not decrease".into());
        }
        if !pos(n_channel) || !(n_left >= 0.0 && n_right >= 0.0) || !meander.is_finite() {
            return Err("a transect needs a positive channel n and overbank n ≥ 0".into());
        }
        let (xl, xr) = banks;
        if !(xl.is_finite() && xr.is_finite()) || xl > xr {
            return Err("a transect's left bank must not be right of its right bank".into());
        }
        let meander = if meander > 0.0 { meander } else { 1.0 };
        let n_ch = n_channel * meander.sqrt();
        let n_l = if n_left > 0.0 { n_left } else { n_channel };
        let n_r = if n_right > 0.0 { n_right } else { n_channel };
        let zmin = stations.iter().fold(f64::INFINITY, |m, s| m.min(s.1));
        let zmax = stations.iter().fold(f64::NEG_INFINITY, |m, s| m.max(s.1));
        if zmax <= zmin {
            return Err("a transect needs some depth".into());
        }
        // Stations with the banks inserted where they fall between two, on the polyline.
        let mut pts: Vec<(f64, f64)> = Vec::with_capacity(stations.len() + 4);
        for (i, &(x, z)) in stations.iter().enumerate() {
            if i > 0 {
                let (x0, z0) = stations[i - 1];
                for b in [xl, xr] {
                    if x0 < b && b < x {
                        pts.push((b, z0 + (z - z0) * (b - x0) / (x - x0)));
                    }
                }
            }
            pts.push((x, z));
        }
        pts.dedup_by(|b, a| b.0 == a.0 && b.1 == a.1);
        // Vertical walls up to the highest point at both ends (transect_validate).
        let mut x = vec![pts[0].0];
        let mut z = vec![zmax - zmin];
        for &(px, pz) in &pts {
            x.push(px);
            z.push(pz - zmin);
        }
        x.push(pts[pts.len() - 1].0);
        z.push(zmax - zmin);
        let slices = x.len() - 1;
        let n: Vec<f64> = (0..slices)
            .map(|k| {
                let mid = 0.5 * (x[k] + x[k + 1]);
                if mid < xl {
                    n_l
                } else if mid > xr {
                    n_r
                } else {
                    n_ch
                }
            })
            .collect();
        let bank: Vec<bool> = (0..=slices)
            .map(|k| k > 0 && k < slices && n[k - 1] != n[k])
            .collect();
        let mut knots: Vec<f64> = z.clone();
        knots.sort_by(f64::total_cmp);
        knots.dedup();
        let mut tc = TransectCurve {
            x,
            z,
            n,
            bank,
            n_channel: n_ch,
            knots,
            tables: Vec::new(),
        };
        tc.tabulate();
        let y_full = zmax - zmin;
        let a_full = tc.area(y_full);
        if !pos(a_full) {
            return Err("a transect has no area".into());
        }
        let w = (0..tc.n.len())
            .map(|k| (tc.x[k + 1] - tc.x[k]).abs())
            .sum::<f64>();
        let r_full = (tc.conveyance(y_full) * n_ch / a_full).powf(1.5);
        Ok(Self {
            kind: ShapeKind::Irregular,
            y_full,
            w,
            a_full,
            r_full,
            y_bot: 0.0,
            aux: 0.0,
            curve: None,
            transect: Some(Arc::new(tc)),
            factor_peak: PeakCache::default(),
        })
    }

    /// The Manning's n a conduit of this shape uses: an `IRREGULAR` section's channel n times
    /// the square root of its meander factor; `None` for other shapes, whose conduit gives it.
    #[must_use]
    pub fn roughness(&self) -> Option<f64> {
        self.transect.as_ref().map(|t| t.n_channel)
    }

    fn table_shape(kind: ShapeKind, y_full: f64, w: f64, a_full: f64, r_full: f64) -> Self {
        Self {
            kind,
            y_full,
            w,
            a_full,
            r_full,
            y_bot: 0.0,
            aux: 0.0,
            curve: None,
            transect: None,
            factor_peak: PeakCache::default(),
        }
    }

    fn table(&self) -> Option<Table> {
        Some(match self.kind {
            ShapeKind::Egg => Table::Direct {
                a: &t::A_EGG,
                r: &t::R_EGG,
            },
            ShapeKind::Horseshoe => Table::Direct {
                a: &t::A_HORSESHOE,
                r: &t::R_HORSESHOE,
            },
            ShapeKind::BasketHandle => Table::Direct {
                a: &t::A_BASKETHANDLE,
                r: &t::R_BASKETHANDLE,
            },
            ShapeKind::HorizEllipse => Table::Direct {
                a: &t::A_HORIZ_ELLIPSE,
                r: &t::R_HORIZ_ELLIPSE,
            },
            ShapeKind::VertEllipse => Table::Direct {
                a: &t::A_VERT_ELLIPSE,
                r: &t::R_VERT_ELLIPSE,
            },
            ShapeKind::Arch => Table::Direct {
                a: &t::A_ARCH,
                r: &t::R_ARCH,
            },
            ShapeKind::Gothic => Table::Inverse {
                y: &t::Y_GOTHIC,
                s: &t::S_GOTHIC,
            },
            ShapeKind::Catenary => Table::Inverse {
                y: &t::Y_CATENARY,
                s: &t::S_CATENARY,
            },
            ShapeKind::SemiElliptical => Table::Inverse {
                y: &t::Y_SEMI_ELLIP,
                s: &t::S_SEMI_ELLIP,
            },
            ShapeKind::SemiCircular => Table::Inverse {
                y: &t::Y_SEMI_CIRC,
                s: &t::S_SEMI_CIRC,
            },
            _ => return None,
        })
    }

    /// The knots `0 = h_0 < h_1 < … < h_n = depth` between which the top width is monotone
    /// and smooth.
    #[must_use]
    pub fn knots(&self) -> Vec<f64> {
        let yf = self.y_full;
        let mut k = vec![0.0];
        match self.table() {
            Some(Table::Direct { a, .. }) => {
                let n = a.len() - 1;
                #[allow(clippy::cast_precision_loss)]
                k.extend((1..n).map(|i| yf * i as f64 / n as f64));
            }
            Some(Table::Inverse { y, .. }) => {
                k.extend(y[1..y.len() - 1].iter().map(|&v| yf * v));
            }
            None if self.kind == ShapeKind::Custom => {
                let c = self.curve.as_ref().expect("custom curve");
                return c.knots.clone();
            }
            None if self.kind == ShapeKind::Irregular => {
                let t = self.transect.as_ref().expect("transect");
                return t.knots.clone();
            }
            None => match self.kind {
                ShapeKind::RectTriangular | ShapeKind::RectRound => k.push(self.y_bot),
                ShapeKind::ModBasket => k.push(yf - self.y_bot),
                ShapeKind::FilledCircular => k.push(0.5 * self.aux - self.y_bot),
                _ => {}
            },
        }
        k.push(yf);
        k.retain(|&h| (0.0..=yf).contains(&h));
        k.dedup_by(|b, a| *b <= *a);
        k
    }

    /// `∫ A dh` from `lo` to `hi` (`0 ≤ lo ≤ hi`), the full area above full depth, in closed
    /// form where the shape has one: an `IRREGULAR` transect or a `CUSTOM` polyline, whose
    /// areas are piecewise quadratic in depth. `None` for other shapes.
    #[must_use]
    pub fn area_integral(&self, lo: f64, hi: f64) -> Option<f64> {
        if self.transect.is_none() && self.curve.is_none() {
            return None;
        }
        let yf = self.y_full;
        let below = if lo >= yf {
            0.0
        } else if let Some(t) = self.transect.as_ref() {
            t.area_integral(lo, hi.min(yf))
        } else {
            self.curve.as_ref()?.area_integral(lo, hi.min(yf))
        };
        Some(below + self.a_full * (hi - lo.max(yf)).max(0.0))
    }

    /// Flow area at depth `h`, m², clamped to `[0, full]`.
    #[must_use]
    pub fn area(&self, h: f64) -> f64 {
        if h <= 0.0 {
            return 0.0;
        }
        if h >= self.y_full {
            return self.a_full;
        }
        let (yf, w, yb, x) = (self.y_full, self.w, self.y_bot, self.aux);
        if let Some(tab) = self.table() {
            return self.a_full
                * match tab {
                    Table::Direct { a, .. } => lookup(h / yf, a),
                    Table::Inverse { y, .. } => inv_lookup(h / yf, y),
                };
        }
        match self.kind {
            ShapeKind::RectTriangular => {
                if h <= yb {
                    x * h * h
                } else {
                    x * yb * yb + w * (h - yb)
                }
            }
            ShapeKind::RectRound => {
                if h <= yb {
                    circle_area(2.0 * x, h)
                } else {
                    circle_area(2.0 * x, yb) + w * (h - yb)
                }
            }
            ShapeKind::ModBasket => {
                if h <= yf - yb {
                    w * h
                } else {
                    self.a_full - circle_area(2.0 * x, yf - h)
                }
            }
            ShapeKind::FilledCircular => circle_area(x, h + yb) - circle_area(x, yb),
            ShapeKind::Parabolic => 4.0 / 3.0 * x * h * h.sqrt(),
            ShapeKind::Power => self.a_full * (h / yf).powf(x + 1.0),
            ShapeKind::Custom => self.curve.as_ref().expect("custom curve").area_perim(h).0,
            ShapeKind::Irregular => self.transect.as_ref().expect("transect").area(h),
            _ => unreachable!("tabulated shapes handled above"),
        }
    }

    /// Free-surface width at depth `h`, m, for the Froude number and critical depth: EPA
    /// SWMM's width table for a tabulated shape (`xsect_getWofY`), [`Shape::width`] otherwise.
    /// Zero below the invert and at or above full.
    #[must_use]
    pub fn top_width(&self, h: f64) -> f64 {
        if h < 0.0 || h >= self.y_full {
            return 0.0;
        }
        let table: &[f64] = match self.kind {
            ShapeKind::Egg => &t::W_EGG,
            ShapeKind::Horseshoe => &t::W_HORSESHOE,
            ShapeKind::Gothic => &t::W_GOTHIC,
            ShapeKind::Catenary => &t::W_CATENARY,
            ShapeKind::SemiElliptical => &t::W_SEMI_ELLIP,
            ShapeKind::BasketHandle => &t::W_BASKET_HANDLE,
            ShapeKind::SemiCircular => &t::W_SEMI_CIRC,
            ShapeKind::HorizEllipse => &t::W_HORIZ_ELLIPSE,
            ShapeKind::VertEllipse => &t::W_VERT_ELLIPSE,
            ShapeKind::Arch => &t::W_ARCH,
            _ => return self.width(h),
        };
        self.w * lookup(h / self.y_full, table)
    }

    /// The piece (index into [`Shape::knots`]) holding depth `h` in `[0, full)`.
    fn piece_of(&self, h: f64) -> usize {
        if let Some(c) = &self.curve {
            return c.piece(h);
        }
        if let Some(t) = &self.transect {
            return t.piece(h);
        }
        let yf = self.y_full;
        match self.table() {
            Some(Table::Direct { a, .. }) => {
                #[allow(clippy::cast_precision_loss)]
                let n = (a.len() - 1) as f64;
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let i = (h / yf * n) as usize;
                i.min(a.len() - 2)
            }
            Some(Table::Inverse { y, .. }) => y
                .partition_point(|&v| v * yf <= h)
                .saturating_sub(1)
                .min(y.len() - 2),
            None => {
                let k = self.knots();
                k.partition_point(|&v| v <= h)
                    .saturating_sub(1)
                    .min(k.len() - 2)
            }
        }
    }

    /// Top width at depth `h`, m: the right derivative of [`Shape::area`]; zero below the
    /// invert and at or above full.
    #[must_use]
    pub fn width(&self, h: f64) -> f64 {
        if h < 0.0 || h >= self.y_full {
            return 0.0;
        }
        self.width_on(self.piece_of(h), h)
    }

    /// The top width on piece `k` (between knots `k` and `k + 1`), evaluated at `h`, which may
    /// be either end: the piece's own formula, so a knot gives the limit from inside the piece.
    pub(crate) fn width_on(&self, k: usize, h: f64) -> f64 {
        let (yf, w, yb, x) = (self.y_full, self.w, self.y_bot, self.aux);
        match self.table() {
            Some(Table::Direct { a, .. }) => {
                // lookup(): linear on segment i, quadratic on the first two (when positive,
                // which it is throughout for every table, checked in the tests).
                #[allow(clippy::cast_precision_loss)]
                let dl = 1.0 / (a.len() - 1) as f64;
                let i = k;
                let lin = (a[i + 1] - a[i]) / dl;
                let d = if i < 2 {
                    #[allow(clippy::cast_precision_loss)]
                    let (x0, x1) = (i as f64 * dl, (i + 1) as f64 * dl);
                    let c = 0.5 * a[i] - a[i + 1] + 0.5 * a[i + 2];
                    lin + c * (2.0 * (h / yf) - x0 - x1) / (dl * dl)
                } else {
                    lin
                };
                self.a_full * d / yf
            }
            Some(Table::Inverse { y, .. }) => {
                // invLookup(): the area is linear in depth between table entries.
                #[allow(clippy::cast_precision_loss)]
                let da = self.a_full / (y.len() - 1) as f64;
                da / (yf * (y[k + 1] - y[k]))
            }
            None => match self.kind {
                ShapeKind::RectTriangular => {
                    if k == 0 {
                        2.0 * x * h
                    } else {
                        w
                    }
                }
                ShapeKind::RectRound => {
                    if k == 0 {
                        chord(2.0 * x, h)
                    } else {
                        w
                    }
                }
                ShapeKind::ModBasket => {
                    if k == 0 && yf - yb > 0.0 {
                        w
                    } else {
                        chord(2.0 * x, yf - h)
                    }
                }
                ShapeKind::FilledCircular => chord(x, h + yb),
                ShapeKind::Parabolic => 2.0 * x * h.max(0.0).sqrt(),
                ShapeKind::Power => w * (h.max(0.0) / yf).powf(x),
                ShapeKind::Custom => self.curve.as_ref().expect("custom curve").width_on(k, h),
                ShapeKind::Irregular => self.transect.as_ref().expect("transect").width_on(k, h),
                _ => unreachable!("tabulated shapes handled above"),
            },
        }
    }

    /// Hydraulic radius at depth `h`, m (zero when dry).
    #[must_use]
    pub fn hydraulic_radius(&self, h: f64) -> f64 {
        let a = self.area(h);
        if a <= 0.0 {
            return 0.0;
        }
        match self.table() {
            Some(Table::Direct { r, .. }) => {
                self.r_full * lookup(h.min(self.y_full) / self.y_full, r)
            }
            Some(Table::Inverse { s, .. }) => {
                let s_full = self.a_full * self.r_full.powf(2.0 / 3.0);
                let sf = s_full * lookup(a / self.a_full, s);
                (sf / a).powf(1.5)
            }
            None => a / self.perimeter(h),
        }
    }

    /// Wetted perimeter at depth `h`, m: `A / R` for the tabulated shapes, exact otherwise.
    /// A closed shape's lid counts when it is full.
    #[must_use]
    pub fn perimeter(&self, h: f64) -> f64 {
        if h <= 0.0 {
            return 0.0;
        }
        if self.table().is_some() {
            return self.area(h) / self.hydraulic_radius(h);
        }
        let full = h >= self.y_full;
        let h = h.min(self.y_full);
        let (yf, w, yb, x) = (self.y_full, self.w, self.y_bot, self.aux);
        match self.kind {
            ShapeKind::RectTriangular => {
                let side = (1.0 + x * x).sqrt();
                if h <= yb {
                    2.0 * h * side
                } else {
                    2.0 * yb * side + 2.0 * (h - yb) + if full { w } else { 0.0 }
                }
            }
            ShapeKind::RectRound => {
                if h <= yb {
                    circle_perimeter(2.0 * x, h)
                } else {
                    circle_perimeter(2.0 * x, yb) + 2.0 * (h - yb) + if full { w } else { 0.0 }
                }
            }
            ShapeKind::ModBasket => {
                let walls = w + 2.0 * h.min(yf - yb);
                if h <= yf - yb {
                    walls
                } else {
                    walls + circle_perimeter(2.0 * x, yb) - circle_perimeter(2.0 * x, yf - h)
                }
            }
            ShapeKind::FilledCircular => {
                circle_perimeter(x, h + yb) - circle_perimeter(x, yb) + chord(x, yb)
            }
            ShapeKind::Parabolic => {
                // Arc length of x = c √h on both sides (xsect.c, parab_getPofY; exact).
                let u = 2.0 * h.sqrt() / x;
                let v = (1.0 + u * u).sqrt();
                0.5 * x * x * (u * v + (u + v).ln())
            }
            ShapeKind::Power => power_perimeter(w, yf, x, h),
            ShapeKind::Custom => {
                let c = self.curve.as_ref().expect("custom curve");
                c.area_perim(h).1 + if full { c.w_hi[c.w_hi.len() - 1] } else { 0.0 }
            }
            // The perimeter that gives the transect's conveyance with the channel's n:
            // A / R with R = (K n / A)^(3/2) (see [`TransectCurve`]).
            ShapeKind::Irregular => {
                let t = self.transect.as_ref().expect("transect");
                let a = t.area(h);
                let k = t.conveyance(h);
                if k > 0.0 {
                    a / (k * t.n_channel / a).powf(1.5)
                } else {
                    0.0
                }
            }
            _ => unreachable!("tabulated shapes handled above"),
        }
    }

    /// The volume function of a segment of this shape, `length` long, invert at `invert`.
    #[must_use]
    pub fn volume_fn(&self, invert: f64, length: f64) -> VolumeFn {
        VolumeFn::Shaped(ShapedVolume::new(invert, self.clone(), length))
    }
}

/// Depth of a circular arc of radius `r` under a chord of width `w ≤ 2r`.
fn arc_rise(r: f64, w: f64) -> f64 {
    let half = 0.5 * w;
    r - (r * r - half * half).max(0.0).sqrt()
}

/// Width of a circle of diameter `d` at depth `h` above its bottom.
fn chord(d: f64, h: f64) -> f64 {
    let h = h.clamp(0.0, d);
    2.0 * (h * (d - h)).sqrt()
}

/// Wetted perimeter of the power-law channel of top width `w` at full depth `yf`, half-width
/// `(w/2)(h/yf)^m`, to depth `h`: the arc length by 8-panel, 16-point Gauss–Legendre
/// quadrature in a parameter `τ` with `y = h τ^q`, `q = max(1, 1/m)`, which removes the
/// endpoint singularity of `dx/dy` for `m < 1`. The relative error is below 3e-8 for EPA
/// SWMM exponents 0.1 to 10 (checked in the tests; what remains is the `τ^(m−1)` endpoint
/// behaviour for `m > 1`). EPA SWMM sums 50 chords instead (`powerfunc_getPofY`), 1e-4 to
/// 1e-3 from the arc length.
fn power_perimeter(w: f64, yf: f64, m: f64, h: f64) -> f64 {
    let q = (1.0 / m).max(1.0);
    let half = 0.5 * w;
    // d/dτ of (x, y): x = half (h τ^q / yf)^m, y = h τ^q.
    let speed = |tau: f64| {
        let dy = h * q * tau.powf(q - 1.0);
        let dx = half * (h / yf).powf(m) * q * m * tau.powf(q * m - 1.0);
        dx.hypot(dy)
    };
    let panels = 8;
    let mut sum = 0.0;
    for p in 0..panels {
        #[allow(clippy::cast_precision_loss)]
        let (a, b) = (p as f64 / panels as f64, (p + 1) as f64 / panels as f64);
        let (mid, rad) = (0.5 * (a + b), 0.5 * (b - a));
        for (xi, wi) in GL16 {
            sum += wi * rad * (speed(mid - rad * xi) + speed(mid + rad * xi));
        }
    }
    2.0 * sum
}

/// Positive nodes and weights of 16-point Gauss–Legendre quadrature on `[-1, 1]`.
#[allow(clippy::unreadable_literal)]
const GL16: [(f64, f64); 8] = [
    (0.0950125098376374, 0.1894506104550685),
    (0.2816035507792589, 0.1826034150449236),
    (0.4580167776572274, 0.1691565193950025),
    (0.6178762444026438, 0.1495959888165767),
    (0.755404408355003, 0.1246289712555339),
    (0.8656312023878318, 0.0951585116824928),
    (0.9445750230732326, 0.0622535239386479),
    (0.9894009349916499, 0.0271524594117541),
];

/// EPA SWMM's table lookup (`xsect.c`, `lookup`): linear between equally spaced entries on
/// `[0, 1]`, quadratic over the first two intervals when that stays positive, never negative,
/// and the last entry beyond the table.
#[must_use]
pub(crate) fn lookup(x: f64, table: &[f64]) -> f64 {
    let n = table.len();
    #[allow(clippy::cast_precision_loss)]
    let delta = 1.0 / (n - 1) as f64;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let i = (x / delta) as usize;
    if i >= n - 1 {
        return table[n - 1];
    }
    #[allow(clippy::cast_precision_loss)]
    let (x0, x1) = (i as f64 * delta, (i + 1) as f64 * delta);
    let mut y = table[i] + (x - x0) * (table[i + 1] - table[i]) / delta;
    if i < 2 {
        let y2 = y
            + (x - x0) * (x - x1) / (delta * delta)
                * (table[i] / 2.0 - table[i + 1] + table[i + 2] / 2.0);
        if y2 > 0.0 {
            y = y2;
        }
    }
    y.max(0.0)
}

/// EPA SWMM's inverse lookup (`xsect.c`, `invLookup`) for a strictly increasing table: the
/// abscissa whose linear interpolant equals `y`, in `[0, 1]`.
#[must_use]
pub(crate) fn inv_lookup(y: f64, table: &[f64]) -> f64 {
    let n = table.len();
    #[allow(clippy::cast_precision_loss)]
    let dx = 1.0 / (n - 1) as f64;
    // locate(): the highest index whose entry does not exceed y.
    let i = table.partition_point(|&v| v <= y).saturating_sub(1);
    if i >= n - 1 {
        #[allow(clippy::cast_precision_loss)]
        return (n - 1) as f64 * dx;
    }
    #[allow(clippy::cast_precision_loss)]
    let x0 = i as f64 * dx;
    let dy = table[i + 1] - table[i];
    let x = if dy == 0.0 {
        x0
    } else {
        x0 + (y - table[i]) * dx / dy
    };
    x.clamp(0.0, 1.0)
}

/// A conduit segment of a [`Shape`], closed at full depth, with the convex split of design
/// spec 5.2.1 for a width that is not unimodal.
///
/// With `W = dA/dh`, the split is the Jordan decomposition of `W`: `p = P'` collects every
/// rise of `W` (jumps and slopes) and `q = Q'` every fall, so `p − q = W`, both are
/// non-decreasing and `P`, `Q` are convex. On a piece where `W` rises,
/// `P(h) = P_k + (p_k − W_k)(h − h_k) + A(h) − A(h_k)` and `Q` is linear; where it falls,
/// `P` is linear and `Q(h) = Q_k + (q_k + W_k)(h − h_k) − (A(h) − A(h_k))`; all times the
/// length. Above full, `W = 0`: the fall to zero joins `q`. For the circle and the trapezoid
/// this is the running-maximum split those sections already use.
#[derive(Debug, Clone, PartialEq)]
pub struct ShapedVolume {
    /// Invert level, m.
    pub invert: f64,
    /// The shape.
    pub shape: Shape,
    /// Length, m.
    pub length: f64,
    knots: Vec<f64>,
    /// At each knot: `(A, P, Q, p, q, W)` per unit length, with `p`, `q` and `W` the limits
    /// from above, and whether `W` rises on the piece above.
    at: Vec<(f64, f64, f64, f64, f64, f64, bool)>,
}

impl ShapedVolume {
    /// A segment. Panics unless `length > 0` and both values are finite.
    #[must_use]
    pub fn new(invert: f64, shape: Shape, length: f64) -> Self {
        assert!(
            invert.is_finite() && length.is_finite() && length > 0.0,
            "invalid shaped conduit"
        );
        let knots = shape.knots();
        let n = knots.len();
        let mut at = Vec::with_capacity(n);
        let (mut big_p, mut big_q, mut p, mut q, mut w_left) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for k in 0..n {
            let h = knots[k];
            let a = shape.area(h);
            if k > 0 {
                // Advance P, Q over piece k − 1 to h.
                let (a0, _, _, p0, q0, w0, rising) = at[k - 1];
                let dh = h - knots[k - 1];
                if rising {
                    big_p += (p0 - w0) * dh + a - a0;
                    big_q += q0 * dh;
                } else {
                    big_p += p0 * dh;
                    big_q += (q0 + w0) * dh - (a - a0);
                }
                w_left = shape.width_on(k - 1, h);
                if rising {
                    p = p0 + (w_left - w0);
                } else {
                    q = q0 + (w0 - w_left);
                }
            }
            // The jump to the width just above the knot (zero above full).
            let w_right = if k + 1 < n { shape.width_on(k, h) } else { 0.0 };
            if w_right >= w_left {
                p += w_right - w_left;
            } else {
                q += w_left - w_right;
            }
            let rising = k + 1 < n && shape.width_on(k, knots[k + 1]) >= w_right;
            at.push((a, big_p, big_q, p, q, w_right, rising));
        }
        Self {
            invert,
            shape,
            length,
            knots,
            at,
        }
    }

    /// The knot at or below depth `h ≥ 0`: the last one above full.
    fn piece(&self, h: f64) -> usize {
        self.knots.partition_point(|&k| k <= h).saturating_sub(1)
    }

    /// `(P, Q, p, q)` per unit length at depth `h`.
    fn eval(&self, h: f64) -> (f64, f64, f64, f64) {
        if h < 0.0 {
            return (0.0, 0.0, 0.0, 0.0);
        }
        let k = self.piece(h);
        let (a0, big_p, big_q, p, q, w0, rising) = self.at[k];
        let dh = h - self.knots[k];
        if k + 1 == self.knots.len() {
            // At or above full: W = 0, so P and Q both grow at the full slopes.
            return (big_p + p * dh, big_q + q * dh, p, q);
        }
        let (a, w) = (self.shape.area(h), self.shape.width_on(k, h));
        if rising {
            (
                big_p + (p - w0) * dh + a - a0,
                big_q + q * dh,
                p + w - w0,
                q,
            )
        } else {
            (
                big_p + p * dh,
                big_q + (q + w0) * dh - (a - a0),
                p,
                q + w0 - w,
            )
        }
    }

    pub(crate) fn volume(&self, eta: f64) -> f64 {
        self.length * self.shape.area(eta - self.invert)
    }

    pub(crate) fn p(&self, eta: f64) -> f64 {
        self.length * self.eval(eta - self.invert).0
    }

    pub(crate) fn q(&self, eta: f64) -> f64 {
        self.length * self.eval(eta - self.invert).1.max(0.0)
    }

    /// `(V, P, Q)`, as [`Self::volume`], [`Self::p`] and [`Self::q`] compute them.
    pub(crate) fn vpq(&self, eta: f64) -> (f64, f64, f64) {
        let h = eta - self.invert;
        let (big_p, big_q, _, _) = self.eval(h);
        (
            self.length * self.shape.area(h),
            self.length * big_p,
            self.length * big_q.max(0.0),
        )
    }

    pub(crate) fn p_slope(&self, eta: f64) -> f64 {
        self.length * self.eval(eta - self.invert).2
    }

    pub(crate) fn q_slope(&self, eta: f64) -> f64 {
        self.length * self.eval(eta - self.invert).3.max(0.0)
    }

    pub(crate) fn slope(&self, eta: f64) -> f64 {
        let (_, _, p, q) = self.eval(eta - self.invert);
        self.length * (p - q)
    }

    /// `(p, q)`, as [`Self::p_slope`] and [`Self::q_slope`] compute them.
    pub(crate) fn pq_slope(&self, eta: f64) -> (f64, f64) {
        let (_, _, p, q) = self.eval(eta - self.invert);
        (self.length * p, self.length * q.max(0.0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The power-law perimeter against a chord sum of 400,000 chords along the curve, whose
    /// own error is far below the bound, for exponents from 0.1 to 10.
    #[test]
    fn power_perimeter_is_accurate() {
        let (w, yf) = (6.0, 2.0);
        let mut worst = 0.0_f64;
        for e in [0.1_f64, 0.25, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0] {
            let m = 1.0 / e;
            for h in [0.01, 0.3, 1.0, 2.0] {
                let n = 400_000;
                let q = (1.0 / m).max(1.0);
                let point = |i: usize| {
                    #[allow(clippy::cast_precision_loss)]
                    let tau = i as f64 / n as f64;
                    let y = h * tau.powf(q);
                    (0.5 * w * (y / yf).powf(m), y)
                };
                let mut s = 0.0;
                let mut prev = point(0);
                for i in 1..=n {
                    let p = point(i);
                    s += (p.0 - prev.0).hypot(p.1 - prev.1);
                    prev = p;
                }
                let ours = power_perimeter(w, yf, m, h);
                worst = worst.max((ours - 2.0 * s).abs() / ours);
            }
        }
        assert!(worst < 3e-8, "{worst:e}");
    }

    /// `width` is the derivative of `area`: the area equals the integral of the width
    /// (composite Simpson on each piece), for every kind of shape.
    #[test]
    fn width_integrates_to_area() {
        let shapes = [
            Shape::rect_triangular(3.0, 2.0, 0.7),
            Shape::rect_round(3.0, 2.0, 1.4),
            Shape::mod_basket(3.0, 2.0, 1.2),
            Shape::filled_circular(2.0, 0.3),
            Shape::filled_circular(2.0, 1.4),
            Shape::parabolic(2.0, 5.0),
            Shape::power(2.0, 5.0, 0.4),
            Shape::power(2.0, 5.0, 3.0),
            Shape::tabulated(ShapeKind::Egg, 2.0),
            Shape::tabulated(ShapeKind::Gothic, 2.0),
            Shape::ellipse_or_arch(ShapeKind::Arch, 2.0, 3.0),
            Shape::standard_size(ShapeKind::VertEllipse, 4),
            Shape::custom(2.0, &[(0.0, 0.2), (0.3, 1.0), (0.5, 1.1), (0.9, 0.4)]),
            Shape::custom(1.5, &[(0.2, 0.6), (0.7, 0.8), (1.4, 0.0)]),
        ];
        for s in shapes {
            let s = s.expect("valid");
            let knots = s.knots();
            let mut integral = 0.0;
            for k in 0..knots.len() - 1 {
                let (a, b) = (knots[k], knots[k + 1]);
                let n = 20_000;
                let dh = (b - a) / f64::from(n);
                let mut sum = s.width_on(k, a) + s.width_on(k, b);
                for i in 1..n {
                    let w = s.width_on(k, a + f64::from(i) * dh);
                    sum += if i % 2 == 1 { 4.0 } else { 2.0 } * w;
                }
                integral += sum * dh / 3.0;
                // Square-root endpoints of circular arcs limit Simpson's accuracy.
                let rel = (integral - s.area(b)).abs() / s.full_area();
                assert!(rel < 1e-6, "{:?} to knot {}: {rel:e}", s.kind(), k + 1);
            }
        }
    }

    /// Every EPA SWMM table this module interpolates with `lookup` keeps its quadratic
    /// branch positive over the first two intervals, so `width_on` (which differentiates
    /// that branch) is the derivative of `area` there.
    #[test]
    fn quadratic_branch_is_positive() {
        for tab in [
            &t::A_EGG[..],
            &t::A_HORSESHOE,
            &t::A_BASKETHANDLE,
            &t::A_HORIZ_ELLIPSE,
            &t::A_VERT_ELLIPSE,
            &t::A_ARCH,
        ] {
            #[allow(clippy::cast_precision_loss)]
            let dl = 1.0 / (tab.len() - 1) as f64;
            for i in 0..2_u32 {
                let i_ = i as usize;
                let c = 0.5 * tab[i_] - tab[i_ + 1] + 0.5 * tab[i_ + 2];
                for j in 1..1000_u32 {
                    let x = (f64::from(i) + f64::from(j) / 1000.0) * dl;
                    let (x0, x1) = (f64::from(i) * dl, f64::from(i + 1) * dl);
                    let y = tab[i_] + (x - x0) * (tab[i_ + 1] - tab[i_]) / dl;
                    assert!(y + (x - x0) * (x - x1) / (dl * dl) * c > 0.0);
                }
            }
        }
    }

    #[test]
    fn custom_area_integral_matches_quadrature() {
        // A ledge, a widening and a narrowing piece, and a curve that starts above the invert.
        let shapes = [
            Shape::custom(2.0, &[(0.0, 0.2), (0.3, 1.0), (0.5, 1.1), (0.9, 0.4)]).expect("ok"),
            Shape::custom(1.5, &[(0.2, 0.6), (0.7, 0.8), (1.4, 0.0)]).expect("ok"),
            Shape::custom(1.0, &[(0.0, 0.5), (0.4, 0.5), (0.4, 1.0), (1.0, 0.2)]).expect("ok"),
        ];
        for (case, s) in shapes.iter().enumerate() {
            let full = s.depth();
            let scale = s.full_area().max(1.0);
            for i in 0..=20 {
                let h = full * f64::from(i) / 17.0;
                for j in 0..=8 {
                    let lo = h * f64::from(j) / 8.0;
                    let hi = h + 0.3 * full;
                    let exact = s.area_integral(lo, hi).expect("custom");
                    let mut edges = vec![lo];
                    edges.extend(s.knots().into_iter().filter(|&k| k > lo && k < hi));
                    edges.push(hi);
                    let quad: f64 = edges
                        .windows(2)
                        .map(|e| {
                            crate::adaptive_gauss8(&|y| s.area(y), e[0], e[1], 1e-14 * scale, 40)
                        })
                        .sum();
                    assert!(
                        (exact - quad).abs() < 1e-12 * scale * (hi - lo + 1e-3),
                        "case {case}: integral {lo}..{hi}: {exact} vs {quad}"
                    );
                }
            }
        }
    }

    #[test]
    fn custom_rectangle_and_trapezoid_are_exact() {
        // A CUSTOM rectangle is RECT_CLOSED: area, wetted perimeter with the lid when full,
        // and width, exactly.
        let s = Shape::custom(2.0, &[(0.0, 0.75), (1.0, 0.75)]).expect("valid");
        for h in [0.0, 0.3, 1.0, 1.999, 2.0] {
            assert!((s.area(h) - 1.5 * h).abs() < 1e-12, "area at {h}");
            let p = if h <= 0.0 {
                0.0
            } else {
                1.5 + 2.0 * h + if h >= 2.0 { 1.5 } else { 0.0 }
            };
            assert!((s.perimeter(h) - p).abs() < 1e-12, "perimeter at {h}");
        }
        assert!((s.width(1.0) - 1.5).abs() < 1e-12);
        // A trapezoid widening from 1 m to 3 m over 2 m: each side rises 1 m per 0.5 m out.
        let s = Shape::custom(2.0, &[(0.0, 0.5), (1.0, 1.5)]).expect("valid");
        let h = 0.8;
        assert!((s.area(h) - 0.5 * (1.0 + 1.0 + h) * h).abs() < 1e-12);
        assert!((s.perimeter(h) - (1.0 + 2.0 * h * 1.25_f64.sqrt())).abs() < 1e-12);
    }

    #[test]
    fn custom_polygon_converges_to_its_circle() {
        // A 400-sided inscribed polygon of a 1.2 m circle, given as a SHAPE curve: area and
        // wetted perimeter approach the circle's at second order.
        let n = 400;
        let pts: Vec<(f64, f64)> = (0..=n)
            .map(|i| {
                let t = std::f64::consts::PI * f64::from(i) / f64::from(n);
                let y = 0.5 * (1.0 - t.cos());
                (y, t.sin())
            })
            .collect();
        let s = Shape::custom(1.2, &pts).expect("valid");
        for h in [0.1, 0.6, 1.1] {
            let (a, p) = (circle_area(1.2, h), circle_perimeter(1.2, h));
            assert!((s.area(h) - a).abs() / a < 1e-4, "area at {h}");
            assert!((s.perimeter(h) - p).abs() / p < 1e-4, "perimeter at {h}");
        }
    }

    #[test]
    fn custom_curve_edges_follow_epa_swmm_or_are_refused() {
        // Starting above the invert: a zero width at depth 0 is added (shape.c).
        let s = Shape::custom(1.0, &[(0.5, 1.0), (1.0, 1.0)]).expect("valid");
        assert!((s.area(0.5) - 0.25).abs() < 1e-12);
        // Ending below full: the last width holds to full.
        let s = Shape::custom(1.0, &[(0.0, 1.0), (0.5, 1.0)]).expect("valid");
        assert!((s.full_area() - 1.0).abs() < 1e-12);
        // Crossing full: cut where the polyline crosses it.
        let s = Shape::custom(1.0, &[(0.0, 0.0), (2.0, 2.0)]).expect("valid");
        assert!((s.full_area() - 0.5).abs() < 1e-12);
        for bad in [
            vec![],
            vec![(1.0, 1.0)],
            vec![(0.0, 1.0), (0.5, -1.0)],
            vec![(0.5, 1.0), (0.2, 1.0)],
            vec![(0.0, 0.0), (1.0, 0.0)],
            vec![(0.0, f64::NAN)],
        ] {
            assert!(Shape::custom(1.0, &bad).is_err(), "{bad:?}");
        }
        assert!(Shape::custom(0.0, &[(0.0, 1.0)]).is_err());
    }
    /// A transect's tabulated area, top width and area integral (spec 3.3, 4.2) agree with
    /// the slice-by-slice polyline at every depth, on random transects: area and width to
    /// round-off, the integral to the adaptive quadrature's tolerance.
    #[test]
    fn transect_tables_match_its_slices() {
        let mut rng = inundate_testkit::Rng::new(91);
        for case in 0..200 {
            let m = 3 + rng.index(12);
            let mut x = 0.0;
            let pts: Vec<(f64, f64)> = (0..m)
                .map(|_| {
                    x += rng.range(0.0, 5.0);
                    (x, rng.range(0.0, 4.0))
                })
                .collect();
            let Ok(s) = Shape::transect(&pts, 0.05, 0.05, 0.03, (0.0, x), 0.0) else {
                continue;
            };
            let t = s.transect.as_ref().expect("transect");
            let slices = |h: f64| -> (f64, f64) {
                (0..t.n.len()).fold((0.0, 0.0), |(a, w), k| {
                    let (wk, ak, _) = t.slice(k, h);
                    (a + ak, w + wk)
                })
            };
            let full = s.depth();
            for i in 0..=40 {
                let h = full * f64::from(i) / 40.0 * 0.999_999;
                let (a, w) = slices(h);
                let scale = s.full_area().max(1.0);
                assert!(
                    (t.area(h) - a).abs() < 1e-12 * scale,
                    "case {case}: area at {h}"
                );
                if h > 0.0 {
                    assert!(
                        (s.width(h) - w).abs() < 1e-10 * (1.0 + w),
                        "case {case}: width at {h}: {} vs {w}",
                        s.width(h)
                    );
                }
                for j in 0..=8 {
                    let lo = h * f64::from(j) / 8.0;
                    let hi = h + 0.3 * full;
                    let exact = s.area_integral(lo, hi).expect("transect");
                    // Gauss–Legendre between the knots, as `Section::mean_area` did before.
                    let mut edges = vec![lo];
                    edges.extend(s.knots().into_iter().filter(|&k| k > lo && k < hi));
                    edges.push(hi);
                    let quad: f64 = edges
                        .windows(2)
                        .map(|e| {
                            crate::adaptive_gauss8(&|y| s.area(y), e[0], e[1], 1e-14 * scale, 40)
                        })
                        .sum();
                    assert!(
                        (exact - quad).abs() < 1e-9 * scale * (hi - lo + 1e-3),
                        "case {case}: integral {lo}..{hi}: {exact} vs {quad}"
                    );
                }
            }
        }
    }

    /// A transect with one n is its polyline: a trapezoid transect (2 m bottom, 1:1 sides,
    /// 2 m deep) has the trapezoid's area, width, perimeter and hydraulic radius at every
    /// depth, and a meander factor scales only the conduit's n.
    #[test]
    fn transect_with_one_n_is_its_polyline() {
        let pts = [(0.0, 12.0), (2.0, 10.0), (4.0, 10.0), (6.0, 12.0)];
        let s = Shape::transect(&pts, 0.0, 0.0, 0.03, (0.0, 6.0), 1.44).expect("valid");
        assert!(s.is_open());
        assert!((s.roughness().expect("n") - 0.03 * 1.2).abs() < 1e-15);
        assert!((s.depth() - 2.0).abs() < 1e-15);
        for h in [0.0, 0.1, 0.7, 1.0, 1.5, 1.999] {
            let (a, w, p) = (h * (2.0 + h), 2.0 + 2.0 * h, 2.0 + 2.0 * h * 2_f64.sqrt());
            assert!((s.area(h) - a).abs() < 1e-12, "area at {h}");
            assert!((s.width(h) - w).abs() < 1e-12, "width at {h}");
            if h > 0.0 {
                assert!((s.perimeter(h) - p).abs() < 1e-12, "perimeter at {h}");
                assert!((s.hydraulic_radius(h) - a / p).abs() < 1e-12, "R at {h}");
            }
        }
        // The volume function: L A, with slope L W.
        let v = s.volume_fn(10.0, 5.0);
        for h in [0.3, 1.2] {
            assert!((v.volume(10.0 + h) - 5.0 * s.area(h)).abs() < 1e-12);
            assert!((v.slope(10.0 + h) - 5.0 * s.width(h)).abs() < 1e-12);
        }
    }

    /// Composite conveyance: a 4 m channel 1 m deep (n 0.03) between 10 m flood plains
    /// (n 0.06 left, 0.08 right). Above the banks, `K` is the sum of the three subsections'
    /// `(1/n) A R^(2/3)`, with the channel's perimeter ending at the bank stations; below
    /// them, the channel alone.
    #[test]
    fn transect_conveyance_sums_its_subsections() {
        let pts = [
            (0.0, 2.0),
            (0.0, 1.0),
            (10.0, 1.0),
            (10.0, 0.0),
            (14.0, 0.0),
            (14.0, 1.0),
            (24.0, 1.0),
            (24.0, 2.0),
        ];
        let s = Shape::transect(&pts, 0.06, 0.08, 0.03, (10.0, 14.0), 0.0).expect("valid");
        let n = 0.03;
        let k_of = |a: f64, p: f64, n: f64| a * (a / p).powf(2.0 / 3.0) / n;
        // Below the banks: a 4 m rectangle.
        let h = 0.6;
        let (a, p) = (4.0 * h, 4.0 + 2.0 * h);
        let r = s.hydraulic_radius(h);
        assert!((s.area(h) - a).abs() < 1e-12);
        assert!((a * r.powf(2.0 / 3.0) / n - k_of(a, p, n)).abs() < 1e-9 * k_of(a, p, n));
        // Above them: left plain, channel, right plain.
        let h = 1.5;
        let d = h - 1.0;
        let k = k_of(10.0 * d, 10.0 + d, 0.06)
            + k_of(4.0 * h, 4.0 + 2.0, n)
            + k_of(10.0 * d, 10.0 + d, 0.08);
        let a = 4.0 * h + 20.0 * d;
        assert!((s.area(h) - a).abs() < 1e-12);
        assert!((s.width(h) - 24.0).abs() < 1e-12);
        let r = s.hydraulic_radius(h);
        assert!((a * r.powf(2.0 / 3.0) / n - k).abs() < 1e-9 * k, "K");
        // The flood plains' ledges are knots, and the width jumps there.
        assert!((s.width(1.0 - 1e-9) - 4.0).abs() < 1e-12);
        assert!((s.width(1.0) - 24.0).abs() < 1e-12);
    }

    /// A dry station splits the flow: two 2 m channels, each 1 m deep, either side of a hump
    /// 0.5 m high, flowing as two subsections until the hump is covered; and a bank between
    /// two stations becomes a station.
    #[test]
    fn transect_splits_at_dry_stations_and_banks() {
        let pts = [
            (0.0, 1.0),
            (0.0, 0.0),
            (2.0, 0.0),
            (2.0, 0.5),
            (2.0, 0.0),
            (4.0, 0.0),
            (4.0, 1.0),
        ];
        let s = Shape::transect(&pts, 0.0, 0.0, 0.02, (0.0, 4.0), 0.0).expect("valid");
        let k_of = |a: f64, p: f64| a * (a / p).powf(2.0 / 3.0) / 0.02;
        let h = 0.3;
        let one = k_of(2.0 * h, 2.0 + 2.0 * h);
        let r = s.hydraulic_radius(h);
        let k = s.area(h) * r.powf(2.0 / 3.0) / 0.02;
        assert!((k - 2.0 * one).abs() < 1e-9 * one, "two channels");
        // Above the hump, one section whose perimeter includes both faces of the hump.
        let h = 0.8;
        let r = s.hydraulic_radius(h);
        let k = s.area(h) * r.powf(2.0 / 3.0) / 0.02;
        let whole = k_of(4.0 * h, 4.0 + 2.0 * h + 1.0);
        assert!((k - whole).abs() < 1e-9 * whole, "one channel");
        // A sloping bed with banks at 1 m and 3 m, between its stations: the overbanks take
        // their own n from the bank on, as if the banks were stations.
        let v = [(0.0, 1.0), (2.0, 0.0), (4.0, 1.0)];
        let a = Shape::transect(&v, 0.05, 0.05, 0.02, (1.0, 3.0), 0.0).expect("valid");
        let b = Shape::transect(
            &[(0.0, 1.0), (1.0, 0.5), (2.0, 0.0), (3.0, 0.5), (4.0, 1.0)],
            0.05,
            0.05,
            0.02,
            (1.0, 3.0),
            0.0,
        )
        .expect("valid");
        for h in [0.3, 0.7, 0.95] {
            assert!((a.area(h) - b.area(h)).abs() < 1e-12);
            assert!((a.hydraulic_radius(h) - b.hydraulic_radius(h)).abs() < 1e-12);
        }
        assert!(
            a.hydraulic_radius(0.7)
                != Shape::transect(&v, 0.0, 0.0, 0.02, (1.0, 3.0), 0.0)
                    .expect("valid")
                    .hydraulic_radius(0.7)
        );
    }
}

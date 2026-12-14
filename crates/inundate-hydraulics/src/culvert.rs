//! Culvert inlet control (design spec 6.1), ported from EPA SWMM 5.2.4 `culvert.c` (public
//! domain): the FHWA HDS-5 inlet-control equations for EPA SWMM's 57 culvert codes. A culvert
//! conduit's flow from its inlet cannot exceed the flow its inlet passes at the headwater
//! depth, `Q_ic(d)`. The law is tabulated once, as a rising piecewise-linear rating of the
//! inlet depth, which the step solves exactly as it solves a depth pump.

use crate::section::brent_root;
use inundate_geom::Section;

/// Metres per foot. The FHWA equations, as EPA SWMM evaluates them, are in US units (their
/// unit constant `K_u` is 1), so they are evaluated in feet and converted.
const FT: f64 = 0.3048;

/// `g` in ft/s², from Inundate's standard gravity (EPA SWMM uses 32.2).
const G_FT: f64 = crate::step::STANDARD_GRAVITY / FT;

/// The largest code in EPA SWMM's table.
pub const MAX_CULVERT_CODE: u32 = 57;

/// EPA SWMM's `Params` (culvert.c): equation form, `K`, `M`, `c`, `Y` for each code, from
/// FHWA HDS-5 (2001; Schall et al. 2012, Appendix A).
#[rustfmt::skip]
const PARAMS: [(u8, f64, f64, f64, f64); 58] = [
    (0, 0.0, 0.0, 0.0, 0.00), // 0
    // Circular concrete
    (1, 0.0098, 2.00, 0.0398, 0.67), // 1: Square edge w/headwall
    (1, 0.0018, 2.00, 0.0292, 0.74), // 2: Groove end w/headwall
    (1, 0.0045, 2.00, 0.0317, 0.69), // 3: Groove end projecting
    // Circular Corrugated Metal Pipe
    (1, 0.0078, 2.00, 0.0379, 0.69), // 4: Headwall
    (1, 0.0210, 1.33, 0.0463, 0.75), // 5: Mitered to slope
    (1, 0.0340, 1.50, 0.0553, 0.54), // 6: Projecting
    // Circular Pipe, Beveled Ring Entrance
    (1, 0.0018, 2.50, 0.0300, 0.74), // 7: Beveled ring, 45 deg bevels
    (1, 0.0018, 2.50, 0.0243, 0.83), // 8: Beveled ring, 33.7 deg bevels
    // Rectangular Box with Flared Wingwalls
    (1, 0.026, 1.0, 0.0347, 0.81), // 9: 30-75 deg. wingwall flares
    (1, 0.061, 0.75, 0.0400, 0.80), // 10: 90 or 15 deg. wingwall flares
    (1, 0.061, 0.75, 0.0423, 0.82), // 11: 0 deg. wingwall flares (striaght sides)
    // Rectanglar Box with Flared Wingwalls & Top Edge Bevel
    (2, 0.510, 0.667, 0.0309, 0.80), // 12: 45 deg. flare; 0.43D top edge bevel
    (2, 0.486, 0.667, 0.0249, 0.83), // 13: 18-33.7 deg flare; 0.083D top edge bevel
    // Rectangular Box; 90-deg Headwall; Chamfered or Beveled Inlet Edges
    (2, 0.515, 0.667, 0.0375, 0.79), // 14: chamfered 3/4-in
    (2, 0.495, 0.667, 0.0314, 0.82), // 15: beveled 1/2-in/ft at 45 deg (1:1)
    (2, 0.486, 0.667, 0.0252, 0.865), // 16: beveled 1-in/ft at 33.7 deg (1:1.5)
    // Rectangular Box; Skewed Headwall; Chamfered or Beveled Inlet Edges
    (2, 0.545, 0.667, 0.04505, 0.73), // 17: 3/4" chamfered edge, 45 deg skewed headwall
    (2, 0.533, 0.667, 0.0425, 0.705), // 18: 3/4" chamfered edge, 30 deg skewed headwall
    (2, 0.522, 0.667, 0.0402, 0.68), // 19: 3/4" chamfered edge, 15 deg skewed headwall
    (2, 0.498, 0.667, 0.0327, 0.75), // 20: 45 deg beveled edge, 10-45 deg skewed headwall
    // Rectangular box, Non-offset Flared Wingwalls; 3/4" Chamfer at Top of Inlet
    (2, 0.497, 0.667, 0.0339, 0.803), // 21: 45 deg (1:1) wingwall flare
    (2, 0.493, 0.667, 0.0361, 0.806), // 22: 18.4 deg (3:1) wingwall flare
    (2, 0.495, 0.667, 0.0386, 0.71), // 23: 18.4 deg (3:1) wingwall flare, 30 deg inlet skew
    // Rectangular box, Offset Flared Wingwalls, Beveled Edge at Inlet Top
    (2, 0.497, 0.667, 0.0302, 0.835), // 24: 45 deg (1:1) flare, 0.042D top edge bevel
    (2, 0.495, 0.667, 0.0252, 0.881), // 25: 33.7 deg (1.5:1) flare, 0.083D top edge bevel
    (2, 0.493, 0.667, 0.0227, 0.887), // 26: 18.4 deg (3:1) flare, 0.083D top edge bevel
    // Corrugated Metal Box
    (1, 0.0083, 2.00, 0.0379, 0.69), // 27: 90 deg headwall
    (1, 0.0145, 1.75, 0.0419, 0.64), // 28: Thick wall projecting
    (1, 0.0340, 1.50, 0.0496, 0.57), // 29: Thin wall projecting
    // Horizontal Ellipse Concrete
    (1, 0.0100, 2.00, 0.0398, 0.67), // 30: Square edge w/headwall
    (1, 0.0018, 2.50, 0.0292, 0.74), // 31: Grooved end w/headwall
    (1, 0.0045, 2.00, 0.0317, 0.69), // 32: Grooved end projecting
    // Vertical Ellipse Concrete
    (1, 0.0100, 2.00, 0.0398, 0.67), // 33: Square edge w/headwall
    (1, 0.0018, 2.50, 0.0292, 0.74), // 34: Grooved end w/headwall
    (1, 0.0095, 2.00, 0.0317, 0.69), // 35: Grooved end projecting
    // Pipe Arch, 18" Corner Radius, Corrugated Metal
    (1, 0.0083, 2.00, 0.0379, 0.69), // 36: 90 deg headwall
    (1, 0.0300, 1.00, 0.0463, 0.75), // 37: Mitered to slope
    (1, 0.0340, 1.50, 0.0496, 0.57), // 38: Projecting
    // Pipe Arch, 18" Corner Radius, Corrugated Metal
    (1, 0.0300, 1.50, 0.0496, 0.57), // 39: Projecting
    (1, 0.0088, 2.00, 0.0368, 0.68), // 40: No bevels
    (1, 0.0030, 2.00, 0.0269, 0.77), // 41: 33.7 deg bevels
    // Pipe Arch, 31" Corner Radius, Corrugated Metal
    (1, 0.0300, 1.50, 0.0496, 0.57), // 42: Projecting
    (1, 0.0088, 2.00, 0.0368, 0.68), // 43: No bevels
    (1, 0.0030, 2.00, 0.0269, 0.77), // 44: 33.7 deg. bevels
    // Arch, Corrugated Metal
    (1, 0.0083, 2.00, 0.0379, 0.69), // 45: 90 deg headwall
    (1, 0.0300, 1.00, 0.0473, 0.75), // 46: Mitered to slope
    (1, 0.0340, 1.50, 0.0496, 0.57), // 47: Thin wall projecting
    // Circular Culvert
    (2, 0.534, 0.555, 0.0196, 0.90), // 48: Smooth tapered inlet throat
    (2, 0.519, 0.640, 0.0210, 0.90), // 49: Rough tapered inlet throat
    // Elliptical Inlet Face
    (2, 0.536, 0.622, 0.0368, 0.83), // 50: Tapered inlet, beveled edges
    (2, 0.5035, 0.719, 0.0478, 0.80), // 51: Tapered inlet, square edges
    (2, 0.547, 0.800, 0.0598, 0.75), // 52: Tapered inlet, thin edge projecting
    // Rectangular
    (2, 0.475, 0.667, 0.0179, 0.97), // 53: Tapered inlet throat
    // Rectangular Concrete
    (2, 0.560, 0.667, 0.0446, 0.85), // 54: Side tapered, less favorable edges
    (2, 0.560, 0.667, 0.0378, 0.87), // 55: Side tapered, more favorable edges
    // Rectangular Concrete
    (2, 0.500, 0.667, 0.0446, 0.65), // 56: Slope tapered, less favorable edges
    (2, 0.500, 0.667, 0.0378, 0.71), // 57: Slope tapered, more favorable edges
];

/// The table's first depth after zero, in full depths.
const FIRST_DEPTH: f64 = 1e-5;
/// Ratio between successive depths of the table, except across the (linear) transition.
const RATIO: f64 = 1.01;
/// The table reaches this many full depths; above it the last segment continues.
const TOP_DEPTHS: f64 = 1000.0;

/// A culvert's inlet-control rating `Q_ic(d)`, in SI, for all its barrels (spec 6.1).
#[derive(Debug, Clone, PartialEq)]
pub struct InletControl {
    /// EPA SWMM's culvert code, 1 to 57.
    pub code: u32,
    /// `(depth above the inlet invert, flow)`, depth increasing from 0 and flow
    /// non-decreasing; linear between points, and the last segment continued above.
    pub table: Vec<(f64, f64)>,
    /// [`InletControl::hinges`] at scale 1, with the inlet it was built for: built on first
    /// use and kept, so each step only scales it.
    unit: UnitHinges,
}

/// A computed-once value that depends only on the rest of the rating, so it takes no part in
/// equality.
#[derive(Debug, Clone, Default)]
struct UnitHinges(std::sync::OnceLock<(f64, inundate_geom::Hinges)>);

impl PartialEq for UnitHinges {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl InletControl {
    /// The rating for culvert `code` on `section` (barrels included) at conduit `slope`
    /// (drop over length). `None` for code 0 or above 57, which EPA SWMM ignores
    /// (`culvert_getInflow`).
    ///
    /// # Errors
    ///
    /// If the law does not rise with the headwater for this section.
    pub fn new(code: u32, section: &Section, slope: f64) -> Result<Option<Self>, String> {
        if code == 0 || code > MAX_CULVERT_CODE {
            return Ok(None);
        }
        let (one, barrels) = section.barrel();
        let law = Law::new(code, one, slope);
        let d = law.y_full;
        let (y1, y2) = (0.95 * d, law.y2);
        // Geometric spacing: the interpolation error is then a fixed fraction of the flow,
        // down to FIRST_DEPTH. The transition is linear: its two ends suffice.
        let mut depths = vec![0.0];
        let mut y = FIRST_DEPTH * d;
        while y < y1 {
            depths.push(y);
            y *= RATIO;
        }
        // Form 1's kink, where the critical depth reaches the headwater, is a table point.
        // So is a mitered inlet's threshold, `h/D + scf = 0`, below which it passes nothing.
        if let Some(k) = law.kink() {
            depths.push(k);
        }
        // The flow rises from it as from zero depth, so it is refined as zero depth is.
        if law.form == 1 && law.scf < 0.0 && -law.scf < 0.95 {
            let h0 = -law.scf * d;
            depths.push(h0);
            let mut e = FIRST_DEPTH * d;
            while h0 + e < y1 {
                depths.push(h0 + e);
                e *= RATIO;
            }
        }
        depths.sort_by(f64::total_cmp);
        depths.dedup();
        let mut y = y2;
        depths.push(y1);
        while y < TOP_DEPTHS * d {
            depths.push(y);
            y *= RATIO;
        }
        depths.push(TOP_DEPTHS * d);
        let scale = f64::from(barrels) * FT * FT * FT;
        let mut table = Vec::with_capacity(depths.len());
        for h in depths {
            let q = scale * law.flow(h);
            if let Some(&(_, last)) = table.last()
                && q < last
            {
                return Err(format!(
                    "culvert code {code}: inlet-control flow falls from {last} to {q} m³/s at \
                     {} m of headwater",
                    h * FT
                ));
            }
            table.push((h * FT, q));
        }
        Ok(Some(Self {
            code,
            table,
            unit: UnitHinges::default(),
        }))
    }

    /// `Q_ic` at inlet depth `d` (m) and its slope: zero for `d ≤ 0`, linear between the
    /// table's points, the last segment continued above.
    #[must_use]
    pub fn rate(&self, d: f64) -> (f64, f64) {
        let t = &self.table;
        if d <= 0.0 {
            return (0.0, 0.0);
        }
        let k = t.partition_point(|&(x, _)| x <= d).clamp(1, t.len() - 1);
        let ((x0, q0), (x1, q1)) = (t[k - 1], t[k]);
        let s = (q1 - q0) / (x1 - x0);
        (q0 + s * (d - x0), s)
    }

    /// `scale · Q_ic(η − inlet)` as hinges in `η`, for the inlet's volume function: the
    /// rating's hinges at scale 1, built once for the inlet, times `scale > 0`.
    #[must_use]
    pub fn hinges(&self, inlet: f64, scale: f64) -> inundate_geom::Hinges {
        let (at, unit) = self.unit.0.get_or_init(|| (inlet, self.unit_hinges(inlet)));
        if at.to_bits() == inlet.to_bits() {
            unit.scaled(scale)
        } else {
            self.unit_hinges(inlet).scaled(scale)
        }
    }

    /// `Q_ic(η − inlet)` as hinges in `η`.
    fn unit_hinges(&self, inlet: f64) -> inundate_geom::Hinges {
        let mut segs: Vec<(f64, f64)> = self
            .table
            .windows(2)
            .map(|w| {
                (
                    inlet + w[0].0,
                    ((w[1].1 - w[0].1) / (w[1].0 - w[0].0)).max(0.0),
                )
            })
            .collect();
        // Levels that coincide after adding the inlet (far above sea level) are merged.
        segs.dedup_by(|b, a| b.0 <= a.0);
        inundate_geom::Hinges::new(&segs)
    }
}

/// One barrel's inlet-control law in feet and cfs (EPA SWMM `culvert.c`).
struct Law<'a> {
    one: &'a Section,
    form: u8,
    k: f64,
    m: f64,
    c: f64,
    y: f64,
    /// Full depth, ft.
    y_full: f64,
    /// `A_full √D`, ft^(5/2).
    ad: f64,
    /// Slope correction: `−7 S` for mitered inlets (codes 5, 37, 46), `0.5 S` otherwise.
    scf: f64,
    /// Depth from which the inlet is submerged, ft (FHWA's `Q/(A D^0.5) > 4`).
    y2: f64,
}

impl<'a> Law<'a> {
    fn new(code: u32, one: &'a Section, slope: f64) -> Self {
        let (form, k, m, c, y) = PARAMS[code as usize];
        let y_full = one.depth() / FT;
        let ad = one.area(one.depth()) / (FT * FT) * y_full.sqrt();
        // FHWA HDS-5 subtracts 0.5 S on the right of both forms, and adds 0.7 S for an inlet
        // mitered to the slope. EPA SWMM uses −7 S for the mitered codes, ten times FHWA's
        // correction (spec 8, part 3); Inundate uses FHWA's.
        let scf = match code {
            5 | 37 | 46 => -0.7 * slope,
            _ => 0.5 * slope,
        };
        let y2 = y_full * (16.0 * c + y - scf);
        Self {
            one,
            form,
            k,
            m,
            c,
            y,
            y_full,
            ad,
            scf,
            y2,
        }
    }

    /// Area and width at depth `y` ft, in ft² and ft.
    fn geometry(&self, y: f64) -> (f64, f64) {
        (
            self.one.area(y * FT) / (FT * FT),
            self.one.top_width(y * FT) / FT,
        )
    }

    /// The inlet-control flow at headwater depth `h` ft, cfs (`culvert_getInflow`).
    fn flow(&self, h: f64) -> f64 {
        let y1 = 0.95 * self.y_full;
        if h <= 0.0 {
            0.0
        } else if h >= self.y2 {
            self.submerged(h)
        } else if h <= y1 {
            self.unsubmerged(h)
        } else {
            // getTransitionFlow: linear between the two limits.
            let (q1, q2) = (self.unsubmerged(y1), self.submerged(self.y2));
            q1 + (q2 - q1) * (h - y1) / (self.y2 - y1)
        }
    }

    /// Form 1's kink: the headwater `h` below which its equation has no root up to `h`, so
    /// that the flow is the critical flow at `h` (`form1`). There the residual at `y_c = h`,
    /// `scf − y_h/(2D) − K (Q_c(h)/(A D^0.5))^M`, which falls as `h` rises, crosses zero.
    fn kink(&self) -> Option<f64> {
        if self.form != 1 || self.scf <= 0.0 {
            return None;
        }
        let at = |h: f64| {
            let (a, w) = self.geometry(h);
            if a <= 0.0 || w <= 0.0 {
                return self.scf;
            }
            let yh = a / w;
            let q = a * (G_FT * yh).sqrt();
            self.scf - yh / 2.0 / self.y_full - self.k * (q / self.ad).powf(self.m)
        };
        let (lo, hi) = (FIRST_DEPTH * self.y_full, 0.95 * self.y_full);
        let (f_lo, f_hi) = (at(lo), at(hi));
        (f_lo > 0.0 && f_hi < 0.0).then(|| brent_root(at, lo, hi, f_lo, f_hi, 1e-14 * self.y_full))
    }

    /// `getUnsubmergedFlow`.
    fn unsubmerged(&self, h: f64) -> f64 {
        if self.form == 1 {
            self.form1(h)
        } else {
            self.ad * (h / self.y_full / self.k).powf(1.0 / self.m)
        }
    }

    /// `getSubmergedFlow`: `Q = A D^0.5 √((h/D − Y + scf) / c)`.
    fn submerged(&self, h: f64) -> f64 {
        let arg = (h / self.y_full - self.y + self.scf) / self.c;
        // EPA SWMM returns BIG here; with h ≥ y2 the argument is at least 16 c > 0.
        arg.max(0.0).sqrt() * self.ad
    }

    /// `getForm1Flow`: the critical flow `Q_c = A_c √(g A_c/W_c)` at the critical depth `y_c`
    /// that solves FHWA's form 1,
    /// `h/D + scf = y_c/D + y_h/(2D) + K (Q_c/(A D^0.5))^M`, `y_h = A_c/W_c`,
    /// between `0.01 h` and `h`. EPA SWMM finds `y_c` by Ridder's method to 0.001 ft and uses
    /// the flow of its last trial; Inundate solves to round-off. Where the bracket holds no
    /// root, EPA SWMM's flow is that of its last trial, `y_c = h`, and so is Inundate's.
    fn form1(&self, h: f64) -> f64 {
        let qc = |yc: f64| {
            let (a, w) = self.geometry(yc);
            if a <= 0.0 || w <= 0.0 {
                return (0.0, 0.0);
            }
            let yh = a / w;
            (a * (G_FT * yh).sqrt(), yh)
        };
        let residual = |yc: f64| {
            let (q, yh) = qc(yc);
            h / self.y_full + self.scf
                - yc / self.y_full
                - yh / 2.0 / self.y_full
                - self.k * (q / self.ad).powf(self.m)
        };
        let (lo, hi) = (0.01 * h, h);
        let (f_lo, f_hi) = (residual(lo), residual(hi));
        let tol = 1e-14 * self.y_full;
        let yc = if f_hi >= 0.0 && f_lo >= 0.0 {
            // No root up to h: the critical flow at h, as in EPA SWMM.
            hi
        } else if f_lo < 0.0 && f_hi < 0.0 {
            // The root, if any, lies below 0.01 h (a mitered inlet's correction is negative,
            // so the left side is small at low heads). EPA SWMM takes y_c = h here, whose
            // flow far exceeds the flow just above this range, so its law falls as the
            // headwater rises. Inundate continues the root below 0.01 h, to zero flow where
            // there is none.
            let tiny = 1e-9 * h;
            let f_tiny = residual(tiny);
            if f_tiny < 0.0 {
                return 0.0;
            }
            brent_root(residual, tiny, lo, f_tiny, f_lo, tol)
        } else {
            brent_root(residual, lo, hi, f_lo, f_hi, tol)
        };
        qc(yc).0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn boxed(w: f64, d: f64) -> Section {
        Section::Trapezoid {
            bottom: w,
            left: 0.0,
            right: 0.0,
            depth: d,
            closed: true,
        }
    }

    /// The table follows the law between its points, and rises, for every code on a circle
    /// and a box at three slopes.
    #[test]
    fn tables_follow_the_law_and_rise() {
        let mut worst: f64 = 0.0;
        for code in 1..=MAX_CULVERT_CODE {
            for one in [Section::circular(0.9), boxed(1.5, 0.9)] {
                for slope in [0.0, 0.01, 0.05, 0.4] {
                    let ic = InletControl::new(code, &one, slope)
                        .unwrap_or_else(|e| panic!("{e}"))
                        .expect("a culvert");
                    let law = Law::new(code, &one, slope);
                    let floor = 1e-6 * ic.rate(one.depth()).0;
                    for i in 1..2000 {
                        let d = 5.0 * f64::from(i) / 2000.0;
                        let exact = law.flow(d / FT) * FT * FT * FT;
                        let (q, _) = ic.rate(d);
                        if exact > 1e3 * floor {
                            worst = worst.max((q - exact).abs() / exact);
                        }
                        assert!(
                            (q - exact).abs() <= 5e-4 * exact + floor,
                            "code {code}, {one:?}, slope {slope}, depth {d}: {q} against {exact}"
                        );
                    }
                }
            }
        }
        eprintln!("largest relative difference of table and law: {worst:e}");
    }

    /// Barrels multiply the flow; codes 0 and 58 are not culverts, as in EPA SWMM.
    #[test]
    fn barrels_multiply_and_unknown_codes_are_ignored() {
        let one = boxed(1.5, 0.9);
        let three = Section::Barrels {
            count: 3,
            one: Box::new(one.clone()),
        };
        let a = InletControl::new(10, &one, 0.01).unwrap().unwrap();
        let b = InletControl::new(10, &three, 0.01).unwrap().unwrap();
        for d in [0.1, 0.5, 0.9, 1.2, 3.0] {
            assert!((b.rate(d).0 - 3.0 * a.rate(d).0).abs() < 1e-12 * b.rate(d).0);
        }
        assert!(InletControl::new(0, &one, 0.01).unwrap().is_none());
        assert!(InletControl::new(58, &one, 0.01).unwrap().is_none());
    }

    /// FHWA form 2, unsubmerged, and the submerged form, against hand values in feet: a
    /// 3 ft × 5 ft box, code 9 (30–75° wingwall flares; K 0.026, M 1.0, c 0.0347, Y 0.81) is
    /// form 1; code 12 (45° flare, 0.43D bevel; K 0.510, M 0.667, c 0.0309, Y 0.80) form 2.
    #[test]
    fn hand_values_in_feet() {
        let one = boxed(5.0 * FT, 3.0 * FT);
        let law = Law::new(12, &one, 0.0);
        let ad = 15.0 * 3.0_f64.sqrt();
        // Unsubmerged at h = 2 ft: Q = AD^0.5 (h/D/K)^(1/M).
        let q = ad * (2.0 / 3.0 / 0.510_f64).powf(1.0 / 0.667);
        assert!((law.flow(2.0) - q).abs() < 1e-9 * q);
        // Submerged at h = 6 ft: Q = AD^0.5 √((h/D − Y)/c).
        let q = ad * ((6.0 / 3.0 - 0.80) / 0.0309_f64).sqrt();
        assert!((law.flow(6.0) - q).abs() < 1e-9 * q);
        // Form 1 at h = 2 ft: the critical depth satisfies the equation.
        let law = Law::new(9, &one, 0.0);
        let q = law.flow(2.0);
        let yc = (q * q / (25.0 * G_FT)).powf(1.0 / 3.0);
        let rhs = yc / 3.0 + yc / 6.0 + 0.026 * (q / ad);
        assert!((2.0 / 3.0 - rhs).abs() < 1e-9, "{q} cfs, yc {yc} ft");
    }
}

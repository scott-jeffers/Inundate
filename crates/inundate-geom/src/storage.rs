//! Storage units whose plan area varies with depth (design spec 6.1, "Storage units").
//!
//! EPA SWMM 5.2.4 (`node.c`, `storage_readParams`, `storage_getVolume`,
//! `storage_getSurfArea`; `table.c`, `table_getStorageVolume`; public domain) defines a
//! storage unit by its surface area `A(d)` against depth:
//! - **tabular:** a curve of `(depth, area)` points, linear between them, linear from zero
//!   area at zero depth up to the first point (or constant below it if it is at zero depth),
//!   and extended beyond the last point along the last segment if that rises, or level if it
//!   falls (`table_lookupEx`);
//! - **functional:** `A = a0 + a1 d^a2`;
//! - **cylindrical, conical, paraboloid, pyramidal:** `A = a0 + a1 d + a2 d²`, with
//!   coefficients from the shape's dimensions.
//!
//! The volume is `V = ∫ A`, exact. EPA SWMM's `table_getStorageVolume` integrates a different
//! extension beyond a table's last point (the falling last segment down to zero area, and
//! nothing beyond a one-point table) from the area its depth update uses; Inundate keeps the
//! two consistent, since the area is the derivative of the volume (spec 6.1). Inundate keeps the curve going above the unit's full depth,
//! where EPA SWMM caps the volume: the node's flooding overflow holds the level within
//! millimetres of the rim there (spec 8), and the unit keeps a positive storage slope, which
//! the well-posedness condition (spec 3.4) needs.
//!
//! The convex split is the Jordan decomposition of the area, as for conduit shapes
//! ([`crate::ShapedVolume`]): a curve may narrow with depth.

/// A storage unit's surface area against depth above its invert, in SI.
#[derive(Debug, Clone, PartialEq)]
pub enum AreaCurve {
    /// `(depth, area)` points, depths strictly increasing and areas non-negative.
    Table(Vec<(f64, f64)>),
    /// `A = a0 + a1 d^a2` with `a2 ≥ 0`.
    Power {
        /// Constant, m².
        a0: f64,
        /// Coefficient, m^(2−a2).
        a1: f64,
        /// Exponent.
        a2: f64,
    },
    /// `A = a0 + a1 d + a2 d²`.
    Quadratic {
        /// Constant, m².
        a0: f64,
        /// Linear coefficient, m.
        a1: f64,
        /// Quadratic coefficient.
        a2: f64,
    },
}

impl AreaCurve {
    /// Checks the curve: increasing depths, finite values, and an area that is never
    /// negative at any depth.
    ///
    /// # Errors
    ///
    /// A description of the first problem.
    pub fn validate(&self) -> Result<(), String> {
        match self {
            Self::Table(p) => {
                if p.is_empty() {
                    return Err("an area curve needs at least one point".into());
                }
                if p.iter()
                    .any(|&(d, a)| !(d.is_finite() && a.is_finite()) || d < 0.0 || a < 0.0)
                {
                    return Err("area curve points need depths ≥ 0 and areas ≥ 0".into());
                }
                if p.windows(2).any(|w| w[1].0 <= w[0].0) {
                    return Err("area curve depths must increase".into());
                }
                if p.iter().all(|&(_, a)| a == 0.0) {
                    return Err("an area curve needs a positive area".into());
                }
            }
            &Self::Power { a0, a1, a2 } => {
                if !(a0.is_finite() && a1.is_finite() && a2.is_finite() && a2 >= 0.0) {
                    return Err(
                        "functional storage needs finite coefficients and exponent ≥ 0".into(),
                    );
                }
                // A(d) is monotone: its least value is a0 (a1 ≥ 0), or its limit is −∞.
                if a0 < 0.0
                    || (a1 < 0.0 && a2 > 0.0)
                    || a0 + a1.min(0.0) < 0.0
                    || (a0 == 0.0 && a1 <= 0.0)
                {
                    return Err(
                        "functional storage area a0 + a1 d^a2 must stay positive above the invert"
                            .into(),
                    );
                }
            }
            &Self::Quadratic { a0, a1, a2 } => {
                if !([a0, a1, a2].iter().all(|v| v.is_finite() && *v >= 0.0) && a0 + a1 + a2 > 0.0)
                {
                    return Err("storage shape needs non-negative coefficients".into());
                }
            }
        }
        Ok(())
    }

    /// Surface area at depth `d ≥ 0`, m².
    #[must_use]
    pub fn area(&self, d: f64) -> f64 {
        let d = d.max(0.0);
        match self {
            Self::Table(p) => {
                let (x1, y1) = p[0];
                if d <= x1 {
                    return if x1 > 0.0 { d / x1 * y1 } else { y1 };
                }
                for w in p.windows(2) {
                    if d <= w[1].0 {
                        return w[0].1 + (w[1].1 - w[0].1) * (d - w[0].0) / (w[1].0 - w[0].0);
                    }
                }
                let (s, (xn, yn)) = self.tail();
                yn + s * (d - xn)
            }
            &Self::Power { a0, a1, a2 } => a0 + a1 * d.powf(a2),
            &Self::Quadratic { a0, a1, a2 } => a0 + d * (a1 + d * a2),
        }
    }

    /// The slope of the extension beyond a table's last point (that of the last segment, or
    /// zero if it falls), and the last point.
    fn tail(&self) -> (f64, (f64, f64)) {
        let Self::Table(p) = self else {
            unreachable!("tables only")
        };
        let n = p.len();
        let s = if n >= 2 {
            ((p[n - 1].1 - p[n - 2].1) / (p[n - 1].0 - p[n - 2].0)).max(0.0)
        } else {
            0.0
        };
        (s, p[n - 1])
    }

    /// Volume up to depth `d`, m³: the exact integral of [`AreaCurve::area`].
    #[must_use]
    pub fn volume(&self, d: f64) -> f64 {
        if d <= 0.0 {
            return 0.0;
        }
        match self {
            Self::Table(_) => {
                let knots = self.knots();
                let mut v = 0.0;
                for w in knots.windows(2) {
                    let (a, b) = (w[0], w[1].min(d));
                    v += 0.5 * (self.area(a) + self.area(b)) * (b - a);
                    if w[1] >= d {
                        return v;
                    }
                }
                let last = knots[knots.len() - 1];
                v + 0.5 * (self.area(last) + self.area(d)) * (d - last)
            }
            &Self::Power { a0, a1, a2 } => a0 * d + a1 / (a2 + 1.0) * d.powf(a2 + 1.0),
            &Self::Quadratic { a0, a1, a2 } => d * (a0 + d * (a1 / 2.0 + d * a2 / 3.0)),
        }
    }

    /// Depths `0 = d_0 < … < d_n` between which the area is linear (tables: the points).
    /// Above the last, the area is linear or, for the closed forms, monotone and smooth.
    fn knots(&self) -> Vec<f64> {
        match self {
            Self::Table(p) => {
                let mut k = vec![0.0];
                k.extend(p.iter().map(|q| q.0).filter(|&d| d > 0.0));
                k
            }
            _ => vec![0.0],
        }
    }
}

/// A storage unit's volume function, `V(η) = ∫₀^(η − invert) A`, with the Jordan split of
/// `A` (see [`crate::ShapedVolume`]).
#[derive(Debug, Clone, PartialEq)]
pub struct StorageVolume {
    /// Invert level, m.
    pub invert: f64,
    /// The area curve.
    pub curve: AreaCurve,
    /// The unit's full depth, m: its plan area there scales the solver's level tolerance
    /// (spec 5.2.1), since the curve goes on growing above it.
    pub full_depth: f64,
    knots: Vec<f64>,
    /// At each knot: `(V, P, Q, p, q, A)` with `p`, `q`, `A` the limits from above, and
    /// whether `A` rises on the piece above.
    at: Vec<(f64, f64, f64, f64, f64, f64, bool)>,
}

impl StorageVolume {
    /// A storage volume.
    ///
    /// # Panics
    ///
    /// If the invert is not finite, the full depth is not positive and finite, or the curve
    /// fails [`AreaCurve::validate`].
    #[must_use]
    pub fn new(invert: f64, curve: AreaCurve, full_depth: f64) -> Self {
        assert!(invert.is_finite(), "invalid storage invert");
        assert!(
            full_depth.is_finite() && full_depth > 0.0,
            "invalid storage full depth"
        );
        if let Err(e) = curve.validate() {
            panic!("invalid storage curve: {e}");
        }
        let knots = curve.knots();
        let rises = |k: usize| -> bool {
            let a = knots[k];
            let b = knots.get(k + 1).copied().unwrap_or(a + 1.0);
            curve.area(b) >= curve.area(a)
        };
        let mut at: Vec<(f64, f64, f64, f64, f64, f64, bool)> = Vec::with_capacity(knots.len());
        let (mut big_p, mut big_q, mut p, mut q) = (0.0, 0.0, 0.0, 0.0);
        for k in 0..knots.len() {
            let d = knots[k];
            let v = curve.volume(d);
            let a = curve.area(d);
            if k > 0 {
                let (v0, _, _, p0, q0, a0, rising) = at[k - 1];
                let dd = d - knots[k - 1];
                if rising {
                    big_p += (p0 - a0) * dd + v - v0;
                    big_q += q0 * dd;
                    p = p0 + a - a0;
                } else {
                    big_p += p0 * dd;
                    big_q += (q0 + a0) * dd - (v - v0);
                    q = q0 + a0 - a;
                }
            } else {
                // The jump from zero area below the invert.
                p = a;
            }
            at.push((v, big_p, big_q, p, q, a, rises(k)));
        }
        Self {
            invert,
            curve,
            full_depth,
            knots,
            at,
        }
    }

    /// `(P, Q, p, q)` at depth `d`.
    fn eval(&self, d: f64) -> (f64, f64, f64, f64) {
        if d < 0.0 {
            return (0.0, 0.0, 0.0, 0.0);
        }
        let k = self.knots.partition_point(|&x| x <= d).saturating_sub(1);
        let (v0, big_p, big_q, p, q, a0, rising) = self.at[k];
        let dd = d - self.knots[k];
        let (v, a) = (self.curve_volume(d), self.curve.area(d));
        if rising {
            (
                big_p + (p - a0) * dd + v - v0,
                big_q + q * dd,
                p + a - a0,
                q,
            )
        } else {
            (
                big_p + p * dd,
                big_q + (q + a0) * dd - (v - v0),
                p,
                q + a0 - a,
            )
        }
    }

    /// [`AreaCurve::volume`] at depth `d`, bit for bit. A table's volume at each knot is
    /// already in `at`, summed piece by piece in the order `AreaCurve::volume` sums them, so
    /// only the piece holding `d` is added here: constant work, where the curve's own sum
    /// walks (and allocates) every knot below `d`.
    fn curve_volume(&self, d: f64) -> f64 {
        if d <= 0.0 || !matches!(self.curve, AreaCurve::Table(_)) {
            return self.curve.volume(d);
        }
        let k = self.knots.partition_point(|&x| x <= d).saturating_sub(1);
        if k == 0 {
            // Below the first knot above zero the sum starts from nothing, as the curve's own.
            return self.curve.volume(d);
        }
        let a = self.knots[k];
        self.at[k].0 + 0.5 * (self.curve.area(a) + self.curve.area(d)) * (d - a)
    }

    pub(crate) fn volume(&self, eta: f64) -> f64 {
        self.curve_volume(eta - self.invert)
    }

    pub(crate) fn p(&self, eta: f64) -> f64 {
        self.eval(eta - self.invert).0
    }

    pub(crate) fn q(&self, eta: f64) -> f64 {
        self.eval(eta - self.invert).1.max(0.0)
    }

    pub(crate) fn p_slope(&self, eta: f64) -> f64 {
        self.eval(eta - self.invert).2
    }

    pub(crate) fn q_slope(&self, eta: f64) -> f64 {
        self.eval(eta - self.invert).3.max(0.0)
    }

    pub(crate) fn slope(&self, eta: f64) -> f64 {
        let (_, _, p, q) = self.eval(eta - self.invert);
        p - q
    }

    /// `(p, q)`, as [`Self::p_slope`] and [`Self::q_slope`] compute them.
    pub(crate) fn pq_slope(&self, eta: f64) -> (f64, f64) {
        let (_, _, p, q) = self.eval(eta - self.invert);
        (p, q.max(0.0))
    }

    /// `(V, P, Q)`, as [`Self::volume`], [`Self::p`] and [`Self::q`] compute them.
    pub(crate) fn vpq(&self, eta: f64) -> (f64, f64, f64) {
        let (big_p, big_q, _, _) = self.eval(eta - self.invert);
        (self.volume(eta), big_p, big_q.max(0.0))
    }

    /// The largest `p` up to full depth (`p` never falls): the full plan area.
    pub(crate) fn full_area(&self) -> f64 {
        self.eval(self.full_depth).2
    }

    /// Whether the area never falls with depth, so `Q ≡ 0`.
    pub(crate) fn is_convex(&self) -> bool {
        self.at.iter().all(|x| x.4 == 0.0) && self.at.iter().all(|x| x.6)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A storage volume's level-to-volume, taken from its knot table, is the curve's own
    /// volume bit for bit: at, between, below and above the knots.
    #[test]
    fn storage_volume_from_its_knots_matches_the_curve() {
        let curve = AreaCurve::Table(vec![
            (0.0, 3.0),
            (0.4, 7.5),
            (1.1, 7.5),
            (1.7, 2.0),
            (2.6, 41.0),
            (4.0, 39.0),
        ]);
        let s = StorageVolume::new(101.3, curve.clone(), 4.0);
        let mut depths = vec![-1.0, 0.0, 1e-12, 0.4, 1.1, 1.7, 2.6, 4.0, 9.5];
        depths.extend((0..=600).map(|k| f64::from(k) * 0.01));
        for d in depths {
            let eta = 101.3 + d;
            assert_eq!(
                s.volume(eta).to_bits(),
                curve.volume(eta - 101.3).to_bits(),
                "depth {d}"
            );
        }
    }

    #[test]
    fn table_area_and_volume_follow_epa_swmm() {
        // First point above zero depth: linear from the origin; a falling last segment is
        // extended level, a rising one along its slope.
        let c = AreaCurve::Table(vec![(1.0, 10.0), (2.0, 30.0), (3.0, 20.0)]);
        assert_eq!(c.area(0.5), 5.0);
        assert_eq!(c.area(1.5), 20.0);
        assert_eq!(c.area(4.0), 20.0);
        assert_eq!(c.area(9.0), 20.0);
        let r = AreaCurve::Table(vec![(0.0, 4.0), (1.0, 6.0)]);
        assert_eq!(r.area(0.0), 4.0);
        assert_eq!(r.area(3.0), 10.0);
        assert_eq!(AreaCurve::Table(vec![(2.0, 8.0)]).area(5.0), 8.0);
        // V(1) = 5, V(2) = 5 + 20, V(3) = 25 + 25, V(5) = 50 + 40.
        assert!((c.volume(1.0) - 5.0).abs() < 1e-12);
        assert!((c.volume(3.0) - 50.0).abs() < 1e-12);
        assert!((c.volume(5.0) - 90.0).abs() < 1e-12);
        assert!((r.volume(3.0) - 21.0).abs() < 1e-12);
        let s = StorageVolume::new(1.0, c, 3.0);
        assert!(!s.is_convex());
        // The area falls from 30 to 20 between 2 and 3 m deep: q rises by 10.
        assert!((s.q_slope(7.0) - 10.0).abs() < 1e-12);
        assert!((s.p_slope(7.0) - 30.0).abs() < 1e-12);
        assert!((s.q(7.0) - 35.0).abs() < 1e-12, "{}", s.q(7.0));
    }

    #[test]
    fn closed_forms_integrate_exactly() {
        let c = AreaCurve::Power {
            a0: 2.0,
            a1: 3.0,
            a2: 0.5,
        };
        assert!((c.volume(4.0) - (8.0 + 3.0 / 1.5 * 8.0)).abs() < 1e-12);
        let q = AreaCurve::Quadratic {
            a0: 1.0,
            a1: 2.0,
            a2: 3.0,
        };
        assert!((q.volume(2.0) - (2.0 + 4.0 + 8.0)).abs() < 1e-12);
        assert!(StorageVolume::new(0.0, q, 1.0).is_convex());
    }

    #[test]
    fn invalid_curves_are_refused() {
        for c in [
            AreaCurve::Table(vec![]),
            AreaCurve::Table(vec![(1.0, 2.0), (1.0, 3.0)]),
            AreaCurve::Table(vec![(0.0, 0.0), (1.0, 0.0)]),
            AreaCurve::Table(vec![(0.0, -1.0)]),
            AreaCurve::Power {
                a0: 1.0,
                a1: -1.0,
                a2: 1.0,
            },
            AreaCurve::Power {
                a0: 0.0,
                a1: 0.0,
                a2: 1.0,
            },
            AreaCurve::Quadratic {
                a0: -1.0,
                a1: 1.0,
                a2: 0.0,
            },
        ] {
            assert!(c.validate().is_err(), "{c:?}");
        }
    }
}

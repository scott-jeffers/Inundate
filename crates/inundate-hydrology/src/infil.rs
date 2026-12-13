//! EPA SWMM 5.2.4's infiltration methods (`infil.c`, public domain), ported exactly: Horton,
//! modified Horton, Green–Ampt, modified Green–Ampt and the curve number method.
//!
//! Rates are in ft/s and depths in ft, EPA SWMM's internal units. EPA SWMM's monthly
//! conductivity adjustment (`[ADJUSTMENTS]`, patterns) and soil recovery pattern are not read,
//! so the factors they would set are 1, kept in the formulas so that the arithmetic is EPA's.

/// The method of an infiltration object.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// `HORTON`.
    Horton,
    /// `MODIFIED_HORTON`.
    ModHorton,
    /// `GREEN_AMPT`.
    GreenAmpt,
    /// `MODIFIED_GREEN_AMPT`.
    ModGreenAmpt,
    /// `CURVE_NUMBER`.
    CurveNumber,
}

impl Method {
    /// EPA SWMM's keyword match (`InfilModelWords`, `findmatch`: a case-blind prefix match).
    #[must_use]
    pub fn from_keyword(s: &str) -> Option<Self> {
        let up = s.to_ascii_uppercase();
        [
            ("HORTON", Self::Horton),
            ("MODIFIED_HORTON", Self::ModHorton),
            ("GREEN_AMPT", Self::GreenAmpt),
            ("MODIFIED_GREEN_AMPT", Self::ModGreenAmpt),
            ("CURVE_NUMBER", Self::CurveNumber),
        ]
        .into_iter()
        .find(|(k, _)| up.starts_with(k))
        .map(|(_, m)| m)
    }
}

/// EPA SWMM's `ZERO`.
pub(crate) const ZERO: f64 = 1.0e-10;
/// EPA SWMM's `MIN_TOTAL_DEPTH`, ft.
const MIN_TOTAL_DEPTH: f64 = 0.004_167;
/// EPA SWMM's generic `TINY` (`consts.h`).
const TINY: f64 = 1.0e-6;
const SEC_PER_DAY: f64 = 86_400.0;

/// The global factors EPA SWMM applies (`InfilFactor`, `Evap.recoveryFactor`), both 1 here.
#[derive(Debug, Clone, Copy)]
pub struct Factors {
    /// Conductivity adjustment (`InfilFactor`).
    pub infil: f64,
    /// Soil recovery factor (`Evap.recoveryFactor`).
    pub recovery: f64,
}

impl Default for Factors {
    fn default() -> Self {
        Self {
            infil: 1.0,
            recovery: 1.0,
        }
    }
}

/// Horton and modified Horton parameters and state (`THorton`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Horton {
    /// Initial rate, ft/s.
    pub f0: f64,
    /// Minimum rate, ft/s.
    pub fmin: f64,
    /// Decay constant, 1/s.
    pub decay: f64,
    /// Regeneration constant, 1/s.
    pub regen: f64,
    /// Maximum infiltration volume, ft (0 for none).
    pub fmax: f64,
    /// Time on the Horton curve, s.
    pub tp: f64,
    /// Cumulative infiltration, ft.
    pub fe: f64,
}

impl Horton {
    /// `horton_setParams` from user values: rates in rainfall units, decay 1/h, drying time
    /// days, max volume in depth units. `None` for invalid values.
    #[must_use]
    pub fn new(p: [f64; 5], ucf_rainfall: f64, ucf_raindepth: f64) -> Option<Self> {
        if p.iter().any(|v| *v < 0.0) {
            return None;
        }
        let dry = if p[3] == 0.0 { TINY } else { p[3] };
        let h = Self {
            f0: p[0] / ucf_rainfall,
            fmin: p[1] / ucf_rainfall,
            decay: p[2] / 3600.,
            regen: -(1.0_f64 - 0.98).ln() / dry / SEC_PER_DAY,
            fmax: p[4] / ucf_raindepth,
            tp: 0.0,
            fe: 0.0,
        };
        (h.f0 >= h.fmin).then_some(h)
    }

    /// `horton_getInfil`.
    pub fn infil(&mut self, f: Factors, tstep: f64, irate: f64, depth: f64) -> f64 {
        let mut fp = 0.0;
        let f0 = self.f0 * f.infil;
        let fmin = self.fmin * f.infil;
        let fmax = self.fmax;
        let mut tp = self.tp;
        let df = f0 - fmin;
        let kd = self.decay;
        let kr = self.regen * f.recovery;
        if df < 0.0 || kd < 0.0 || kr < 0.0 {
            return 0.0;
        }
        if df == 0.0 || kd == 0.0 {
            let mut fp = f0;
            let fa = irate + depth / tstep;
            if fp > fa {
                fp = fa;
            }
            return fp.max(0.0);
        }
        let fa = irate + depth / tstep;
        if fa > ZERO {
            let t1 = tp + tstep;
            let tlim = 16.0 / kd;
            let (fpp, mut f1);
            if tp >= tlim {
                fpp = fmin * tp + df / kd;
                f1 = fpp + fmin * tstep;
            } else {
                fpp = fmin * tp + df / kd * (1.0 - (-kd * tp).exp());
                f1 = fmin * t1 + df / kd * (1.0 - (-kd * t1).exp());
            }
            fp = (f1 - fpp) / tstep;
            fp = fp.max(fmin);
            if fp > fa {
                fp = fa;
            }
            if t1 > tlim || fp < fa {
                tp = t1;
            } else {
                f1 = fpp + fp * tstep;
                tp += tstep / 2.0;
                for _ in 1..=20 {
                    let kt = (kd * tp).min(60.0);
                    let ex = (-kt).exp();
                    let ff = fmin * tp + df / kd * (1.0 - ex) - f1;
                    let ff1 = fmin + df * ex;
                    let r = ff / ff1;
                    tp -= r;
                    if r.abs() <= 0.001 * tstep {
                        break;
                    }
                }
            }
            if fmax > 0.0 {
                if self.fe + fp * tstep > fmax {
                    fp = (fmax - self.fe) / tstep;
                }
                fp = fp.max(0.0);
                self.fe += fp * tstep;
            }
        } else if kr > 0.0 {
            let r = (-kr * tstep).exp();
            tp = 1.0 - (-kd * tp).exp();
            tp = -(1.0 - r * tp).ln() / kd;
            if fmax > 0.0 {
                self.fe = fmin * tp + (df / kd) * (1.0 - (-kd * tp).exp());
            }
        }
        self.tp = tp;
        fp
    }

    /// `modHorton_getInfil`.
    pub fn mod_infil(&mut self, f: Factors, tstep: f64, irate: f64, depth: f64) -> f64 {
        let mut out = 0.0;
        let f0 = self.f0 * f.infil;
        let fmin = self.fmin * f.infil;
        let df = f0 - fmin;
        let kd = self.decay;
        let kr = self.regen * f.recovery;
        if df < 0.0 || kd < 0.0 || kr < 0.0 {
            return 0.0;
        }
        if df == 0.0 || kd == 0.0 {
            let mut fp = f0;
            let fa = irate + depth / tstep;
            if fp > fa {
                fp = fa;
            }
            return fp.max(0.0);
        }
        let fa = irate + depth / tstep;
        if fa > ZERO {
            if self.fmax > 0.0 && self.fe >= self.fmax {
                return 0.0;
            }
            let fp = (f0 - kd * self.fe).max(fmin);
            out = fa.min(fp);
            self.fe += (out - fmin).max(0.0) * tstep;
            // EPA SWMM 5.2.4 takes the larger of the two here (MAX, as written).
            if self.fmax > 0.0 {
                self.fe = self.fe.max(self.fmax);
            }
        } else if kr > 0.0 {
            self.fe *= (-kr * tstep).exp();
            self.fe = self.fe.max(0.0);
        }
        out
    }
}

/// Green–Ampt parameters and state (`TGrnAmpt`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GreenAmpt {
    /// Capillary suction head, ft.
    pub s: f64,
    /// Saturated conductivity, ft/s.
    pub ks: f64,
    /// Maximum initial moisture deficit.
    pub imd_max: f64,
    /// Depth of the upper soil zone, ft.
    pub lu: f64,
    /// Current initial moisture deficit.
    pub imd: f64,
    /// Cumulative infiltration of the event, ft.
    pub f: f64,
    /// Upper zone infiltrated volume, ft.
    pub fu: f64,
    /// Whether the upper zone is saturated.
    pub sat: bool,
    /// Time until the next event, s.
    pub t: f64,
}

impl GreenAmpt {
    /// `grnampt_setParams` from suction (depth units), conductivity (rainfall units) and
    /// deficit. `None` for invalid values.
    #[must_use]
    pub fn new(p: [f64; 3], ucf_rainfall: f64, ucf_raindepth: f64) -> Option<Self> {
        if p[0] < 0.0 || p[1] <= 0.0 || p[2] < 0.0 || p[2] > 1.0 {
            return None;
        }
        let ks = p[1] / ucf_rainfall;
        let ksat = ks * 12. * 3600.;
        Some(Self {
            s: p[0] / ucf_raindepth,
            ks,
            imd_max: p[2],
            lu: 4.0 * ksat.sqrt() / 12.,
            ..Self::default()
        })
    }

    /// `grnampt_initState`.
    pub fn init(&mut self) {
        self.imd = self.imd_max;
        self.fu = 0.0;
        self.f = 0.0;
        self.sat = false;
        self.t = 0.0;
    }

    /// `grnampt_getInfil`; `modified` selects `MOD_GREEN_AMPT`.
    pub fn infil(&mut self, f: Factors, tstep: f64, irate: f64, depth: f64, modified: bool) -> f64 {
        let fumax = self.imd_max * self.lu * f.infil.sqrt();
        self.t -= tstep;
        if self.sat {
            self.sat_infil(f, fumax, tstep, irate, depth)
        } else {
            self.unsat_infil(f, fumax, tstep, irate, depth, modified)
        }
    }

    fn unsat_infil(
        &mut self,
        f: Factors,
        fumax: f64,
        tstep: f64,
        irate: f64,
        depth: f64,
        modified: bool,
    ) -> f64 {
        let ks = self.ks * f.infil;
        let lu = self.lu * f.infil.sqrt();
        let mut ia = irate + depth / tstep;
        if ia < ZERO {
            ia = 0.0;
        }
        if ia == 0.0 {
            if self.fu <= 0.0 {
                return 0.0;
            }
            let kr = lu / 90000.0 * f.recovery;
            let df = kr * fumax * tstep;
            self.f -= df;
            self.fu -= df;
            if self.fu <= 0.0 {
                self.fu = 0.0;
                self.f = 0.0;
                self.imd = self.imd_max;
                return 0.0;
            }
            if self.t <= 0.0 {
                self.imd = (fumax - self.fu) / lu;
                self.f = 0.0;
            }
            return 0.0;
        }
        if ia <= ks {
            let df = ia * tstep;
            self.f += df;
            self.fu += df;
            self.fu = self.fu.min(fumax);
            if !modified && self.t <= 0.0 {
                self.imd = (fumax - self.fu) / lu;
                self.f = 0.0;
            }
            return ia;
        }
        self.t = 5400.0 / lu / f.recovery;
        let fs = ks * (self.s + depth) * self.imd / (ia - ks);
        if self.f > fs {
            self.sat = true;
            return self.sat_infil(f, fumax, tstep, irate, depth);
        }
        if self.f + ia * tstep < fs {
            let df = ia * tstep;
            self.f += df;
            self.fu += df;
            self.fu = self.fu.min(fumax);
            return ia;
        }
        let mut ts = tstep - (fs - self.f) / ia;
        if ts <= 0.0 {
            ts = 0.0;
        }
        let c1 = (self.s + depth) * self.imd;
        let mut f2 = get_f2(fs, c1, ks, ts);
        if f2 > fs + ia * ts {
            f2 = fs + ia * ts;
        }
        let df = f2 - self.f;
        self.f = f2;
        self.fu += df;
        self.fu = self.fu.min(fumax);
        self.sat = true;
        df / tstep
    }

    fn sat_infil(&mut self, f: Factors, fumax: f64, tstep: f64, irate: f64, depth: f64) -> f64 {
        let ks = self.ks * f.infil;
        let lu = self.lu * f.infil.sqrt();
        let ia = irate + depth / tstep;
        if ia < ZERO {
            return 0.0;
        }
        self.t = 5400.0 / lu / f.recovery;
        let c1 = (self.s + depth) * self.imd;
        let f2 = get_f2(self.f, c1, ks, tstep);
        let mut df = f2 - self.f;
        if df > ia * tstep {
            df = ia * tstep;
            self.sat = false;
        }
        self.f += df;
        self.fu += df;
        self.fu = self.fu.min(fumax);
        df / tstep
    }
}

/// `grnampt_getF2`.
fn get_f2(f1: f64, c1: f64, ks: f64, ts: f64) -> f64 {
    let mut f2 = f1;
    let f2min = f1 + ks * ts;
    if c1 == 0.0 {
        return f2min;
    }
    if ts < 10.0 && f1 > 0.01 * c1 {
        f2 = f1 + ks * (1.0 + c1 / f1) * ts;
        return f2.max(f2min);
    }
    let c2 = c1 * (f1 + c1).ln() - ks * ts;
    for _ in 1..=20 {
        let df2 = (f2 - f1 - c1 * (f2 + c1).ln() + c2) / (1.0 - c1 / (f2 + c1));
        if df2.abs() < 0.00001 {
            return f2.max(f2min);
        }
        f2 -= df2;
    }
    f2min
}

/// Curve number parameters and state (`TCurveNum`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CurveNumber {
    /// Maximum infiltration capacity, ft.
    pub smax: f64,
    /// Regeneration constant, 1/s.
    pub regen: f64,
    /// Maximum inter-event time, s.
    pub tmax: f64,
    /// Current capacity, ft.
    pub s: f64,
    /// Cumulative infiltration, ft.
    pub f: f64,
    /// Cumulative precipitation, ft.
    pub p: f64,
    /// Inter-event time, s.
    pub t: f64,
    /// Capacity at the start of the event, ft.
    pub se: f64,
    /// Previous rate, ft/s.
    pub rate: f64,
}

impl CurveNumber {
    /// `curvenum_setParams` from the curve number, an unused conductivity and the drying
    /// time in days. `None` for invalid values.
    #[must_use]
    pub fn new(mut p: [f64; 3]) -> Option<Self> {
        p[0] = p[0].clamp(10.0, 99.0);
        let smax = (1000.0 / p[0] - 10.0) / 12.0;
        if smax < 0.0 || p[2] <= 0.0 {
            return None;
        }
        let regen = 1.0 / (p[2] * SEC_PER_DAY);
        Some(Self {
            smax,
            regen,
            tmax: 0.06 / regen,
            ..Self::default()
        })
    }

    /// `curvenum_initState`.
    pub fn init(&mut self) {
        self.s = self.smax;
        self.p = 0.0;
        self.f = 0.0;
        self.t = 0.0;
        self.se = self.smax;
        self.rate = 0.0;
    }

    /// `curvenum_getInfil`.
    pub fn infil(&mut self, fac: Factors, tstep: f64, irate: f64, depth: f64) -> f64 {
        let mut f1 = 0.0;
        let fa = irate + depth / tstep;
        if irate > ZERO {
            if self.t >= self.tmax {
                self.p = 0.0;
                self.f = 0.0;
                self.rate = 0.0;
                self.se = self.s;
            }
            self.t = 0.0;
            self.p += irate * tstep;
            let ff1 = self.p * (1.0 - self.p / (self.p + self.se));
            f1 = (ff1 - self.f) / tstep;
            if f1 < 0.0 || self.s <= 0.0 {
                f1 = 0.0;
            }
        } else if depth > MIN_TOTAL_DEPTH && self.s > 0.0 {
            f1 = self.rate;
            if f1 * tstep > self.s {
                f1 = self.s / tstep;
            }
        } else {
            self.t += tstep;
        }
        if f1 > 0.0 {
            f1 = f1.min(fa);
            f1 = f1.max(0.0);
            self.f += f1 * tstep;
            if self.regen > 0.0 {
                self.s -= f1 * tstep;
                if self.s < 0.0 {
                    self.s = 0.0;
                }
            }
        } else {
            self.s += self.regen * self.smax * tstep * fac.recovery;
            if self.s > self.smax {
                self.s = self.smax;
            }
        }
        self.rate = f1;
        f1
    }
}

/// A subcatchment's infiltration object.
#[derive(Debug, Clone, PartialEq)]
pub enum Infil {
    /// Horton or modified Horton.
    Horton(Horton, bool),
    /// Green–Ampt or modified Green–Ampt.
    GreenAmpt(GreenAmpt, bool),
    /// Curve number.
    CurveNumber(CurveNumber),
}

impl Infil {
    /// Reads an `[INFILTRATION]` line's numbers for `method` (EPA SWMM's `infil_readParams`
    /// after the method keyword): `None` for invalid parameters.
    #[must_use]
    pub fn new(method: Method, x: [f64; 5], ucf_rainfall: f64, ucf_raindepth: f64) -> Option<Self> {
        Some(match method {
            Method::Horton | Method::ModHorton => Self::Horton(
                Horton::new(x, ucf_rainfall, ucf_raindepth)?,
                method == Method::ModHorton,
            ),
            Method::GreenAmpt | Method::ModGreenAmpt => Self::GreenAmpt(
                GreenAmpt::new([x[0], x[1], x[2]], ucf_rainfall, ucf_raindepth)?,
                method == Method::ModGreenAmpt,
            ),
            Method::CurveNumber => Self::CurveNumber(CurveNumber::new([x[0], x[1], x[2]])?),
        })
    }

    /// `infil_initState`.
    pub fn init(&mut self) {
        match self {
            Self::Horton(h, _) => {
                h.tp = 0.0;
                h.fe = 0.0;
            }
            Self::GreenAmpt(g, _) => g.init(),
            Self::CurveNumber(c) => c.init(),
        }
    }

    /// `infil_getInfil`: rainfall and runon rates, ft/s, ponded depth, ft.
    pub fn infil(&mut self, f: Factors, tstep: f64, rainfall: f64, runon: f64, depth: f64) -> f64 {
        match self {
            Self::Horton(h, false) => h.infil(f, tstep, rainfall + runon, depth),
            Self::Horton(h, true) => h.mod_infil(f, tstep, rainfall + runon, depth),
            Self::GreenAmpt(g, m) => g.infil(f, tstep, rainfall + runon, depth, *m),
            Self::CurveNumber(c) => c.infil(f, tstep, rainfall, depth + runon * tstep),
        }
    }
}

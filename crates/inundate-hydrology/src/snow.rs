//! EPA SWMM 5.2.4's snowmelt (`snow.c`, L. Rossman, US EPA; public domain), ported exactly:
//! snow pack parameter sets (`[SNOWPACKS]`), each subcatchment's snow pack on its plowable,
//! other impervious and pervious areas, snow removal, areal depletion, degree-day and rain
//! on snow melt, cold content and free water routing.

use crate::Units;
use crate::climate::Climate;

/// Plowable impervious area.
pub const PLOWABLE: usize = 0;
/// Other impervious area.
pub const IMPERV: usize = 1;
/// Pervious area.
pub const PERV: usize = 2;
/// The removal line.
pub const REMOVAL: usize = 3;

/// `SnowmeltWords`: the `[SNOWPACKS]` keywords, matched by prefix ignoring case.
pub const WORDS: [&str; 4] = ["PLOWABLE", "IMPERVIOUS", "PERVIOUS", "REMOVAL"];

/// A snow pack parameter set (`TSnowmelt`), in EPA SWMM's internal units.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct Snowmelt {
    pub id: String,
    /// Fraction of impervious area that is plowable.
    pub snn: f64,
    /// Depth at 100 % cover, ft.
    pub si: [f64; 3],
    /// Melt coefficients, ft/s per °F.
    pub dhmin: [f64; 3],
    pub dhmax: [f64; 3],
    /// Base melt temperature, °F.
    pub tbase: [f64; 3],
    pub fwfrac: [f64; 3],
    /// Initial snow depth, ft.
    pub wsnow: [f64; 3],
    /// Initial free water, ft.
    pub fwnow: [f64; 3],
    /// Depth at which plowing begins, ft.
    pub weplow: f64,
    /// Fractions removed: out of the system, to impervious, to pervious, to melt, to another
    /// subcatchment.
    pub sfrac: [f64; 5],
    pub to_subcatch: Option<usize>,
    /// Current melt coefficients (`dhm`).
    pub dhm: [f64; 3],
}

impl Snowmelt {
    /// `snow_initSnowmelt`.
    #[must_use]
    pub fn new(id: &str) -> Self {
        Self {
            id: id.to_string(),
            snn: 0.0,
            si: [0.0; 3],
            dhmin: [0.0; 3],
            dhmax: [0.0; 3],
            tbase: [0.0; 3],
            fwfrac: [0.0; 3],
            wsnow: [0.0; 3],
            fwnow: [0.0; 3],
            weplow: 1.0e6,
            sfrac: [0.0; 5],
            to_subcatch: None,
            dhm: [0.0; 3],
        }
    }

    /// `setMeltParams`: line kind `k` (0 to 3, as [`WORDS`]) with its numbers in user units;
    /// for the removal line, `to` is the receiving subcatchment.
    pub fn set_params(&mut self, k: usize, x: &mut [f64; 7], to: Option<usize>, u: &Units) {
        let ucf_temp = if u.si { 1.8 } else { 1.0 };
        if k <= PERV {
            self.dhmin[k] = x[0] * ucf_temp / u.rainfall();
            self.dhmax[k] = x[1] * ucf_temp / u.rainfall();
            self.tbase[k] = x[2];
            if u.si {
                self.tbase[k] = (9. / 5.) * self.tbase[k] + 32.0;
            }
            self.fwfrac[k] = x[3];
            self.wsnow[k] = x[4] / u.raindepth();
            x[5] = x[5].min(x[3] * x[4]);
            self.fwnow[k] = x[5] / u.raindepth();
            if k == PLOWABLE {
                self.snn = x[6];
            } else {
                self.si[k] = x[6] / u.raindepth();
            }
        } else {
            self.weplow = x[0] / u.raindepth();
            self.sfrac.copy_from_slice(&x[1..6]);
            self.to_subcatch = to;
        }
    }

    /// `snow_validateSnowmelt`.
    ///
    /// # Errors
    ///
    /// EPA SWMM's `ERR_SNOWPACK_PARAMS`.
    pub fn validate(&self) -> Result<(), String> {
        let mut err = false;
        for k in PLOWABLE..=PERV {
            if self.dhmin[k] > self.dhmax[k] {
                err = true;
            }
            if self.fwfrac[k] < 0.0 || self.fwfrac[k] > 1.0 {
                err = true;
            }
        }
        if self.snn < 0.0 || self.snn > 1.0 {
            err = true;
        }
        let mut sum = 0.0;
        for k in 0..5 {
            sum += self.sfrac[k];
        }
        if sum > 1.01 {
            err = true;
        }
        if err {
            return Err(format!("invalid parameters for snow pack {}", self.id));
        }
        Ok(())
    }

    /// `snow_setMeltCoeffs` for snow season `s`.
    pub fn set_melt_coeffs(&mut self, s: f64) {
        for k in PLOWABLE..=PERV {
            self.dhm[k] = 0.5 * (self.dhmax[k] * (1.0 + s) + self.dhmin[k] * (1.0 - s));
        }
    }
}

/// A subcatchment's snow pack (`TSnowpack`) with its state.
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Snowpack {
    /// Its parameter set.
    pub index: usize,
    pub f_area: [f64; 3],
    /// Snow depth, ft.
    pub wsnow: [f64; 3],
    /// Free water, ft.
    pub fw: [f64; 3],
    /// Cold content, ft.
    pub coldc: [f64; 3],
    /// Antecedent temperature index, °F.
    pub ati: [f64; 3],
    pub awe: [f64; 3],
    pub sba: [f64; 3],
    pub sbws: [f64; 3],
    /// Immediate melt, ft/s.
    pub imelt: [f64; 3],
}

impl Snowpack {
    /// `snow_createSnowpack`.
    #[must_use]
    pub fn new(index: usize) -> Self {
        Self {
            index,
            ..Self::default()
        }
    }

    /// `snow_initSnowpack`: returns the snow depth over the subcatchment, ft.
    pub fn init(&mut self, m: &Snowmelt, frac_imperv: f64) -> f64 {
        let f = m.snn;
        self.f_area[PLOWABLE] = f * frac_imperv;
        self.f_area[IMPERV] = (1.0 - f) * frac_imperv;
        self.f_area[PERV] = 1.0 - frac_imperv;
        let mut depth = 0.0;
        for i in PLOWABLE..=PERV {
            if self.f_area[i] > 0.0 {
                self.wsnow[i] = m.wsnow[i];
                self.fw[i] = m.fwnow[i];
            } else {
                self.wsnow[i] = 0.0;
                self.fw[i] = 0.0;
            }
            self.coldc[i] = 0.0;
            self.ati[i] = m.tbase[i];
            self.awe[i] = 1.0;
            depth += self.wsnow[i] * self.f_area[i];
        }
        depth
    }

    /// `snow_getSnowCover` without the area: snow and free water depth over the snow areas.
    #[must_use]
    pub fn cover(&self) -> f64 {
        let mut c = 0.0;
        for i in PLOWABLE..=PERV {
            c += (self.wsnow[i] + self.fw[i]) * self.f_area[i];
        }
        c
    }
}

/// The weather a melt step reads (`Temp`, `Wind`, `Snow`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Weather {
    pub ta: f64,
    pub ea: f64,
    pub gamma: f64,
    pub ws: f64,
    pub tipm: f64,
    pub rnm: f64,
    pub adc: [[f64; 10]; 2],
}

impl Weather {
    pub(crate) fn of(c: &Climate) -> Self {
        let i = c.input();
        Self {
            ta: c.ta,
            ea: c.ea,
            gamma: c.gamma,
            ws: c.ws,
            tipm: i.tipm,
            rnm: i.rnm,
            adc: i.adc,
        }
    }
}

/// `snow_plowSnow` for a pack over `area` ft² of non-LID area: adds `snowfall` (ft/s) and
/// plows. `to_perv` is the pervious fraction of the receiving subcatchment's pack (0 if it has
/// none). Returns the volume removed from the system (ft³) and the depth to add to the
/// receiver's pervious pack.
pub(crate) fn plow(
    p: &mut Snowpack,
    m: &Snowmelt,
    area: f64,
    snowfall: f64,
    tstep: f64,
    to_perv: f64,
) -> (f64, Option<(usize, f64)>) {
    for i in PLOWABLE..=PERV {
        if p.f_area[i] > 0.0 {
            p.wsnow[i] += snowfall * tstep;
            p.imelt[i] = 0.0;
        }
    }
    let mut removed = 0.0;
    let mut send = None;
    if p.f_area[PLOWABLE] > 0.0 && p.wsnow[PLOWABLE] >= m.weplow {
        let exc = p.wsnow[PLOWABLE];
        let f = p.f_area[PLOWABLE] * area;
        removed += m.sfrac[0] * exc * f;
        let mut total = m.sfrac[0];
        if p.f_area[IMPERV] > 0.0 {
            let f = p.f_area[PLOWABLE] / p.f_area[IMPERV];
            p.wsnow[IMPERV] += m.sfrac[1] * exc * f;
            total += m.sfrac[1];
        }
        if p.f_area[PERV] > 0.0 {
            let f = p.f_area[PLOWABLE] / p.f_area[PERV];
            p.wsnow[PERV] += m.sfrac[2] * exc * f;
            total += m.sfrac[2];
        }
        p.imelt[PLOWABLE] = m.sfrac[3] * exc / tstep;
        total += m.sfrac[3];
        if m.sfrac[4] > 0.0
            && to_perv > 0.0
            && let Some(k) = m.to_subcatch
        {
            let f = p.f_area[PLOWABLE] / to_perv;
            send = Some((k, m.sfrac[4] * exc * f));
            total += m.sfrac[4];
        }
        total = total.min(1.0);
        p.wsnow[PLOWABLE] = exc * (1.0 - total);
    }
    (removed, send)
}

/// `snow_getSnowMelt`: net precipitation on each subarea (ft/s) and the new snow depth (ft).
pub(crate) fn melt(
    p: &mut Snowpack,
    m: &Snowmelt,
    w: &Weather,
    frac_imperv: f64,
    rainfall: f64,
    snowfall: f64,
    tstep: f64,
) -> ([f64; 3], f64) {
    let rmelt = rain_melt(w, rainfall);
    let mut net = [0.0; 3];
    let mut depth = 0.0;
    for i in PLOWABLE..=PERV {
        let (asc, smelt);
        if p.wsnow[i] <= 0.001 / 12.0 {
            asc = 0.0;
            smelt = 0.0;
            p.imelt[i] += (p.wsnow[i] + p.fw[i]) / tstep;
            p.wsnow[i] = 0.0;
            p.fw[i] = 0.0;
            p.coldc[i] = 0.0;
        } else {
            asc = areal_depletion(p, m, w, i, snowfall, tstep);
            let s = melt_pack(p, m, w, i, rmelt, asc, snowfall, tstep);
            smelt = route_melt(p, m, i, s, asc, rainfall, tstep);
        }
        net[i] = smelt + p.imelt[i] + rainfall * (1.0 - asc);
        depth += p.wsnow[i] * p.f_area[i];
    }
    if frac_imperv > 0.0 {
        let ip =
            (net[PLOWABLE] * p.f_area[PLOWABLE] + net[IMPERV] * p.f_area[IMPERV]) / frac_imperv;
        net[0] = ip;
        net[1] = ip;
    }
    (net, depth)
}

/// `getArealDepletion`.
fn areal_depletion(
    p: &mut Snowpack,
    m: &Snowmelt,
    w: &Weather,
    i: usize,
    snowfall: f64,
    tstep: f64,
) -> f64 {
    if i == PLOWABLE {
        return 1.0;
    }
    let si = m.si[i];
    if si == 0.0 || p.wsnow[i] >= si {
        p.awe[i] = 1.0;
        return 1.0;
    }
    if p.wsnow[i] == 0.0 {
        p.awe[i] = 1.0;
        return 0.0;
    }
    if snowfall > 0.0 {
        let mut awe = (p.wsnow[i] - snowfall * tstep) / si;
        awe = awe.max(0.0);
        let sba = areal_cover(w, i, awe);
        let mut sbws = awe + (0.75 * snowfall * tstep) / si;
        sbws = sbws.min(1.0);
        p.awe[i] = awe;
        p.sba[i] = sba;
        p.sbws[i] = sbws;
        1.0
    } else {
        let (awe, sba, sbws) = (p.awe[i], p.sba[i], p.sbws[i]);
        let awesi = p.wsnow[i] / si;
        if awesi < p.awe[i] {
            p.awe[i] = 1.0;
            areal_cover(w, i, awesi)
        } else if awesi >= p.sbws[i] {
            1.0
        } else {
            sba + (1.0 - sba) / (sbws - awe) * (awesi - awe)
        }
    }
}

/// `getArealSnowCover`.
fn areal_cover(w: &Weather, i: usize, awesi: f64) -> f64 {
    let k = match i {
        IMPERV => 0,
        PERV => 1,
        _ => return 1.0,
    };
    if awesi <= 0.0 {
        return 0.0;
    }
    if awesi >= 0.9999 {
        return 1.0;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = (awesi * 10.0 + 0.00001) as usize;
    let asc1 = w.adc[k][m];
    let asc2 = if m >= 9 { 1.0 } else { w.adc[k][m + 1] };
    #[allow(clippy::cast_precision_loss)]
    let mf = f64::from(m as f32);
    asc1 + (asc2 - asc1) / 0.1 * (awesi - 0.1 * mf)
}

/// `meltSnowpack`.
#[allow(clippy::too_many_arguments)]
fn melt_pack(
    p: &mut Snowpack,
    m: &Snowmelt,
    w: &Weather,
    i: usize,
    rmelt: f64,
    asc: f64,
    snowfall: f64,
    tstep: f64,
) -> f64 {
    let mut smelt = if rmelt > 0.0 {
        rmelt
    } else if w.ta >= m.tbase[i] {
        m.dhm[i] * (w.ta - m.tbase[i])
    } else {
        update_cold_content(p, m, w, i, asc, snowfall, tstep);
        return 0.0;
    };
    smelt *= asc;
    let cc_factor = tstep * w.rnm * asc;
    smelt = reduce_cold_content(p, i, smelt, cc_factor);
    p.ati[i] = m.tbase[i];
    smelt
}

/// `getRainmelt`.
fn rain_melt(w: &Weather, rainfall: f64) -> f64 {
    let rainfall = rainfall * 43200.0;
    if rainfall > 0.02 {
        let uadj = 0.006 * w.ws;
        let t1 = w.ta - 32.0;
        let t2 = 7.5 * w.gamma * uadj;
        let t3 = 8.5 * uadj * (w.ea - 0.18);
        let smelt = t1 * (0.001_167 + t2 + 0.007 * rainfall) + t3;
        smelt / 43200.0
    } else {
        0.0
    }
}

/// `updateColdContent`.
fn update_cold_content(
    p: &mut Snowpack,
    m: &Snowmelt,
    w: &Weather,
    i: usize,
    asc: f64,
    snowfall: f64,
    tstep: f64,
) {
    let mut ati = p.ati[i];
    let mut cc = p.coldc[i];
    if snowfall * 43200.0 > 0.02 {
        ati = w.ta;
    } else {
        let tipm = 1.0 - (1.0 - w.tipm).powf(tstep / (6.0 * 3600.0));
        ati += tipm * (w.ta - ati);
    }
    ati = ati.min(m.tbase[i]);
    cc += w.rnm * m.dhm[i] * (ati - w.ta) * tstep * asc;
    cc = cc.max(0.0);
    let cc_max = p.wsnow[i] * 0.007 / 12.0 * (m.tbase[i] - ati);
    cc = cc.min(cc_max);
    p.coldc[i] = cc;
    p.ati[i] = ati;
}

/// `reduceColdContent`.
fn reduce_cold_content(p: &mut Snowpack, i: usize, mut smelt: f64, cc_factor: f64) -> f64 {
    let mut cc = p.coldc[i];
    if smelt * cc_factor > cc {
        smelt -= cc / cc_factor;
        cc = 0.0;
    } else {
        cc -= smelt * cc_factor;
        smelt = 0.0;
    }
    p.coldc[i] = cc;
    smelt
}

/// `routeSnowmelt`.
fn route_melt(
    p: &mut Snowpack,
    m: &Snowmelt,
    i: usize,
    smelt: f64,
    asc: f64,
    rainfall: f64,
    tstep: f64,
) -> f64 {
    let mut vmelt = smelt * tstep;
    vmelt = vmelt.min(p.wsnow[i]);
    p.wsnow[i] -= vmelt;
    p.fw[i] += vmelt + rainfall * tstep * asc;
    vmelt = p.fw[i] - m.fwfrac[i] * p.wsnow[i];
    vmelt = vmelt.max(0.0);
    p.fw[i] -= vmelt;
    vmelt / tstep
}

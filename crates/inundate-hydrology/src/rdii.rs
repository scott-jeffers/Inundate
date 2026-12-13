//! EPA SWMM 5.2.4's rainfall-dependent infiltration and inflow (`rdii.c`, L. Rossman, US EPA;
//! public domain), ported exactly: unit hydrograph groups (`[HYDROGRAPHS]`) with their
//! initial abstraction, convolved with their rain gage's rainfall on EPA SWMM's RDII time step,
//! and each `[RDII]` node's inflow from its sewershed area.
//!
//! EPA SWMM computes the whole RDII record before the simulation and writes it to an interface
//! file in single precision, one set of node flows per wet step with any RDII; routing then
//! holds each set over its step. [`run`] produces that record.

use crate::Units;
use crate::datetime::{self, DateTime, add_seconds, month_of_year};
use crate::gage::{Gage, Series};

/// `ZERO_RDII`: smallest non-zero RDII inflow, cfs.
const ZERO_RDII: f64 = 0.0001;

/// `UHTypeWords`.
pub const UH_TYPES: [&str; 3] = ["SHORT", "MEDIUM", "LONG"];

/// A unit hydrograph group (`TUnitHyd`): three unit hydrographs for each month.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct UnitHyd {
    pub id: String,
    /// Rain gage (EPA SWMM's zeroed default is the first gage).
    pub rain_gage: usize,
    pub r: [[f64; 3]; 12],
    /// s.
    pub t_peak: [[i64; 3]; 12],
    /// s.
    pub t_base: [[i64; 3]; 12],
    pub ia_max: [[f64; 3]; 12],
    pub ia_recov: [[f64; 3]; 12],
    pub ia_init: [[f64; 3]; 12],
}

impl UnitHyd {
    /// `rdii_initUnitHyd`.
    #[must_use]
    pub fn new(id: &str) -> Self {
        Self {
            id: id.to_string(),
            rain_gage: 0,
            r: [[0.0; 3]; 12],
            t_peak: [[0; 3]; 12],
            t_base: [[0; 3]; 12],
            ia_max: [[0.0; 3]; 12],
            ia_recov: [[0.0; 3]; 12],
            ia_init: [[0.0; 3]; 12],
        }
    }

    /// `setUnitHydParams`: unit hydrograph `i` (0 short, 1 medium, 2 long) for month `m`
    /// (1 to 12, or 0 for all), from R, T (h), K and the three initial abstraction values.
    pub fn set_params(&mut self, i: usize, m: usize, x: &[f64; 6]) {
        let (m1, m2) = if m == 0 { (0, 11) } else { (m - 1, m - 1) };
        for m in m1..=m2 {
            self.r[m][i] = x[0];
            let t = x[1];
            let k = x[2];
            let t_base = t * (1.0 + k);
            #[allow(clippy::cast_possible_truncation)]
            {
                self.t_peak[m][i] = (t * 3600.) as i64;
                self.t_base[m][i] = (t_base * 3600.) as i64;
            }
            self.ia_max[m][i] = x[3];
            self.ia_recov[m][i] = x[4];
            self.ia_init[m][i] = x[5];
        }
    }
}

/// A node's RDII inflow (`TRdiiInflow`).
#[derive(Debug, Clone, PartialEq)]
pub struct RdiiInflow {
    /// The node, by index.
    pub node: usize,
    /// Its unit hydrograph group.
    pub unit_hyd: usize,
    /// Sewershed area, ft².
    pub area: f64,
}

/// What [`run`] produced.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RdiiRecord {
    /// `RdiiStep`, s.
    pub step: i64,
    /// The nodes with RDII, in node order.
    pub nodes: Vec<usize>,
    /// Each saved set: seconds after the start, and each node's flow (cfs), held for `step`.
    pub flows: Vec<(f64, Vec<f32>)>,
    /// `TotalRainVol`, ft³.
    pub rain_vol: f64,
    /// `TotalRdiiVol`, ft³.
    pub rdii_vol: f64,
    /// `Adjust.rainFactor` as the record leaves it, which EPA SWMM's runoff then starts its
    /// gages with (1 if never set).
    pub rain_factor: f64,
}

/// `validateRdii`.
///
/// # Errors
///
/// EPA SWMM's `ERR_UNITHYD_TIMES` and `ERR_UNITHYD_RATIOS`.
pub fn validate(uhs: &[UnitHyd]) -> Result<(), String> {
    for uh in uhs {
        for m in 0..12 {
            let mut rsum = 0.0;
            for k in 0..3 {
                if uh.t_base[m][k] == 0 {
                    continue;
                }
                if uh.t_peak[m][k] < 0 {
                    return Err(format!("unit hydrograph {}: invalid times", uh.id));
                }
                if uh.r[m][k] < 0.0 {
                    return Err(format!(
                        "unit hydrograph {}: invalid response ratios",
                        uh.id
                    ));
                }
                rsum += uh.r[m][k];
            }
            if rsum > 1.01 {
                return Err(format!(
                    "unit hydrograph {}: invalid response ratios",
                    uh.id
                ));
            }
        }
    }
    Ok(())
}

/// `TUHData`.
#[derive(Debug, Clone, Default)]
struct UhData {
    past_rain: Vec<f64>,
    past_month: Vec<usize>,
    period: usize,
    max_periods: usize,
    has_past_rain: bool,
    dry_seconds: i64,
    ia_used: f64,
}

/// `TUHGroup`.
#[derive(Debug, Clone, Default)]
struct UhGroup {
    is_used: bool,
    rain_interval: i64,
    area: f64,
    rdii: f64,
    gage_date: DateTime,
    last_date: DateTime,
    uh: [UhData; 3],
}

/// `createRdiiFile`: the RDII record over the simulation. `gages` are the validated gages
/// (EPA SWMM reinitialises them before and after), `wet_step` the validated wet step (s),
/// `adjust_rain` the monthly rainfall adjustments, `total_duration` the simulation length (ms).
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
#[must_use]
pub fn run(
    uhs: &[UnitHyd],
    inflows: &[RdiiInflow],
    gages: &[Gage],
    series: &[Series],
    adjust_rain: &[f64; 12],
    u: &Units,
    start: DateTime,
    total_duration: f64,
    wet_step: i64,
) -> RdiiRecord {
    let mut rec = RdiiRecord {
        step: wet_step,
        rain_factor: 1.0,
        ..RdiiRecord::default()
    };
    let mut inflows: Vec<&RdiiInflow> = inflows.iter().collect();
    inflows.sort_by_key(|f| f.node);
    if inflows.is_empty() {
        return rec;
    }
    rec.nodes = inflows.iter().map(|f| f.node).collect();
    // initGageData
    let mut gages: Vec<Gage> = gages.to_vec();
    for g in &mut gages {
        let s = &series[g.series];
        g.init(s, start);
    }
    let rain_gage: Vec<usize> = uhs
        .iter()
        .map(|uh| gages[uh.rain_gage].co_gage.unwrap_or(uh.rain_gage))
        .collect();
    // allocRdiiMemory
    let mut groups: Vec<UhGroup> = uhs
        .iter()
        .map(|uh| {
            // getRainInterval
            let mut ri = wet_step;
            for m in 0..12 {
                for k in 0..3 {
                    if uh.t_peak[m][k] > 0 {
                        let mut t_limb = uh.t_peak[m][k];
                        ri = ri.min(t_limb);
                        t_limb = uh.t_base[m][k] - t_limb;
                        if t_limb > 0 {
                            ri = ri.min(t_limb);
                        }
                    }
                }
            }
            let mut g = UhGroup {
                rain_interval: ri,
                ..UhGroup::default()
            };
            for k in 0..3 {
                // getMaxPeriods
                let mut n_max = 0;
                for m in 0..12 {
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let n = (uh.t_base[m][k] / ri + 1) as usize;
                    n_max = n_max.max(n);
                }
                g.uh[k].max_periods = n_max;
                g.uh[k].past_rain = vec![0.0; n_max];
                g.uh[k].past_month = vec![0; n_max];
            }
            g
        })
        .collect();
    // initUnitHydData
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let month = (month_of_year(start) - 1) as usize;
    for (i, g) in groups.iter_mut().enumerate() {
        for k in 0..3 {
            #[allow(clippy::cast_possible_wrap)]
            let mp = g.uh[k].max_periods as i64;
            g.uh[k].dry_seconds = mp * g.rain_interval + 1;
            g.uh[k].period = g.uh[k].max_periods + 1;
            g.uh[k].has_past_rain = false;
            g.uh[k].ia_used = uhs[i].ia_init[month][k];
        }
        g.gage_date = start;
        g.area = 0.0;
        g.rdii = 0.0;
    }
    for f in &inflows {
        let g = &mut groups[f.unit_hyd];
        g.is_used = true;
        g.last_date = start;
        g.area += f.area;
    }
    let duration = total_duration / 1000.0;
    let mut elapsed = 0.0;
    let mut flows = vec![0.0_f32; inflows.len()];
    #[allow(clippy::cast_precision_loss)]
    let rdii_step = wet_step as f64;
    while elapsed <= duration {
        let current = start + elapsed / datetime::SECS_PER_DAY;
        // getRainfall
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let month = (month_of_year(current) - 1) as usize;
        let mut is_current = vec![false; gages.len()];
        for j in 0..groups.len() {
            let gi = rain_gage[j];
            let ri = groups[j].rain_interval;
            while groups[j].gage_date < current {
                let gage_date = groups[j].gage_date;
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let gm = (month_of_year(gage_date) - 1) as usize;
                rec.rain_factor = adjust_rain[gm];
                if !is_current[gi] {
                    gages[gi].rain_factor = rec.rain_factor;
                    let s = &series[gages[gi].series];
                    gages[gi].set_state(s, gage_date);
                    is_current[gi] = true;
                }
                #[allow(clippy::cast_precision_loss)]
                let rif = ri as f64;
                let rain_depth = gages[gi].rainfall * rif / 3600.0;
                rec.rain_vol += rain_depth / u.raindepth() * groups[j].area;
                for k in 0..3 {
                    let excess =
                        apply_ia(&uhs[j], &mut groups[j].uh[k], k, gage_date, rif, rain_depth);
                    update_dry_period(&mut groups[j].uh[k], excess, ri);
                    let uh = &mut groups[j].uh[k];
                    let mut i = uh.period;
                    if i >= uh.max_periods {
                        i = 0;
                    }
                    uh.past_rain[i] = excess;
                    uh.past_month[i] = month;
                    uh.period = i + 1;
                }
                #[allow(clippy::cast_precision_loss)]
                {
                    groups[j].gage_date = add_seconds(gage_date, ri as f64);
                }
            }
        }
        // getUnitHydRdii
        for (j, g) in groups.iter_mut().enumerate() {
            if !g.is_used || current < g.last_date {
                continue;
            }
            g.last_date = g.gage_date;
            g.rdii = 0.0;
            for k in 0..3 {
                if g.uh[k].has_past_rain {
                    g.rdii += convolve(&uhs[j], &g.uh[k], k, g.rain_interval);
                }
            }
        }
        // getNodeRdii
        let mut has_rdii = false;
        for (n, f) in inflows.iter().enumerate() {
            let mut rdii = groups[f.unit_hyd].rdii * f.area / u.rainfall();
            if rdii < ZERO_RDII {
                rdii = 0.0;
            } else {
                has_rdii = true;
            }
            #[allow(clippy::cast_possible_truncation)]
            {
                flows[n] = rdii as f32;
            }
            if rdii > 0.0 {
                rec.rdii_vol += rdii * rdii_step;
            }
        }
        if has_rdii {
            rec.flows.push((elapsed, flows.clone()));
        }
        elapsed += rdii_step;
    }
    rec
}

/// `applyIA`.
fn apply_ia(
    uh: &UnitHyd,
    d: &mut UhData,
    k: usize,
    date: DateTime,
    dt: f64,
    rain_depth: f64,
) -> f64 {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = (month_of_year(date) - 1) as usize;
    let mut ia = uh.ia_max[m][k] - d.ia_used;
    ia = ia.max(0.0);
    if rain_depth > 0.0 {
        let mut net = rain_depth - ia;
        net = net.max(0.0);
        let ia = rain_depth - net;
        d.ia_used += ia;
        net
    } else {
        d.ia_used -= dt / 86400. * uh.ia_recov[m][k];
        d.ia_used = d.ia_used.max(0.0);
        0.0
    }
}

/// `updateDryPeriod`.
fn update_dry_period(d: &mut UhData, rain_depth: f64, rain_interval: i64) {
    #[allow(clippy::cast_possible_wrap)]
    let mp = d.max_periods as i64;
    if rain_depth > 0.0 {
        if d.dry_seconds >= rain_interval * mp {
            d.past_rain.iter_mut().for_each(|r| *r = 0.0);
            d.period = 0;
        }
        d.dry_seconds = 0;
        d.has_past_rain = true;
    } else {
        d.dry_seconds += rain_interval;
        d.has_past_rain = d.dry_seconds < rain_interval * mp;
    }
}

/// `getUnitHydConvol`.
fn convolve(uh: &UnitHyd, d: &UhData, k: usize, rain_interval: i64) -> f64 {
    let mut rdii = 0.0;
    let p_max = d.max_periods;
    let mut i = if d.period == 0 {
        p_max - 1
    } else {
        d.period - 1
    };
    let mut p = 1;
    while p < p_max {
        let v = d.past_rain[i];
        let m = d.past_month[i];
        if v > 0.0 {
            #[allow(clippy::cast_precision_loss)]
            let t = (p as f64 - 0.5) * rain_interval as f64;
            let u = ordinate(uh, m, k, t) * uh.r[m][k];
            rdii += u * v;
        }
        p += 1;
        i = if i == 0 { p_max - 1 } else { i - 1 };
    }
    rdii
}

/// `getUnitHydOrd`.
fn ordinate(uh: &UnitHyd, m: usize, k: usize, t: f64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let t_base = uh.t_base[m][k] as f64;
    if t >= t_base {
        return 0.0;
    }
    let q_peak = 2. / t_base * 3600.0;
    #[allow(clippy::cast_precision_loss)]
    let t1 = uh.t_peak[m][k] as f64;
    let t2 = t_base - t1;
    let f = if t <= t1 { t / t1 } else { 1.0 - (t - t1) / t2 };
    f.max(0.0) * q_peak
}

//! Hydrology for Inundate (design spec Section 8): EPA SWMM 5.2.4's rain gages, subcatchment
//! runoff, infiltration, LID controls, climate, groundwater and snowmelt, ported from its
//! public-domain source (`runoff.c`, `subcatch.c`, `gage.c`, `infil.c`, `lid.c`, `lidproc.c`,
//! `odesolve.c`, `datetime.c`, `climate.c`, `table.c`, `rain.c`, `gwater.c`, `mathexpr.c`,
//! `snow.c`, `rdii.c`).
//!
//! The port keeps EPA SWMM's internal units (feet, seconds, ft/s, cfs), its unit conversion
//! factors, its calendar arithmetic and its order of operations, so that its arithmetic is
//! EPA SWMM's own: the aim is EPA SWMM's runoff to round-off (spec 8).
//!
//! Runoff here depends on nothing the pipes do: EPA SWMM's paths back from the drainage
//! system to the surface (runon from outfalls, ponding, groundwater that reads a node's state)
//! are not read. So the whole
//! runoff record is computed first ([`Runoff::run`]), and the pipes take each node's inflow
//! from it, interpolated linearly between runoff times as EPA SWMM's routing does
//! (`routing.c`, `addWetWeatherInflows`; `subcatch_getWtdOutflow`).

#![forbid(unsafe_code)]

pub mod climate;
mod cscan;
pub mod datetime;
pub mod gage;
pub mod gwater;
pub mod infil;
pub mod lid;
pub mod mathexpr;
mod odesolve;
pub mod rain;
pub mod rdii;
pub mod snow;
pub mod table;

use climate::{Climate, ClimateInput};
use datetime::{DateTime, add_seconds, month_of_year, time_diff};
use gage::{Gage, Series};
use gwater::{Aquifer, Groundwater, GwTotals};
use infil::{Factors, Infil};
use lid::{Context, DrainTo, LidProc, LidUnit};
use rdii::{RdiiInflow, RdiiRecord, UnitHyd};
use snow::{Snowmelt, Snowpack};

/// EPA SWMM's unit system and its conversion factors (`swmm5.c`, `Ucf`, `Qcf`): EPA's own
/// rounded values, so that conversions are EPA's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Units {
    /// SI (metric) input, otherwise US.
    pub si: bool,
    /// `Qcf` of the file's flow units: user flow units per cfs.
    pub qcf: f64,
}

impl Units {
    /// `UCF(RAINFALL)`: in/h or mm/h per ft/s.
    #[must_use]
    pub fn rainfall(&self) -> f64 {
        if self.si { 1_097_280.0 } else { 43_200.0 }
    }
    /// `UCF(RAINDEPTH)`: in or mm per ft.
    #[must_use]
    pub fn raindepth(&self) -> f64 {
        if self.si { 304.8 } else { 12.0 }
    }
    /// `UCF(EVAPRATE)`: in/day or mm/day per ft/s.
    #[must_use]
    pub fn evaprate(&self) -> f64 {
        if self.si { 26_334_720.0 } else { 1_036_800.0 }
    }
    /// `UCF(LENGTH)`: ft or m per ft.
    #[must_use]
    pub fn length(&self) -> f64 {
        if self.si { 0.3048 } else { 1.0 }
    }
    /// `UCF(LANDAREA)`: acres or hectares per ft².
    #[must_use]
    pub fn landarea(&self) -> f64 {
        if self.si { 0.92903e-5 } else { 2.2956e-5 }
    }
    /// `UCF(GWFLOW)`: cfs per acre or m³/s per hectare, per ft/s.
    #[must_use]
    pub fn gwflow(&self) -> f64 {
        if self.si { 3048.0 } else { 43_560.0 }
    }
    /// `UCF(FLOW)`.
    #[must_use]
    pub fn flow(&self) -> f64 {
        self.qcf
    }
}

/// EPA SWMM's `MIN_RUNOFF`, ft/s.
const MIN_RUNOFF: f64 = 2.314_81e-8;
const MCOEFF: f64 = 1.49;
const MEXP: f64 = 1.666_666_7;
const ODETOL: f64 = 0.0001;

/// Where a subarea's runoff goes (`RunoffRoutingWords`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RouteTo {
    /// The subcatchment's outlet.
    Outlet,
    /// The impervious area.
    Imperv,
    /// The pervious area.
    Perv,
}

/// One of a subcatchment's three subareas (`TSubarea`): impervious without depression
/// storage, impervious with it, and pervious.
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct SubArea {
    pub route_to: Option<RouteTo>,
    pub f_outlet: f64,
    pub n: f64,
    pub f_area: f64,
    pub d_store: f64,
    pub alpha: f64,
    pub inflow: f64,
    pub depth: f64,
    pub runoff: f64,
}

const IMPERV0: usize = 0;
const IMPERV1: usize = 1;
const PERV: usize = 2;

/// A subcatchment's outlet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outlet {
    /// A node, by index.
    Node(usize),
    /// Another (or the same) subcatchment, by index.
    Subcatch(usize),
}

/// A subcatchment (`TSubcatch`) with its state, in EPA SWMM's internal units.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct Subcatch {
    pub id: String,
    pub gage: Option<usize>,
    pub outlet: Outlet,
    /// ft².
    pub area: f64,
    pub frac_imperv: f64,
    /// ft.
    pub width: f64,
    pub slope: f64,
    pub sub_area: [SubArea; 3],
    pub infil: Option<Infil>,
    /// LID units in EPA SWMM's list order (the reverse of the input order).
    pub lids: Vec<LidUnit>,
    pub lid_area: f64,
    lid_perv_area: f64,
    lid_flow_to_perv: f64,
    lid_old_drain_flow: f64,
    lid_new_drain_flow: f64,
    pub rainfall: f64,
    pub old_runoff: f64,
    pub new_runoff: f64,
    pub runon: f64,
    pub evap_loss: f64,
    pub infil_loss: f64,
    /// Monthly conductivity factors (`[ADJUSTMENTS] INFIL`), overriding the global ones.
    pub infil_pattern: Option<[f64; 12]>,
    /// Monthly pervious depression storage factors (`[ADJUSTMENTS] DSTORE`).
    pub dstore_pattern: Option<[f64; 12]>,
    /// Monthly pervious roughness factors (`[ADJUSTMENTS] N-PERV`).
    pub nperv_pattern: Option<[f64; 12]>,
    /// Groundwater (`[GROUNDWATER]`).
    pub groundwater: Option<Groundwater>,
    /// Snow pack (`[SUBCATCHMENTS]`'s snow pack field).
    pub snowpack: Option<Snowpack>,
    /// Snow depth over the subcatchment at the last two runoff times, ft.
    pub old_snow_depth: f64,
    #[allow(missing_docs)]
    pub new_snow_depth: f64,
}

impl Subcatch {
    /// A subcatchment from `[SUBCATCHMENTS]` (`subcatch_readParams`), in user units: area in
    /// acres or hectares, imperviousness and slope in percent, width in ft or m.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        id: &str,
        gage: Option<usize>,
        outlet: Outlet,
        area: f64,
        pct_imperv: f64,
        width: f64,
        pct_slope: f64,
        u: &Units,
    ) -> Self {
        Self {
            id: id.to_string(),
            gage,
            outlet,
            area: area / u.landarea(),
            frac_imperv: pct_imperv.min(100.0) / 100.0,
            width: width / u.length(),
            slope: pct_slope / 100.0,
            sub_area: Default::default(),
            infil: None,
            lids: Vec::new(),
            lid_area: 0.0,
            lid_perv_area: 0.0,
            lid_flow_to_perv: 0.0,
            lid_old_drain_flow: 0.0,
            lid_new_drain_flow: 0.0,
            rainfall: 0.0,
            old_runoff: 0.0,
            new_runoff: 0.0,
            runon: 0.0,
            evap_loss: 0.0,
            infil_loss: 0.0,
            infil_pattern: None,
            dstore_pattern: None,
            nperv_pattern: None,
            groundwater: None,
            snowpack: None,
            old_snow_depth: 0.0,
            new_snow_depth: 0.0,
        }
    }

    /// `[SUBAREAS]` (`subcatch_readSubareaParams`): roughnesses, depression storages (in or
    /// mm), percent impervious area without depression storage, routing and percent routed.
    #[allow(clippy::too_many_arguments)]
    pub fn set_subareas(
        &mut self,
        n_imperv: f64,
        n_perv: f64,
        s_imperv: f64,
        s_perv: f64,
        pct_zero: f64,
        route: RouteTo,
        pct_routed: Option<f64>,
        u: &Units,
    ) {
        let routed = pct_routed.map_or(1.0, |p| p / 100.0);
        let fi = self.frac_imperv;
        let s = &mut self.sub_area;
        s[IMPERV0].n = n_imperv;
        s[IMPERV1].n = n_imperv;
        s[PERV].n = n_perv;
        s[IMPERV0].d_store = 0.0;
        s[IMPERV1].d_store = s_imperv / u.raindepth();
        s[PERV].d_store = s_perv / u.raindepth();
        s[IMPERV0].f_area = fi * pct_zero / 100.0;
        s[IMPERV1].f_area = fi * (1.0 - pct_zero / 100.0);
        s[PERV].f_area = 1.0 - fi;
        for a in s.iter_mut() {
            a.route_to = Some(RouteTo::Outlet);
            a.f_outlet = 1.0;
        }
        let k = if fi == 0.0 || fi == 1.0 {
            RouteTo::Outlet
        } else {
            route
        };
        if k == RouteTo::Imperv && fi != 0.0 {
            s[PERV].route_to = Some(k);
            s[PERV].f_outlet = 1.0 - routed;
        }
        if k == RouteTo::Perv {
            for i in [IMPERV0, IMPERV1] {
                s[i].route_to = Some(k);
                s[i].f_outlet = 1.0 - routed;
            }
        }
    }

    /// `subcatch_getFracPerv`: the pervious fraction of the area, LIDs included.
    fn frac_perv(&self) -> f64 {
        let mut f = 1.0 - self.frac_imperv;
        if self.lid_area > 0.0 {
            f = (f * (self.area - self.lid_area) + self.lid_perv_area) / self.area;
            f = f.min(1.0);
        }
        f
    }

    /// `subcatch_getDepth`.
    fn depth(&self) -> f64 {
        let mut d = 0.0;
        for a in &self.sub_area {
            if a.f_area > 0.0 {
                d += a.depth * a.f_area;
            }
        }
        d
    }

    /// `subcatch_getStorage`, ft³.
    fn storage(&self) -> f64 {
        let mut v = 0.0;
        for a in &self.sub_area {
            v += a.depth * a.f_area;
        }
        let mut lid = 0.0;
        if self.lid_area != 0.0 {
            for u in &self.lids {
                #[allow(clippy::cast_precision_loss)]
                let n = u.number as f64;
                lid += u.water_balance.final_vol * u.area * n;
            }
        }
        v * (self.area - self.lid_area) + lid
    }

    fn drain_target(u: &LidUnit) -> DrainTo {
        match (u.drain_node, u.drain_subcatch) {
            (Some(n), _) => DrainTo::Node(n),
            (None, Some(s)) => DrainTo::Subcatch(s),
            (None, None) => DrainTo::Outlet,
        }
    }
}

/// Runoff volume totals over the run (`RunoffTotals`), ft³.
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Totals {
    pub rainfall: f64,
    pub evap: f64,
    pub infil: f64,
    pub runoff: f64,
    pub drains: f64,
    pub init_storage: f64,
    pub final_storage: f64,
    /// Groundwater totals.
    pub gw: GwTotals,
    pub init_snow: f64,
    pub snow_removed: f64,
    pub final_snow: f64,
}

impl Totals {
    /// EPA SWMM's runoff continuity error, percent (`massbal_getRunoffError`).
    #[must_use]
    pub fn error_pct(&self) -> f64 {
        let i = self.rainfall + self.init_storage + self.init_snow;
        let o = self.evap
            + self.infil
            + self.runoff
            + self.drains
            + self.snow_removed
            + self.final_storage
            + self.final_snow;
        if (i - o).abs() < 1.0 {
            1.0e-6
        } else if i > 0.0 {
            100.0 * (1.0 - o / i)
        } else if o > 0.0 {
            100.0 * (i / o - 1.0)
        } else {
            0.0
        }
    }
}

/// Everything the runoff model needs, in EPA SWMM's internal units.
#[derive(Debug, Clone)]
pub struct Input {
    /// Unit system.
    pub units: Units,
    /// Simulation start (`StartDateTime`).
    pub start: DateTime,
    /// Simulation end (`EndDateTime`).
    pub end: DateTime,
    /// `WET_STEP`, s.
    pub wet_step: i64,
    /// `DRY_STEP`, s.
    pub dry_step: i64,
    /// `DRY_DAYS`.
    pub dry_days: f64,
    /// Evaporation, temperature, wind and monthly adjustments.
    pub climate: ClimateInput,
    /// Time series used by gages.
    pub series: Vec<Series>,
    /// Rain gages.
    pub gages: Vec<Gage>,
    /// Subcatchments, with their LID units.
    pub subcatch: Vec<Subcatch>,
    /// LID controls.
    pub lid_procs: Vec<LidProc>,
    /// Aquifers.
    pub aquifers: Vec<Aquifer>,
    /// `IGNORE_GROUNDWATER`.
    pub ignore_groundwater: bool,
    /// Snow pack parameter sets.
    pub snowmelts: Vec<Snowmelt>,
    /// `IGNORE_SNOWMELT`.
    pub ignore_snowmelt: bool,
    /// Unit hydrograph groups (`[HYDROGRAPHS]`).
    pub unit_hyds: Vec<UnitHyd>,
    /// Nodes' RDII inflows (`[RDII]`).
    pub rdii_inflows: Vec<RdiiInflow>,
    /// `IGNORE_RDII`.
    pub ignore_rdii: bool,
}

/// Per-step volumes of one subcatchment (`subcatch.c`'s shared `V*` variables), ft³.
#[derive(Debug, Default)]
struct Vols {
    evap: f64,
    pevap: f64,
    infil: f64,
    inflow: f64,
    outflow: f64,
    lid_in: f64,
    lid_infil: f64,
    lid_out: f64,
    lid_drain: f64,
    lid_drain_node: f64,
}

/// One subcatchment's reported results at a report time (`subcatch_getResults`), in user
/// units and single precision as EPA SWMM writes them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SubcatchResult {
    /// Rainfall, in/h or mm/h.
    pub rainfall: f32,
    /// Evaporation, in/day or mm/day.
    pub evap: f32,
    /// Infiltration, in/h or mm/h.
    pub infil: f32,
    /// Runoff including LID drain flow, user flow units.
    pub runoff: f32,
    /// Evaporation and infiltration of the runoff step that starts at the report time, when
    /// one ends there: EPA SWMM reports the rates of the step its routing has reached, which
    /// is that one unless a routing step ends exactly at the report time.
    pub losses_next: (f32, f32),
    /// Groundwater flow to the node, user flow units.
    pub gw_flow: f32,
    /// Water table elevation, ft or m.
    pub gw_elev: f32,
    /// Upper zone moisture content.
    pub soil_moist: f32,
    /// The water table elevation and moisture after the runoff step that starts at the report
    /// time, when one ends there (as `losses_next`).
    pub gw_next: (f32, f32),
    /// Snow depth, in or mm.
    pub snow_depth: f32,
}

/// The runoff model (`runoff.c`) and its state.
#[derive(Debug, Clone)]
pub struct Runoff {
    input: Input,
    /// `OldRunoffTime`, ms.
    pub old_time: f64,
    /// `NewRunoffTime`, ms.
    pub new_time: f64,
    total_duration: f64,
    wet_step: i64,
    dry_step: i64,
    is_raining: bool,
    has_runoff: bool,
    has_wet_lids: bool,
    has_snow: bool,
    /// `Snow.removed`, ft³.
    snow_removed: f64,
    climate: Climate,
    /// `InfilFactor` and `Evap.recoveryFactor` as last set.
    factors: Factors,
    /// `gwater.c`'s shared variables.
    gw_shared: gwater::Shared,
    /// Volume totals so far.
    pub totals: Totals,
    /// The RDII record, computed before the run as EPA SWMM does.
    rdii: RdiiRecord,
}

/// A node's inflow from runoff at each runoff time: `(t, Q)` in s after the start and cfs,
/// linear between points as EPA SWMM interpolates it.
pub type NodeRunoff = (usize, Vec<(f64, f64)>);

/// What [`Runoff::run`] produced.
#[derive(Debug, Clone, PartialEq)]
pub struct RunoffRecord {
    /// Each node receiving runoff, with its inflow at every runoff time, cfs.
    pub nodes: Vec<NodeRunoff>,
    /// Report rows: each report time (s after the start) with every subcatchment's results.
    pub reports: Vec<(f64, Vec<SubcatchResult>)>,
    /// Runoff steps taken.
    pub steps: usize,
    /// Volume totals over the run, ft³.
    pub totals: Totals,
    /// The RDII record.
    pub rdii: RdiiRecord,
    /// Each LID unit's detailed report file: its path, as the deck names it, and its text.
    pub lid_reports: Vec<(String, String)>,
}

impl Runoff {
    /// Validates and initialises the model (`project_validate`, `project_init`).
    ///
    /// # Errors
    ///
    /// EPA SWMM's message for an invalid LID control or unit, a gage whose recording interval
    /// is longer than its series' spacing, or two gages sharing a series with different
    /// rain types.
    #[allow(clippy::too_many_lines)]
    pub fn new(mut input: Input) -> Result<Self, String> {
        let u = input.units;
        // lid_validate: processes, then each subcatchment's group.
        for p in &mut input.lid_procs {
            p.validate()?;
        }
        for j in 0..input.subcatch.len() {
            let (area, fi) = (input.subcatch[j].area, input.subcatch[j].frac_imperv);
            let outlet = input.subcatch[j].outlet;
            let infil = input.subcatch[j].infil.clone();
            let sc = &mut input.subcatch[j];
            if sc.lids.is_empty() {
                continue;
            }
            let (mut total, mut from_imp, mut from_perv) = (0.0, 0.0, 0.0);
            for unit in &mut sc.lids {
                let p = &input.lid_procs[unit.lid_index];
                #[allow(clippy::cast_precision_loss)]
                let n = unit.number as f64;
                total += unit.area * n;
                from_imp += unit.from_imperv;
                from_perv += unit.from_perv;
                unit.soil_infil.ks = 0.0;
                if p.soil.thickness > 0.0 {
                    let gp = [
                        p.soil.suction * u.raindepth(),
                        p.soil.k_sat * u.rainfall(),
                        (p.soil.porosity - p.soil.wilt_point) * (1.0 - unit.init_sat),
                    ];
                    unit.soil_infil = infil::GreenAmpt::new(gp, u.rainfall(), u.raindepth())
                        .ok_or_else(|| format!("LID control {}: invalid soil layer", p.id))?;
                }
                if p.lid_type == Some(lid::LidType::VegSwale) {
                    if let Some(Infil::GreenAmpt(g, _)) = &infil {
                        let gp = [g.s * u.raindepth(), g.ks * u.rainfall(), g.imd_max];
                        unit.soil_infil = infil::GreenAmpt::new(gp, u.rainfall(), u.raindepth())
                            .ok_or_else(|| format!("LID control {}: invalid Green-Ampt", p.id))?;
                    }
                    if unit.full_width <= 0.0 {
                        return Err(format!("LID control {}: a swale needs a width", p.id));
                    }
                }
                if fi >= 0.999 {
                    unit.to_perv = false;
                }
                if unit.drain_node.is_none() && unit.drain_subcatch.is_none() {
                    match outlet {
                        Outlet::Node(n) => unit.drain_node = Some(n),
                        Outlet::Subcatch(s) => unit.drain_subcatch = Some(s),
                    }
                }
            }
            if total > 1.001 * area {
                return Err(format!("subcatchment {}: LID area exceeds its area", sc.id));
            }
            if from_imp > 1.001 || from_perv > 1.001 {
                return Err(format!(
                    "subcatchment {}: LIDs treat more than all of its runoff",
                    sc.id
                ));
            }
            if total > 0.999 * area {
                total = area;
            }
            sc.lid_area = total;
        }
        if input.aquifers.is_empty() {
            input.ignore_groundwater = true;
        }
        if input.snowmelts.is_empty() {
            input.ignore_snowmelt = true;
        }
        for a in &input.aquifers {
            a.validate()?;
        }
        // subcatch_validate: groundwater, overland flow coefficients and used gages.
        for sc in &mut input.subcatch {
            if let Some(gw) = &mut sc.groundwater {
                gw.validate(&input.aquifers[gw.aquifer], &sc.id)?;
            }
            let non_lid = sc.area - sc.lid_area;
            for i in 0..3 {
                let area = if i == PERV {
                    (1.0 - sc.frac_imperv) * non_lid
                } else {
                    sc.frac_imperv * non_lid
                };
                let a = &mut sc.sub_area[i];
                a.alpha = 0.0;
                if area > 0.0 && a.n > 0.0 {
                    a.alpha = MCOEFF * sc.width / area * sc.slope.sqrt() / a.n;
                }
            }
            if let Some(g) = sc.gage {
                input.gages[g].is_used = true;
            }
        }
        // gage_validate.
        let mut wet_step = input.wet_step;
        for j in 0..input.gages.len() {
            if !input.gages[j].is_used || input.gages[j].from_file {
                continue;
            }
            let k = input.gages[j].series;
            if let Some(i) = (0..j).find(|&i| {
                input.gages[i].series == k && input.gages[i].is_used && !input.gages[i].from_file
            }) {
                if input.gages[j].rain_type != input.gages[i].rain_type {
                    return Err(format!(
                        "rain gage {j} shares a series with gage {i} but records it differently"
                    ));
                }
                input.gages[j].co_gage = Some(i);
                continue;
            }
            #[allow(clippy::cast_possible_truncation)]
            let gage_interval =
                (input.series[k].dx_min() * datetime::SECS_PER_DAY + 0.5).floor() as i64;
            if gage_interval > 0 && input.gages[j].interval > gage_interval {
                return Err(format!(
                    "rain gage {j}: recording interval longer than its time series' spacing"
                ));
            }
            if input.gages[j].interval < wet_step {
                wet_step = input.gages[j].interval;
            }
        }
        for m in &input.snowmelts {
            m.validate()?;
        }
        let dry_step = input.dry_step.max(wet_step);
        #[allow(clippy::cast_possible_truncation)]
        let total_duration = ((input.end - input.start) * datetime::SECS_PER_DAY).floor() * 1000.0;
        let climate = Climate::new(input.climate.clone(), u.si, input.start.floor())?;
        // rain_open: the RDII record, from the validated gages and wet step.
        let mut rdii = RdiiRecord {
            rain_factor: 1.0,
            ..RdiiRecord::default()
        };
        if !input.ignore_rdii && !input.rdii_inflows.is_empty() {
            rdii::validate(&input.unit_hyds)?;
            if input.gages.is_empty() {
                return Err("RDII needs a rain gage".into());
            }
            rdii = rdii::run(
                &input.unit_hyds,
                &input.rdii_inflows,
                &input.gages,
                &input.series,
                &input.climate.adjust_rain,
                &u,
                input.start,
                total_duration,
                wet_step,
            );
        }
        let mut r = Self {
            input,
            old_time: 0.0,
            new_time: 0.0,
            total_duration,
            wet_step,
            dry_step,
            is_raining: false,
            has_runoff: false,
            has_wet_lids: false,
            has_snow: false,
            snow_removed: 0.0,
            climate,
            factors: Factors::default(),
            gw_shared: gwater::Shared::default(),
            totals: Totals::default(),
            rdii,
        };
        r.init();
        Ok(r)
    }

    /// `project_init` and `massbal_init` for the runoff objects.
    fn init(&mut self) {
        // climate_initState (with the table_tseriesInit after it).
        let end = self.input.end;
        self.climate
            .init(&self.input.series, self.input.start.floor(), end);
        // lid_initState
        let dry_time = self.input.dry_days * datetime::SECS_PER_DAY;
        self.has_wet_lids = false;
        for sc in &mut self.input.subcatch {
            sc.lid_perv_area = 0.0;
            sc.lid_flow_to_perv = 0.0;
            sc.lid_old_drain_flow = 0.0;
            sc.lid_new_drain_flow = 0.0;
            for u in &mut sc.lids {
                let p = &self.input.lid_procs[u.lid_index];
                u.surface_depth = 0.0;
                u.storage_depth = 0.0;
                u.soil_moisture = 0.0;
                u.pave_depth = 0.0;
                u.dry_time = dry_time;
                u.vol_treated = 0.0;
                u.next_regen_day = p.pavement.regen_days;
                let mut init_vol = 0.0;
                if p.soil.thickness > 0.0 {
                    u.soil_moisture =
                        p.soil.wilt_point + u.init_sat * (p.soil.porosity - p.soil.wilt_point);
                    init_vol += u.soil_moisture * p.soil.thickness;
                }
                if p.storage.thickness > 0.0 {
                    u.storage_depth = u.init_sat * p.storage.thickness;
                    init_vol += u.storage_depth * p.storage.void_frac;
                }
                if u.init_sat > 0.0 {
                    self.has_wet_lids = true;
                }
                u.water_balance = lid::WaterBalance {
                    init_vol,
                    final_vol: init_vol,
                    ..lid::WaterBalance::default()
                };
                u.old_drain_flow = 0.0;
                u.new_drain_flow = 0.0;
                u.old_flux_rates = [0.0; 4];
                if u.soil_infil.ks > 0.0 {
                    u.soil_infil.init();
                }
                if p.is_pervious() {
                    #[allow(clippy::cast_precision_loss)]
                    let n = u.number as f64;
                    sc.lid_perv_area += u.area * n;
                }
            }
        }
        for j in 0..self.input.gages.len() {
            let s = self.input.gages[j].series;
            let start = self.input.start;
            let series = &self.input.series[s];
            // EPA SWMM's global rainfall factor, as the RDII record left it.
            self.input.gages[j].rain_factor = self.rdii.rain_factor;
            self.input.gages[j].init(series, start);
        }
        for sc in &mut self.input.subcatch {
            sc.rainfall = 0.0;
            sc.old_runoff = 0.0;
            sc.new_runoff = 0.0;
            sc.runon = 0.0;
            sc.evap_loss = 0.0;
            sc.infil_loss = 0.0;
            sc.old_snow_depth = 0.0;
            sc.new_snow_depth = 0.0;
            if let Some(i) = &mut sc.infil {
                i.init();
            }
            for a in &mut sc.sub_area {
                a.depth = 0.0;
                a.inflow = 0.0;
                a.runoff = 0.0;
            }
        }
        for sc in &mut self.input.subcatch {
            let fp = sc.frac_perv();
            if let Some(gw) = &mut sc.groundwater {
                gw.init(&self.input.aquifers[gw.aquifer], fp);
            }
            if let Some(p) = &mut sc.snowpack {
                sc.new_snow_depth = p.init(&self.input.snowmelts[p.index], sc.frac_imperv);
            }
        }
        self.totals.init_storage = self.input.subcatch.iter().map(Subcatch::storage).sum();
        self.totals.gw.init_storage = self.gw_storage();
        self.totals.init_snow = self.snow_cover();
    }

    /// The subcatchments, with their current state.
    #[must_use]
    pub fn subcatchments(&self) -> &[Subcatch] {
        &self.input.subcatch
    }

    /// Simulation length, ms (`TotalDuration`).
    #[must_use]
    pub fn total_duration(&self) -> f64 {
        self.total_duration
    }

    /// `getDateTime`: the date of an elapsed time in ms.
    fn date_of(&self, ms: f64) -> DateTime {
        add_seconds(self.input.start, (ms + 1.0) / 1000.0)
    }

    /// `runoff_getTimeStep`.
    fn time_step(&self, date: DateTime) -> i64 {
        let mut max_step = self.dry_step;
        let ts = time_diff(self.climate.next_evap_date(), date);
        if ts > 0 && ts < max_step {
            max_step = ts;
        }
        for g in &self.input.gages {
            let ts = time_diff(g.next_rain_date(date), date);
            if ts > 0 && ts < max_step {
                max_step = ts;
            }
        }
        let step = if self.is_raining || self.has_snow || self.has_runoff || self.has_wet_lids {
            self.wet_step
        } else {
            self.dry_step
        };
        step.min(max_step)
    }

    /// `runoff_execute`: one runoff step.
    ///
    /// # Errors
    ///
    /// A time step that is not positive.
    pub fn execute(&mut self) -> Result<(), String> {
        let date = self.date_of(self.new_time);
        let new_day =
            self.climate
                .set_state(date, self.input.start, self.input.end, &self.input.series)?;
        if new_day {
            let season = self.climate.season;
            for m in &mut self.input.snowmelts {
                m.set_melt_coeffs(season);
            }
        }
        if self.input.subcatch.is_empty() {
            self.old_time = self.new_time;
            #[allow(clippy::cast_precision_loss)]
            let dry = self.dry_step as f64;
            self.new_time = (self.new_time + dry * 1000.).min(self.total_duration);
            return Ok(());
        }
        self.is_raining = false;
        for j in 0..self.input.gages.len() {
            if let Some(c) = self.input.gages[j].co_gage {
                if self.input.gages[j].is_used {
                    self.input.gages[j].rainfall = self.input.gages[c].rainfall;
                }
            } else {
                let s = self.input.gages[j].series;
                let series = &self.input.series[s];
                self.input.gages[j].rain_factor = self.climate.rain_factor;
                self.input.gages[j].set_state(series, date);
            }
            if self.input.gages[j].rainfall > 0.0 {
                self.is_raining = true;
            }
        }
        let step = self.time_step(date);
        if step <= 0 {
            return Err(format!("runoff time step {step} s"));
        }
        #[allow(clippy::cast_precision_loss)]
        let mut runoff_step = step as f64;
        self.old_time = self.new_time;
        self.new_time += 1000. * runoff_step;
        if self.new_time > self.total_duration {
            runoff_step = (self.total_duration - self.old_time) / 1000.0;
            self.new_time = self.total_duration;
        }
        for sc in &mut self.input.subcatch {
            sc.old_runoff = sc.new_runoff;
            sc.old_snow_depth = sc.new_snow_depth;
            for a in &mut sc.sub_area {
                a.inflow = 0.0;
            }
            if !sc.lids.is_empty() {
                sc.lid_old_drain_flow = sc.lid_new_drain_flow;
                sc.lid_new_drain_flow = 0.0;
                for u in &mut sc.lids {
                    u.old_drain_flow = u.new_drain_flow;
                    u.new_drain_flow = 0.0;
                }
            }
        }
        for j in 0..self.input.subcatch.len() {
            if self.input.subcatch[j].area == 0.0 {
                continue;
            }
            self.get_runon(j);
            if !self.input.ignore_snowmelt {
                self.plow_snow(j, runoff_step);
            }
        }
        self.has_snow = false;
        self.has_runoff = false;
        self.has_wet_lids = false;
        for j in 0..self.input.subcatch.len() {
            if self.input.subcatch[j].area == 0.0 {
                continue;
            }
            if self.get_runoff(j, runoff_step)? > 0.0 {
                self.has_runoff = true;
            }
            if self.input.subcatch[j].new_snow_depth > 0.0 {
                self.has_snow = true;
            }
        }
        for sc in &mut self.input.subcatch {
            sc.runon = 0.0;
        }
        Ok(())
    }

    /// `subcatch_addRunonFlow`: `q` cfs onto subcatchment `k`.
    fn add_runon_flow(&mut self, k: usize, q: f64) {
        let sc = &mut self.input.subcatch[k];
        if sc.area <= 0.0 {
            return;
        }
        let non_lid = sc.area - sc.lid_area;
        let q = if non_lid > 0.0 {
            q / non_lid
        } else {
            q / sc.area
        };
        sc.runon += q;
        for a in &mut sc.sub_area {
            a.inflow += q;
        }
    }

    /// `subcatch_getRunon`.
    fn get_runon(&mut self, j: usize) {
        if let Outlet::Subcatch(k) = self.input.subcatch[j].outlet
            && k != j
        {
            let q = self.input.subcatch[j].old_runoff;
            self.add_runon_flow(k, q);
        }
        // lid_addDrainRunon
        if self.input.subcatch[j].lid_area > 0.0 {
            let drains: Vec<(usize, f64)> = self.input.subcatch[j]
                .lids
                .iter()
                .filter_map(|u| match Subcatch::drain_target(u) {
                    DrainTo::Subcatch(k) if k != j => Some((k, u.old_drain_flow)),
                    _ => None,
                })
                .collect();
            for (k, q) in drains {
                self.add_runon_flow(k, q);
            }
        }
        let sc = &mut self.input.subcatch[j];
        let s = &mut sc.sub_area;
        if sc.frac_imperv < 1.0 && s[IMPERV0].route_to == Some(RouteTo::Perv) {
            let q1 = s[IMPERV0].runoff * s[IMPERV0].f_area;
            let q2 = s[IMPERV1].runoff * s[IMPERV1].f_area;
            let q = q1 + q2;
            s[PERV].inflow += q * (1.0 - s[IMPERV0].f_outlet) / s[PERV].f_area;
        }
        if sc.frac_imperv > 0.0
            && s[PERV].route_to == Some(RouteTo::Imperv)
            && s[IMPERV1].f_area > 0.0
        {
            let q = s[PERV].runoff;
            s[IMPERV1].inflow += q * (1.0 - s[PERV].f_outlet) * s[PERV].f_area / s[IMPERV1].f_area;
        }
        if sc.lid_area > 0.0 && sc.frac_imperv < 1.0 {
            let perv_area = s[PERV].f_area * (sc.area - sc.lid_area);
            let q = sc.lid_flow_to_perv;
            if perv_area > 0.0 {
                s[PERV].inflow += q / perv_area;
            }
        }
    }

    /// `gwater_getGroundwater` for subcatchment `j`.
    fn groundwater(&mut self, j: usize, evap: f64, infil: f64, tstep: f64) -> Result<(), String> {
        let u = self.input.units;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let month = month_of_year(self.date_of(self.new_time)) as usize;
        let evap_rate = self.climate.evap_rate;
        let sc = &mut self.input.subcatch[j];
        let (area, fp) = (sc.area, sc.frac_perv());
        let Some(gw) = &mut sc.groundwater else {
            return Ok(());
        };
        let a = &self.input.aquifers[gw.aquifer];
        let v = gwater::step(
            gw,
            a,
            &mut self.gw_shared,
            u,
            area,
            fp,
            evap,
            infil,
            evap_rate,
            month,
            tstep,
        )
        .map_err(|e| format!("subcatchment {}: {e}", sc.id))?;
        if let Some(v) = v {
            let t = &mut self.totals.gw;
            t.infil += v.infil;
            t.upper_evap += v.upper_evap;
            t.lower_evap += v.lower_evap;
            t.lower_perc += v.lower_perc;
            t.gwater += v.gwater;
        }
        Ok(())
    }

    /// Snow cover of all subcatchments, ft³ (`snow_getSnowCover`).
    fn snow_cover(&self) -> f64 {
        let mut v = 0.0;
        for sc in &self.input.subcatch {
            if let Some(p) = &sc.snowpack {
                v += p.cover() * (sc.area - sc.lid_area);
            }
        }
        v
    }

    /// `snow_plowSnow` for subcatchment `j`.
    fn plow_snow(&mut self, j: usize, tstep: f64) {
        let Some(p) = &self.input.subcatch[j].snowpack else {
            return;
        };
        let k = p.index;
        let to_perv = self.input.snowmelts[k]
            .to_subcatch
            .and_then(|t| self.input.subcatch[t].snowpack.as_ref())
            .map_or(0.0, |q| q.f_area[snow::PERV]);
        let (_, snowfall) = self.precip(j);
        let m = &self.input.snowmelts[k];
        let sc = &mut self.input.subcatch[j];
        let area = sc.area - sc.lid_area;
        let p = sc.snowpack.as_mut().expect("checked above");
        let (removed, send) = snow::plow(p, m, area, snowfall, tstep, to_perv);
        self.snow_removed += removed;
        if let Some((t, d)) = send
            && let Some(q) = &mut self.input.subcatch[t].snowpack
        {
            q.wsnow[snow::PERV] += d;
        }
    }

    /// `gage_getPrecip` for subcatchment `j`'s gage: rainfall and snowfall, ft/s.
    fn precip(&self, j: usize) -> (f64, f64) {
        let u = self.input.units;
        let Some(g) = self.input.subcatch[j].gage else {
            return (0.0, 0.0);
        };
        let g = &self.input.gages[g];
        if !self.input.ignore_snowmelt && self.climate.ta <= self.climate.input().snotmp {
            (0.0, g.rainfall * g.snow_factor / u.rainfall())
        } else {
            (g.rainfall / u.rainfall(), 0.0)
        }
    }

    /// Groundwater storage of all subcatchments, ft³ (`massbal.c`).
    fn gw_storage(&self) -> f64 {
        let mut v = 0.0;
        for sc in &self.input.subcatch {
            if let Some(gw) = &sc.groundwater {
                v += gw.volume(&self.input.aquifers[gw.aquifer]) * sc.area;
            }
        }
        v
    }

    /// `subcatch_getRunoff`: returns the runoff generated, ft/s.
    fn get_runoff(&mut self, j: usize, tstep: f64) -> Result<f64, String> {
        let mut v = Vols::default();
        let (rainfall, snowfall) = self.precip(j);
        let weather = snow::Weather::of(&self.climate);
        let ignore_snow = self.input.ignore_snowmelt;
        let evap = self.climate.evap_rate;
        let dry_only = self.climate.dry_only();
        // infil_setInfilFactor, with the month of the step's start (OldRunoffTime).
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let month = (month_of_year(self.date_of(self.old_time)) - 1) as usize;
        let sc = &mut self.input.subcatch[j];
        let factors = Factors {
            infil: sc
                .infil_pattern
                .map_or(self.climate.hydcon_factor, |p| p[month]),
            recovery: self.climate.recovery_factor,
        };
        self.factors = factors;
        // The aquifer's room for infiltration (subcatch.c, getPervInfil).
        let max_infil = match &sc.groundwater {
            Some(gw) if !self.input.ignore_groundwater => Some(gw.max_infil_vol / tstep),
            _ => None,
        };
        let non_lid = sc.area - sc.lid_area;
        let v_runon = sc.runon * tstep * non_lid;
        v.inflow = v_runon + sc.depth() * non_lid;
        // getNetPrecip
        sc.rainfall = rainfall + snowfall;
        let mut net_precip = [rainfall + snowfall; 3];
        if let Some(p) = &mut sc.snowpack
            && !ignore_snow
        {
            let (net, depth) = snow::melt(
                p,
                &self.input.snowmelts[p.index],
                &weather,
                sc.frac_imperv,
                rainfall,
                snowfall,
                tstep,
            );
            net_precip = net;
            sc.new_snow_depth = depth;
        }
        let evap_rate = if dry_only && sc.rainfall > 0.0 {
            0.0
        } else {
            evap
        };
        let mut runoff = 0.0;
        if non_lid > 0.0 {
            for i in 0..3 {
                let area = non_lid * sc.sub_area[i].f_area;
                let r = subarea_runoff(
                    sc,
                    i,
                    area,
                    net_precip[i],
                    evap_rate,
                    tstep,
                    factors,
                    month,
                    max_infil,
                    &mut v,
                );
                sc.sub_area[i].runoff = r;
                runoff += r * area;
            }
        }
        if sc.lid_area > 0.0 {
            self.lid_runoff(j, tstep, &mut v);
        }
        if !self.input.ignore_groundwater {
            self.groundwater(j, v.pevap, v.infil + v.lid_infil, tstep)?;
        }
        let sc = &mut self.input.subcatch[j];
        let area = sc.area;
        sc.evap_loss = v.evap / tstep / area;
        sc.infil_loss = (v.infil + v.lid_infil) / tstep / area;
        let mut v_outflow = v.outflow - v.lid_in + v.lid_out;
        sc.new_runoff = v_outflow / tstep;
        let v_rain = sc.rainfall * tstep * area;
        if matches!(sc.outlet, Outlet::Subcatch(k) if k != j) {
            v_outflow = 0.0;
        }
        self.totals.rainfall += v_rain;
        self.totals.evap += v.evap;
        self.totals.infil += v.infil + v.lid_infil;
        self.totals.runoff += v_outflow;
        self.totals.drains += v.lid_drain_to_node();
        Ok(runoff / area)
    }

    /// `lid_getRunoff`.
    fn lid_runoff(&mut self, j: usize, tstep: f64, v: &mut Vols) {
        let u = self.input.units;
        let factors = self.factors;
        let old_time = self.old_time;
        let new_time = self.new_time;
        let new_date = self.date_of(new_time);
        let sc = &mut self.input.subcatch[j];
        if sc.lids.is_empty() {
            return;
        }
        let evap_rate = if self.climate.dry_only() && sc.rainfall > 0.0 {
            0.0
        } else {
            self.climate.evap_rate
        };
        // findNativeInfil
        let non_lid = sc.area - sc.lid_area;
        let native_infil = if non_lid > 0.0 && sc.frac_imperv < 1.0 {
            v.infil / non_lid / tstep
        } else {
            let depth = lid_surface_depth(sc, &self.input.lid_procs);
            let (rain, runon) = (sc.rainfall, sc.runon);
            sc.infil
                .as_mut()
                .map_or(0.0, |i| i.infil(factors, tstep, rain, runon, depth))
        };
        let (mut q_imperv, mut q_perv) = (0.0, 0.0);
        if sc.area > sc.lid_area {
            let s = &sc.sub_area;
            let mut q = 0.0;
            for i in [IMPERV0, IMPERV1] {
                q += s[i].runoff * s[i].f_area;
            }
            if s[IMPERV0].route_to == Some(RouteTo::Perv) && sc.frac_imperv < 1.0 {
                q *= s[IMPERV0].f_outlet;
            }
            q_imperv = q * non_lid;
            let mut q = s[PERV].runoff * s[PERV].f_area;
            if s[PERV].route_to == Some(RouteTo::Imperv) && sc.frac_imperv > 0.0 {
                q *= s[PERV].f_outlet;
            }
            q_perv = q * non_lid;
        }
        let ctx = Context {
            evap: evap_rate,
            infil: native_infil,
            max_infil: match &sc.groundwater {
                Some(gw) if !self.input.ignore_groundwater => gw.max_infil_vol / tstep,
                _ => 1.0e10,
            },
            tstep,
            ucf_rainfall: u.rainfall(),
            ucf_raindepth: u.raindepth(),
            old_runoff_time_ms: old_time,
            new_runoff_time_ms: new_time,
            new_date,
            factors,
        };
        let (mut q_runoff, mut q_drain, mut q_return) = (0.0, 0.0, 0.0);
        let (area, lid_area_total, rainfall, runon, out) =
            (sc.area, sc.lid_area, sc.rainfall, sc.runon, sc.outlet);
        for unit in &mut sc.lids {
            #[allow(clippy::cast_precision_loss)]
            let lid_area = unit.area * unit.number as f64;
            if lid_area <= 0.0 {
                continue;
            }
            let p = &self.input.lid_procs[unit.lid_index];
            let mut inflow = (q_imperv * unit.from_imperv + q_perv * unit.from_perv) / lid_area;
            v.lid_in += inflow * lid_area * tstep;
            let rain_in = if p.lid_type == Some(lid::LidType::RainBarrel) && p.storage.covered {
                0.0
            } else {
                rainfall
            };
            inflow += rain_in;
            if area == lid_area_total {
                inflow += runon;
            }
            // evalLidUnit
            let fl = lid::get_outflow(p, unit, inflow, &ctx);
            let mut lid_runoff = fl.surface_outflow * lid_area;
            let mut lid_drain = fl.drain * lid_area;
            if unit.to_perv && area > lid_area_total {
                q_return += lid_runoff;
                lid_runoff = 0.0;
                let same = match out {
                    Outlet::Node(n) => unit.drain_node == Some(n) && unit.drain_subcatch.is_none(),
                    Outlet::Subcatch(s) => {
                        unit.drain_subcatch == Some(s) && unit.drain_node.is_none()
                    }
                };
                if same {
                    q_return += lid_drain;
                    lid_drain = 0.0;
                }
            }
            if unit.drain_node.is_some() {
                v.lid_drain_node += lid_drain * tstep;
            }
            unit.new_drain_flow = lid_drain;
            v.evap += fl.evap * tstep * lid_area;
            v.lid_infil += fl.infil * tstep * lid_area;
            if p.is_pervious() {
                v.pevap += fl.evap * tstep * lid_area;
            }
            if rainfall > MIN_RUNOFF {
                unit.dry_time = 0.0;
            } else {
                unit.dry_time += tstep;
            }
            if fl.wet {
                self.has_wet_lids = true;
            }
            q_runoff += lid_runoff;
            q_drain += lid_drain;
        }
        sc.lid_new_drain_flow = q_drain;
        sc.lid_flow_to_perv = q_return;
        v.lid_out = q_runoff * tstep;
        v.lid_drain = q_drain * tstep;
    }

    /// `subcatch_getResults` at weight `f` between the last two runoff times.
    fn results(&self, j: usize, f: f64) -> SubcatchResult {
        let u = self.input.units;
        let sc = &self.input.subcatch[j];
        let f1 = 1.0 - f;
        #[allow(clippy::cast_possible_truncation)]
        let rainfall = sc
            .gage
            .map_or(0.0_f32, |g| self.input.gages[g].report_rainfall as f32);
        let mut runoff = f1 * sc.old_runoff + f * sc.new_runoff;
        if sc.lid_area > 0.0 {
            runoff += f1 * sc.lid_old_drain_flow + f * sc.lid_new_drain_flow;
        }
        if runoff < MIN_RUNOFF * sc.area {
            runoff = 0.0;
        }
        let (gw_flow, gw_elev, soil_moist) = match &sc.groundwater {
            Some(gw) => {
                let z = (f1 * gw.old_flow + f * gw.new_flow) * sc.area * u.flow();
                (z, gw.water_table_now() * u.length(), gw.theta)
            }
            None => (0.0, 0.0, 0.0),
        };
        let snow = (f1 * sc.old_snow_depth + f * sc.new_snow_depth) * u.raindepth();
        #[allow(clippy::cast_possible_truncation)]
        SubcatchResult {
            snow_depth: snow as f32,
            gw_flow: gw_flow as f32,
            gw_elev: gw_elev as f32,
            soil_moist: soil_moist as f32,
            gw_next: (gw_elev as f32, soil_moist as f32),
            rainfall,
            evap: (sc.evap_loss * u.evaprate()) as f32,
            infil: (sc.infil_loss * u.rainfall()) as f32,
            runoff: (runoff * u.flow()) as f32,
            losses_next: (
                (sc.evap_loss * u.evaprate()) as f32,
                (sc.infil_loss * u.rainfall()) as f32,
            ),
        }
    }

    /// Each node's runoff inflow now (cfs): surface runoff of the subcatchments draining to it
    /// and LID drain flow sent to it, as EPA SWMM's routing adds them
    /// (`addWetWeatherInflows`, `addLidDrainInflows`).
    fn node_inflows(&self, out: &mut [f64]) {
        out.iter_mut().for_each(|q| *q = 0.0);
        for sc in &self.input.subcatch {
            if sc.area == 0.0 {
                continue;
            }
            if let Outlet::Node(n) = sc.outlet {
                out[n] += sc.new_runoff;
            }
            for u in &sc.lids {
                if let Some(n) = u.drain_node {
                    out[n] += u.new_drain_flow;
                }
            }
        }
        // addGroundwaterInflows
        for sc in &self.input.subcatch {
            if let Some(gw) = &sc.groundwater {
                out[gw.node] += gw.new_flow * sc.area;
            }
        }
    }

    /// Runs the whole period: every runoff step, each node's inflow at every runoff time, and
    /// every subcatchment's results at each report time (EPA SWMM's `output_saveResults` when
    /// its routing reaches the report time exactly). `n_nodes` is the number of nodes,
    /// `report_step` the report interval in s.
    ///
    /// # Errors
    ///
    /// As [`Runoff::execute`].
    pub fn run(mut self, n_nodes: usize, report_step: f64) -> Result<RunoffRecord, String> {
        let mut q = vec![0.0; n_nodes];
        let mut receives = vec![false; n_nodes];
        for sc in &self.input.subcatch {
            if let Outlet::Node(n) = sc.outlet {
                receives[n] = true;
            }
            for u in &sc.lids {
                if let Some(n) = u.drain_node {
                    receives[n] = true;
                }
            }
            if let Some(gw) = &sc.groundwater {
                receives[gw.node] = true;
            }
        }
        let nodes: Vec<usize> = (0..n_nodes).filter(|&n| receives[n]).collect();
        let mut series: Vec<Vec<(f64, f64)>> = vec![vec![(0.0, 0.0)]; nodes.len()];
        let mut reports: Vec<(f64, Vec<SubcatchResult>)> = Vec::new();
        // A report time that a runoff step ends on, waiting for the next step's losses.
        let mut pending: Option<usize> = None;
        let mut steps = 0;
        let mut k = 1.0;
        while k * report_step * 1000.0 <= self.total_duration + 1e-6 {
            let t = k * report_step * 1000.0;
            while self.new_time < t {
                self.execute()?;
                steps += 1;
                self.fill_losses(&mut reports, &mut pending);
                self.node_inflows(&mut q);
                for (s, &n) in series.iter_mut().zip(&nodes) {
                    s.push((self.new_time / 1000.0, q[n]));
                }
            }
            let date = self.date_of(t);
            for g in 0..self.input.gages.len() {
                if let Some(c) = self.input.gages[g].co_gage {
                    self.input.gages[g].report_rainfall = self.input.gages[c].report_rainfall;
                } else {
                    self.input.gages[g].set_report_rainfall(date);
                }
            }
            let f = (t - self.old_time) / (self.new_time - self.old_time);
            reports.push((
                t / 1000.0,
                (0..self.input.subcatch.len())
                    .map(|j| self.results(j, f))
                    .collect(),
            ));
            if self.new_time == t {
                pending = Some(reports.len() - 1);
            }
            k += 1.0;
        }
        while self.new_time < self.total_duration {
            self.execute()?;
            steps += 1;
            self.fill_losses(&mut reports, &mut pending);
            self.node_inflows(&mut q);
            for (s, &n) in series.iter_mut().zip(&nodes) {
                s.push((self.new_time / 1000.0, q[n]));
            }
        }
        self.totals.final_storage = self.input.subcatch.iter().map(Subcatch::storage).sum();
        self.totals.gw.final_storage = self.gw_storage();
        self.totals.final_snow = self.snow_cover();
        self.totals.snow_removed = self.snow_removed;
        Ok(RunoffRecord {
            nodes: nodes.into_iter().zip(series).collect(),
            reports,
            steps,
            totals: self.totals,
            rdii: self.rdii,
            lid_reports: self
                .input
                .subcatch
                .iter_mut()
                .flat_map(|sc| sc.lids.iter_mut().filter_map(|u| u.rpt.take()))
                .map(|r| (r.path, r.text))
                .collect(),
        })
    }
}

impl Runoff {
    /// Sets the next step's losses of a report waiting for them.
    fn fill_losses(&self, reports: &mut [(f64, Vec<SubcatchResult>)], pending: &mut Option<usize>) {
        let u = self.input.units;
        if let Some(i) = pending.take() {
            for (r, sc) in reports[i].1.iter_mut().zip(&self.input.subcatch) {
                #[allow(clippy::cast_possible_truncation)]
                {
                    r.losses_next = (
                        (sc.evap_loss * u.evaprate()) as f32,
                        (sc.infil_loss * u.rainfall()) as f32,
                    );
                    if let Some(gw) = &sc.groundwater {
                        r.gw_next = ((gw.water_table_now() * u.length()) as f32, gw.theta as f32);
                    }
                }
            }
        }
    }
}

impl Vols {
    fn lid_drain_to_node(&self) -> f64 {
        self.lid_drain_node
    }
}

/// `getSurfaceDepth` (`lid.c`): ponded depth over a subcatchment's LIDs, ft.
fn lid_surface_depth(sc: &Subcatch, procs: &[LidProc]) -> f64 {
    if sc.lids.is_empty() || sc.lid_area == 0.0 {
        return 0.0;
    }
    let mut depth = 0.0;
    for u in &sc.lids {
        #[allow(clippy::cast_precision_loss)]
        let n = u.number as f64;
        depth += u.surface_depth * procs[u.lid_index].surface.void_frac * u.area * n;
    }
    depth / sc.lid_area
}

/// `getSubareaRunoff`: runoff of subarea `i` over `area` ft², ft/s.
#[allow(clippy::too_many_arguments)]
fn subarea_runoff(
    sc: &mut Subcatch,
    i: usize,
    area: f64,
    precip: f64,
    evap: f64,
    tstep: f64,
    factors: Factors,
    month: usize,
    max_infil: Option<f64>,
    v: &mut Vols,
) -> f64 {
    if area == 0.0 {
        return 0.0;
    }
    let mut t_runoff = tstep;
    let mut surf_moisture = sc.sub_area[i].depth / tstep;
    let surf_evap = surf_moisture.min(evap);
    let mut infil = 0.0;
    if i == PERV {
        let (inflow, depth) = (sc.sub_area[i].inflow, sc.sub_area[i].depth);
        // An unset infiltration object is EPA SWMM's zeroed Horton object: no infiltration.
        infil = sc
            .infil
            .as_mut()
            .map_or(0.0, |o| o.infil(factors, tstep, precip, inflow, depth));
        if let Some(m) = max_infil {
            infil = infil.min(m);
        }
    }
    let (dstore_pattern, nperv_pattern) = (sc.dstore_pattern, sc.nperv_pattern);
    let a = &mut sc.sub_area[i];
    a.inflow += precip;
    surf_moisture += a.inflow;
    v.inflow += precip * area * tstep;
    v.evap += surf_evap * area * tstep;
    if i == PERV {
        // EPA SWMM 5.2.4 adds the running total here (Vpevap += Vevap), as written.
        v.pevap += v.evap;
    }
    v.infil += infil * area * tstep;
    let mut alpha = a.alpha;
    let mut d_store = a.d_store;
    // adjustSubareaParams: monthly pervious depression storage and roughness.
    if i == PERV {
        if let Some(p) = dstore_pattern {
            let f = p[month];
            if f >= 0.0 {
                d_store *= f;
            }
        }
        if let Some(p) = nperv_pattern {
            let f = p[month];
            if f <= 0.0 {
                alpha = 0.0;
            } else {
                alpha /= f;
            }
        }
    }
    if surf_evap + infil >= surf_moisture {
        a.depth = 0.0;
    } else {
        a.inflow -= surf_evap + infil;
        update_ponded_depth(a, alpha, d_store, &mut t_runoff);
    }
    // findSubareaRunoff
    let x_depth = a.depth - d_store;
    let mut runoff = 0.0;
    if x_depth > infil::ZERO {
        if a.n > 0.0 {
            runoff = alpha * x_depth.powf(MEXP);
        } else {
            runoff = x_depth / t_runoff;
            a.depth = d_store;
        }
    }
    v.outflow += a.f_outlet * runoff * area * tstep;
    runoff
}

/// `updatePondedDepth`.
fn update_ponded_depth(a: &mut SubArea, alpha: f64, d_store: f64, dt: &mut f64) {
    let ix = a.inflow;
    let mut tx = *dt;
    if a.depth + ix * tx <= d_store {
        a.depth += ix * tx;
    } else {
        let dx = d_store - a.depth;
        if dx > 0.0 && ix > 0.0 {
            tx -= dx / ix;
            a.depth = d_store;
        }
        if alpha > 0.0 && tx > 0.0 {
            let mut d = a.depth;
            odesolve::integrate(&mut d, 0.0, tx, ODETOL, tx, |_, d| {
                let rx = d - d_store;
                let rx = if rx < 0.0 { 0.0 } else { alpha * rx.powf(MEXP) };
                ix - rx
            });
            a.depth = d;
        } else {
            if tx < 0.0 {
                tx = 0.0;
            }
            a.depth += ix * tx;
        }
    }
    if a.depth < 0.0 {
        a.depth = 0.0;
    }
    *dt = tx;
}

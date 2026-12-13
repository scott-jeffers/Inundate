//! EPA SWMM 5.2.4's groundwater (`gwater.c`, L. Rossman, US EPA; public domain), ported
//! exactly: each subcatchment's two-zone aquifer (an unsaturated upper zone and a saturated
//! lower zone), its percolation, evaporation and deep losses, and its lateral flow to a node,
//! by EPA SWMM's flow equation or a custom expression (`[GWF]`).
//!
//! EPA SWMM's groundwater flow can depend on the drainage system: on the receiving node's
//! water depth (through `Hsw`) and, for flow from the node into the aquifer, on the node's
//! inflow and volume. Inundate computes runoff before routing, so a model that needs either
//! is refused: [`Groundwater::reads_node_depth`] finds the first statically, and a negative
//! flow is refused when it arises.

use crate::Units;
use crate::mathexpr::Expr;
use crate::odesolve;

/// `GWTOL`: the ODE solver's tolerance.
const GWTOL: f64 = 0.0001;
/// `XTOL`: tolerance for moisture and depth.
const XTOL: f64 = 0.001;

/// EPA SWMM's groundwater variable names (`GWVarWords`), in index order.
pub const VAR_WORDS: [&str; 11] = [
    "HGW", "HSW", "HCB", "HGS", "KS", "K", "THETA", "PHI", "FI", "FU", "A",
];
const HSW: usize = 1;

/// `getVariableIndex` (`findmatch`): the first variable name that `s` starts with, ignoring
/// case.
#[must_use]
pub fn var_index(s: &str) -> Option<usize> {
    let t = s.to_ascii_uppercase();
    VAR_WORDS.iter().position(|w| t.starts_with(w))
}

/// An aquifer (`TAquifer`), in EPA SWMM's internal units.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct Aquifer {
    pub id: String,
    pub porosity: f64,
    pub wilting_point: f64,
    pub field_capacity: f64,
    /// ft/s.
    pub conductivity: f64,
    pub conduct_slope: f64,
    /// Per ft.
    pub tension_slope: f64,
    pub upper_evap_frac: f64,
    /// ft.
    pub lower_evap_depth: f64,
    /// ft/s.
    pub lower_loss_coeff: f64,
    /// ft.
    pub bottom_elev: f64,
    /// ft.
    pub water_table_elev: f64,
    pub upper_moisture: f64,
    /// Monthly factors of the upper zone's evaporation fraction.
    pub upper_evap_pat: Option<[f64; 12]>,
    /// The pattern is not a monthly one (EPA SWMM refuses it in validation).
    pub pat_not_monthly: bool,
}

impl Aquifer {
    /// `gwater_readAquiferParams`: the twelve numbers of an `[AQUIFERS]` line in user units.
    #[must_use]
    pub fn new(id: &str, x: [f64; 12], u: &Units) -> Self {
        Self {
            id: id.to_string(),
            porosity: x[0],
            wilting_point: x[1],
            field_capacity: x[2],
            conductivity: x[3] / u.rainfall(),
            conduct_slope: x[4],
            tension_slope: x[5] / u.length(),
            upper_evap_frac: x[6],
            lower_evap_depth: x[7] / u.length(),
            lower_loss_coeff: x[8] / u.rainfall(),
            bottom_elev: x[9] / u.length(),
            water_table_elev: x[10] / u.length(),
            upper_moisture: x[11],
            upper_evap_pat: None,
            pat_not_monthly: false,
        }
    }

    /// `gwater_validateAquifer`.
    ///
    /// # Errors
    ///
    /// EPA SWMM's `ERR_AQUIFER_PARAMS`.
    pub fn validate(&self) -> Result<(), String> {
        if self.porosity <= 0.0
            || self.field_capacity >= self.porosity
            || self.wilting_point >= self.field_capacity
            || self.conductivity <= 0.0
            || self.conduct_slope < 0.0
            || self.tension_slope < 0.0
            || self.upper_evap_frac < 0.0
            || self.lower_evap_depth < 0.0
            || self.water_table_elev < self.bottom_elev
            || self.upper_moisture > self.porosity
            || self.upper_moisture < self.wilting_point
            || self.pat_not_monthly
        {
            return Err(format!("invalid parameters for aquifer {}", self.id));
        }
        Ok(())
    }
}

/// A subcatchment's groundwater (`TGroundwater`) with its state, in EPA SWMM's internal units.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct Groundwater {
    pub aquifer: usize,
    /// Receiving node, by index.
    pub node: usize,
    /// The node's invert elevation, ft.
    pub node_invert: f64,
    /// ft.
    pub surf_elev: f64,
    pub a1: f64,
    pub b1: f64,
    pub a2: f64,
    pub b2: f64,
    pub a3: f64,
    /// ft.
    pub fixed_depth: f64,
    /// Threshold elevation for flow, ft (the node's invert when `None`).
    pub node_elev: Option<f64>,
    /// ft (the aquifer's when `None`, set in validation).
    pub bottom_elev: Option<f64>,
    /// ft (the aquifer's when `None`, set in validation).
    pub water_table_elev: Option<f64>,
    /// The aquifer's when `None`, set in validation.
    pub upper_moisture: Option<f64>,
    /// `[GWF] LATERAL` expression.
    pub lat_expr: Option<Expr>,
    /// `[GWF] DEEP` expression.
    pub deep_expr: Option<Expr>,
    pub theta: f64,
    /// ft.
    pub lower_depth: f64,
    /// ft/s over the subcatchment.
    pub old_flow: f64,
    /// ft/s over the subcatchment.
    pub new_flow: f64,
    pub evap_loss: f64,
    /// ft over the pervious area.
    pub max_infil_vol: f64,
}

impl Groundwater {
    /// `gwater_readGroundwaterParams`: aquifer and node indices, the node's invert (ft), the
    /// seven numbers of a `[GROUNDWATER]` line in user units (surface elevation, A1, B1, A2,
    /// B2, A3, fixed surface water depth), and the optional threshold, bottom and water table
    /// elevations and upper moisture.
    #[must_use]
    pub fn new(
        aquifer: usize,
        node: usize,
        node_invert: f64,
        x: [f64; 7],
        opt: [Option<f64>; 4],
        u: &Units,
    ) -> Self {
        let l = |v: Option<f64>| v.map(|v| v / u.length());
        Self {
            aquifer,
            node,
            node_invert,
            surf_elev: x[0] / u.length(),
            a1: x[1],
            b1: x[2],
            a2: x[3],
            b2: x[4],
            a3: x[5],
            fixed_depth: x[6] / u.length(),
            node_elev: l(opt[0]),
            bottom_elev: l(opt[1]),
            water_table_elev: l(opt[2]),
            upper_moisture: opt[3],
            lat_expr: None,
            deep_expr: None,
            theta: 0.0,
            lower_depth: 0.0,
            old_flow: 0.0,
            new_flow: 0.0,
            evap_loss: 0.0,
            max_infil_vol: 0.0,
        }
    }

    /// Whether the flow reads the receiving node's water depth, which EPA SWMM takes from its
    /// routing: no fixed depth is given, and the surface water term (`A2` with an exponent
    /// `B2`), the interaction term `A3` or a custom expression's `HSW` is used.
    #[must_use]
    pub fn reads_node_depth(&self) -> bool {
        if self.fixed_depth > 0.0 {
            return false;
        }
        let uses = |e: &Option<Expr>| e.as_ref().is_some_and(|e| e.uses_var(HSW));
        (self.a2 != 0.0 && self.b2 != 0.0)
            || self.a3 != 0.0
            || uses(&self.lat_expr)
            || uses(&self.deep_expr)
    }

    /// `gwater_validate`.
    ///
    /// # Errors
    ///
    /// EPA SWMM's `ERR_GROUND_ELEV`.
    pub fn validate(&mut self, a: &Aquifer, id: &str) -> Result<(), String> {
        self.bottom_elev.get_or_insert(a.bottom_elev);
        self.water_table_elev.get_or_insert(a.water_table_elev);
        self.upper_moisture.get_or_insert(a.upper_moisture);
        if self.surf_elev < self.water_table() {
            return Err(format!(
                "subcatchment {id}: ground elevation is below the water table"
            ));
        }
        Ok(())
    }

    fn bottom(&self) -> f64 {
        self.bottom_elev.unwrap_or(0.0)
    }

    fn water_table(&self) -> f64 {
        self.water_table_elev.unwrap_or(0.0)
    }

    /// `gwater_initState`, with the subcatchment's pervious fraction.
    pub fn init(&mut self, a: &Aquifer, frac_perv: f64) {
        self.theta = self.upper_moisture.unwrap_or(0.0);
        if self.theta >= a.porosity {
            self.theta = a.porosity - XTOL;
        }
        self.lower_depth = self.water_table() - self.bottom();
        if self.lower_depth >= self.surf_elev - self.bottom() {
            self.lower_depth = self.surf_elev - self.bottom() - XTOL;
        }
        self.old_flow = 0.0;
        self.new_flow = 0.0;
        self.evap_loss = 0.0;
        self.max_infil_vol =
            (self.surf_elev - self.water_table()) * (a.porosity - self.theta) / frac_perv;
    }

    /// `gwater_getVolume`: stored water, ft over the subcatchment.
    #[must_use]
    pub fn volume(&self, a: &Aquifer) -> f64 {
        let upper_depth = self.surf_elev - self.bottom() - self.lower_depth;
        upper_depth * self.theta + self.lower_depth * a.porosity
    }

    /// The water table elevation, ft.
    #[must_use]
    pub fn water_table_now(&self) -> f64 {
        self.bottom() + self.lower_depth
    }
}

/// Groundwater volume totals (`GwaterTotals`), ft³.
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct GwTotals {
    pub infil: f64,
    pub upper_evap: f64,
    pub lower_evap: f64,
    pub lower_perc: f64,
    pub gwater: f64,
    pub init_storage: f64,
    pub final_storage: f64,
}

/// `gwater.c`'s shared variables that outlive a call: `HydCon` is set only where percolation
/// occurs, and a custom expression's `K` reads whatever it last was, from any subcatchment.
#[derive(Debug, Clone, Default)]
pub(crate) struct Shared {
    hyd_con: f64,
}

/// The rest of `gwater.c`'s shared variables, for one subcatchment's step.
struct Ctx<'a> {
    a: &'a Aquifer,
    gw: &'a Groundwater,
    area: f64,
    infil: f64,
    max_evap: f64,
    avail_evap: f64,
    total_depth: f64,
    hstar: f64,
    hsw: f64,
    tstep: f64,
    max_upper_perc: f64,
    max_gw_flow_pos: f64,
    /// Monthly factor of the upper zone's evaporation fraction.
    evap_pat_factor: f64,
    u: Units,
}

/// The fluxes `getFluxes` sets, ft/s.
#[derive(Debug, Clone, Copy, Default)]
struct Fluxes {
    upper_evap: f64,
    lower_evap: f64,
    upper_perc: f64,
    lower_loss: f64,
    gw_flow: f64,
    /// A negative flow arose: from the node into the aquifer.
    negative: bool,
}

impl Ctx<'_> {
    /// `getVariableValue`.
    fn var(&self, i: usize, hgw: f64, theta: f64, upper_perc: f64, sh: &Shared) -> f64 {
        let u = &self.u;
        match i {
            0 => hgw * u.length(),
            1 => self.hsw * u.length(),
            2 => self.hstar * u.length(),
            3 => self.total_depth * u.length(),
            4 => self.a.conductivity * u.rainfall(),
            5 => sh.hyd_con * u.rainfall(),
            6 => theta,
            7 => self.a.porosity,
            8 => self.infil * u.rainfall(),
            9 => upper_perc * u.rainfall(),
            10 => self.area * u.landarea(),
            _ => 0.0,
        }
    }

    /// `getFluxes`.
    fn fluxes(&self, theta: f64, lower_depth: f64, sh: &mut Shared) -> Fluxes {
        let lower_depth = lower_depth.max(0.0).min(self.total_depth);
        let upper_depth = self.total_depth - lower_depth;
        let hgw = lower_depth;
        let mut f = Fluxes::default();
        self.evap_rates(theta, upper_depth, &mut f);
        f.upper_perc = self.upper_perc(theta, upper_depth, sh);
        f.upper_perc = f.upper_perc.min(self.max_upper_perc);
        if let Some(e) = &self.gw.deep_expr {
            let up = f.upper_perc;
            f.lower_loss = e.eval(&|i| self.var(i, hgw, theta, up, sh)) / self.u.rainfall();
        } else {
            f.lower_loss = self.a.lower_loss_coeff * lower_depth / self.total_depth;
        }
        f.lower_loss = f.lower_loss.min(lower_depth / self.tstep);
        f.gw_flow = self.gw_flow(lower_depth);
        if let Some(e) = &self.gw.lat_expr {
            let up = f.upper_perc;
            f.gw_flow += e.eval(&|i| self.var(i, hgw, theta, up, sh)) / self.u.gwflow();
        }
        if f.gw_flow >= 0.0 {
            f.gw_flow = f.gw_flow.min(self.max_gw_flow_pos);
        } else {
            // EPA SWMM limits it by the node's inflow and volume (MaxGWFlowNeg), from routing.
            f.negative = true;
        }
        f
    }

    /// `getEvapRates`.
    fn evap_rates(&self, theta: f64, upper_depth: f64, f: &mut Fluxes) {
        f.upper_evap = 0.0;
        f.lower_evap = 0.0;
        if self.infil > 0.0 {
            return;
        }
        let a = self.a;
        let mut upper_frac = a.upper_evap_frac;
        upper_frac *= self.evap_pat_factor;
        if theta > a.wilting_point {
            f.upper_evap = upper_frac * self.max_evap;
            f.upper_evap = f.upper_evap.min(self.avail_evap);
        }
        if a.lower_evap_depth > 0.0 {
            let mut lower_frac = (a.lower_evap_depth - upper_depth) / a.lower_evap_depth;
            lower_frac = lower_frac.max(0.0);
            lower_frac = lower_frac.min(1.0);
            f.lower_evap = lower_frac * (1.0 - upper_frac) * self.max_evap;
            f.lower_evap = f.lower_evap.min(self.avail_evap - f.upper_evap);
        }
    }

    /// `getUpperPerc`.
    fn upper_perc(&self, theta: f64, upper_depth: f64, sh: &mut Shared) -> f64 {
        let a = self.a;
        if upper_depth <= 0.0 || theta <= a.field_capacity {
            return 0.0;
        }
        let delta = theta - a.porosity;
        let hydcon = a.conductivity * (delta * a.conduct_slope).exp();
        let delta = theta - a.field_capacity;
        let dhdz = 1.0 + a.tension_slope * 2.0 * delta / upper_depth;
        sh.hyd_con = hydcon;
        hydcon * dhdz
    }

    /// `getGWFlow`.
    fn gw_flow(&self, lower_depth: f64) -> f64 {
        let gw = self.gw;
        let ul = self.u.length();
        if lower_depth <= self.hstar {
            return 0.0;
        }
        let t1 = if gw.b1 == 0.0 {
            gw.a1
        } else {
            gw.a1 * ((lower_depth - self.hstar) * ul).powf(gw.b1)
        };
        let t2 = if gw.b2 == 0.0 {
            gw.a2
        } else if self.hsw > self.hstar {
            gw.a2 * ((self.hsw - self.hstar) * ul).powf(gw.b2)
        } else {
            0.0
        };
        let t3 = gw.a3 * lower_depth * self.hsw * ul * ul;
        let mut q = (t1 - t2 + t3) / self.u.gwflow();
        if q < 0.0 && gw.a3 != 0.0 {
            q = 0.0;
        }
        q
    }

    /// `getDxDt`.
    fn dxdt(&self, x: &[f64; 2], sh: &mut Shared, neg: &mut bool) -> [f64; 2] {
        let f = self.fluxes(x[0], x[1], sh);
        *neg |= f.negative;
        let q_upper = self.infil - f.upper_evap - f.upper_perc;
        let q_lower = f.upper_perc - f.lower_loss - f.lower_evap - f.gw_flow;
        let mut d = [0.0; 2];
        let denom = self.total_depth - x[1];
        d[0] = if denom > 0.0 { q_upper / denom } else { 0.0 };
        let denom = self.a.porosity - x[0];
        d[1] = if denom > 0.0 { q_lower / denom } else { 0.0 };
        d
    }
}

/// What one groundwater step gave: the volumes for the mass balance (ft³).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct StepVols {
    pub infil: f64,
    pub upper_evap: f64,
    pub lower_evap: f64,
    pub lower_perc: f64,
    pub gwater: f64,
}

/// `gwater_getGroundwater`: one step of subcatchment groundwater `gw` over `area` ft² with
/// pervious fraction `frac_perv`, from the pervious surface evaporation `evap` and the surface
/// infiltration `infil` of the step (ft³), the potential evaporation rate `evap_rate` (ft/s)
/// and the month (1 to 12) of the step's end.
///
/// # Errors
///
/// A flow from the node into the aquifer, which EPA SWMM limits by the node's routing state.
#[allow(clippy::too_many_arguments)]
pub(crate) fn step(
    gw: &mut Groundwater,
    a: &Aquifer,
    sh: &mut Shared,
    u: Units,
    area: f64,
    frac_perv: f64,
    evap: f64,
    infil: f64,
    evap_rate: f64,
    month: usize,
    tstep: f64,
) -> Result<Option<StepVols>, String> {
    if frac_perv <= 0.0 {
        return Ok(None);
    }
    let infil = infil / area / tstep;
    let evap = evap / area / tstep;
    let max_evap = evap_rate * frac_perv;
    let avail_evap = (max_evap - evap).max(0.0);
    let total_depth = gw.surf_elev - gw.bottom();
    if total_depth <= 0.0 {
        return Ok(None);
    }
    let hstar = match gw.node_elev {
        Some(e) => e - gw.bottom(),
        None => gw.node_invert - gw.bottom(),
    };
    // The node's depth is zero here: a model whose flow reads it is refused
    // (`reads_node_depth`), and then this value is not used.
    let hsw = if gw.fixed_depth > 0.0 {
        gw.fixed_depth + gw.node_invert - gw.bottom()
    } else {
        0.0 + gw.node_invert - gw.bottom()
    };
    let mut x = [gw.theta, gw.lower_depth];
    let mut v_upper = (total_depth - x[1]) * (x[0] - a.field_capacity);
    v_upper = v_upper.max(0.0);
    let ctx = Ctx {
        a,
        gw,
        area,
        infil,
        max_evap,
        avail_evap,
        total_depth,
        hstar,
        hsw,
        tstep,
        max_upper_perc: v_upper / tstep,
        max_gw_flow_pos: x[1] * a.porosity / tstep,
        evap_pat_factor: a.upper_evap_pat.map_or(1.0, |p| p[month - 1]),
        u,
    };
    let mut neg = false;
    odesolve::integrate_n(&mut x, 0.0, tstep, GWTOL, tstep, |_, y| {
        ctx.dxdt(y, sh, &mut neg)
    });
    x[0] = x[0].max(a.wilting_point);
    if x[0] >= a.porosity {
        x[0] = a.porosity - XTOL;
        x[1] = total_depth - XTOL;
    }
    x[1] = x[1].max(0.0);
    if x[1] >= total_depth {
        x[1] = total_depth - XTOL;
    }
    let f = ctx.fluxes(x[0], x[1], sh);
    if neg || f.negative {
        return Err(
            "groundwater flows from a node into its aquifer, which EPA SWMM limits by the \
             node's routing state: not supported"
                .into(),
        );
    }
    gw.theta = x[0];
    gw.lower_depth = x[1];
    gw.old_flow = gw.new_flow;
    gw.new_flow = f.gw_flow;
    gw.evap_loss = f.upper_evap + f.lower_evap;
    gw.max_infil_vol = (total_depth - x[1]) * (a.porosity - x[0]) / frac_perv;
    let ft2sec = area * tstep;
    Ok(Some(StepVols {
        infil: infil * ft2sec,
        upper_evap: f.upper_evap * ft2sec,
        lower_evap: f.lower_evap * ft2sec,
        lower_perc: f.lower_loss * ft2sec,
        gwater: 0.5 * (gw.old_flow + gw.new_flow) * ft2sec,
    }))
}

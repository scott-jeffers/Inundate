//! EPA SWMM 5.2.4's low impact development controls (`lid.c`, `lidproc.c`, public domain),
//! ported exactly: bio-retention cells, rain gardens, green roofs, infiltration trenches,
//! permeable pavement, rain barrels, rooftop disconnection and vegetative swales.
//!
//! Detailed LID report files, pollutant removals and drain control curves are not read.

use crate::infil::{Factors, GreenAmpt, ZERO};

const STOPTOL: f64 = 0.00328;
const MINFLOW: f64 = 2.3e-8;
const BIG: f64 = 1.0e10;
const MAX_LAYERS: usize = 4;
const SURF: usize = 0;
const SOIL: usize = 1;
const STOR: usize = 2;
const PAVE: usize = 3;

/// The kind of an LID control (`LidTypes`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LidType {
    /// `BC`.
    BioCell,
    /// `RG`.
    RainGarden,
    /// `GR`.
    GreenRoof,
    /// `IT`.
    InfilTrench,
    /// `PP`.
    PorousPavement,
    /// `RB`.
    RainBarrel,
    /// `VS`.
    VegSwale,
    /// `RD`.
    RoofDiscon,
}

impl LidType {
    /// EPA SWMM's keyword match (`LidTypeWords`, a case-blind prefix match).
    #[must_use]
    pub fn from_keyword(s: &str) -> Option<Self> {
        let up = s.to_ascii_uppercase();
        [
            ("BC", Self::BioCell),
            ("RG", Self::RainGarden),
            ("GR", Self::GreenRoof),
            ("IT", Self::InfilTrench),
            ("PP", Self::PorousPavement),
            ("RB", Self::RainBarrel),
            ("VS", Self::VegSwale),
            ("RD", Self::RoofDiscon),
        ]
        .into_iter()
        .find(|(k, _)| up.starts_with(k))
        .map(|(_, m)| m)
    }
}

/// Surface layer (`TSurfaceLayer`).
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Surface {
    pub thickness: f64,
    pub void_frac: f64,
    pub roughness: f64,
    pub surf_slope: f64,
    pub side_slope: f64,
    pub alpha: f64,
    pub can_overflow: bool,
}

/// Pavement layer (`TPavementLayer`).
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Pavement {
    pub thickness: f64,
    pub void_frac: f64,
    pub imperv_frac: f64,
    pub k_sat: f64,
    pub clog_factor: f64,
    pub regen_days: f64,
    pub regen_degree: f64,
}

/// Soil layer (`TSoilLayer`).
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Soil {
    pub thickness: f64,
    pub porosity: f64,
    pub field_cap: f64,
    pub wilt_point: f64,
    pub suction: f64,
    pub k_sat: f64,
    pub k_slope: f64,
}

/// Storage layer (`TStorageLayer`).
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Storage {
    pub thickness: f64,
    pub void_frac: f64,
    pub k_sat: f64,
    pub clog_factor: f64,
    pub covered: bool,
}

/// Underdrain (`TDrainLayer`).
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct Drain {
    pub coeff: f64,
    pub expon: f64,
    pub offset: f64,
    pub delay: f64,
    pub h_open: f64,
    pub h_close: f64,
    /// Control curve's points (`qCurve`): head in user units against a flow multiplier.
    pub q_curve: Option<Vec<(f64, f64)>>,
}

/// Green roof drainage mat (`TDrainMatLayer`).
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct DrainMat {
    pub thickness: f64,
    pub void_frac: f64,
    pub roughness: f64,
    pub alpha: f64,
}

/// An LID control: a design per unit of area (`TLidProc`), in EPA SWMM's internal units.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct LidProc {
    pub id: String,
    pub lid_type: Option<LidType>,
    pub surface: Surface,
    pub pavement: Pavement,
    pub soil: Soil,
    pub storage: Storage,
    pub drain: Drain,
    pub drain_mat: DrainMat,
}

impl LidProc {
    /// An LID control with no layers yet.
    #[must_use]
    pub fn new(id: &str) -> Self {
        Self {
            id: id.to_string(),
            lid_type: None,
            // lid_create: a surface with no vegetation until a SURFACE line says otherwise.
            surface: Surface {
                void_frac: 1.0,
                ..Surface::default()
            },
            pavement: Pavement::default(),
            soil: Soil::default(),
            storage: Storage::default(),
            drain: Drain::default(),
            drain_mat: DrainMat::default(),
        }
    }

    /// `validateLidProc`: checks the layers and sets the derived constants.
    ///
    /// # Errors
    ///
    /// EPA SWMM's message for a missing layer or invalid parameters.
    pub fn validate(&mut self) -> Result<(), String> {
        let id = self.id.clone();
        let Some(t) = self.lid_type else {
            return Err(format!("LID control {id} has no type"));
        };
        let missing = match t {
            LidType::BioCell | LidType::RainGarden => self.soil.thickness <= 0.0,
            LidType::GreenRoof => self.soil.thickness <= 0.0 || self.drain_mat.thickness <= 0.0,
            LidType::PorousPavement => self.pavement.thickness <= 0.0,
            LidType::InfilTrench => self.storage.thickness <= 0.0,
            _ => false,
        };
        if missing {
            return Err(format!("LID control {id} is missing a required layer"));
        }
        let p = &self.pavement;
        if t == LidType::PorousPavement
            && (p.thickness <= 0.0
                || p.k_sat <= 0.0
                || p.void_frac <= 0.0
                || p.void_frac > 1.0
                || p.imperv_frac > 1.0)
        {
            return Err(format!(
                "LID control {id}: invalid pavement layer parameters"
            ));
        }
        let s = &self.soil;
        if s.thickness > 0.0
            && (s.porosity <= 0.0
                || s.field_cap >= s.porosity
                || s.wilt_point >= s.field_cap
                || s.k_sat <= 0.0
                || s.k_slope < 0.0)
        {
            return Err(format!("LID control {id}: invalid soil layer parameters"));
        }
        if self.storage.thickness > 0.0 {
            if self.storage.void_frac <= 0.0 || self.storage.void_frac > 1.0 {
                return Err(format!(
                    "LID control {id}: invalid storage layer parameters"
                ));
            }
        } else {
            self.storage.void_frac = 1.0;
            self.drain.offset = 0.0;
        }
        if self.drain.h_open > 0.0 && self.drain.h_open <= self.drain.h_close {
            return Err(format!("LID control {id}: invalid drain open/closed heads"));
        }
        if t == LidType::VegSwale {
            if self.surface.roughness * self.surface.surf_slope <= 0.0
                || self.surface.thickness == 0.0
            {
                return Err(format!(
                    "LID control {id}: invalid swale surface parameters"
                ));
            }
            self.surface.alpha = 1.49 * self.surface.surf_slope.sqrt() / self.surface.roughness;
        } else if self.surface.roughness > 0.0 {
            self.surface.alpha = 1.49 / self.surface.roughness * self.surface.surf_slope.sqrt();
        } else {
            self.surface.alpha = 0.0;
        }
        self.drain_mat.alpha = if self.drain_mat.roughness > 0.0 {
            1.49 / self.drain_mat.roughness * self.surface.surf_slope.sqrt()
        } else {
            0.0
        };
        if self.pavement.thickness > 0.0 {
            self.pavement.clog_factor *= self.pavement.thickness
                * self.pavement.void_frac
                * (1.0 - self.pavement.imperv_frac);
        }
        if self.storage.thickness > 0.0 {
            self.storage.clog_factor *= self.storage.thickness * self.storage.void_frac;
        } else {
            self.storage.clog_factor = 0.0;
        }
        self.surface.can_overflow = match t {
            LidType::RoofDiscon => false,
            LidType::InfilTrench
            | LidType::PorousPavement
            | LidType::BioCell
            | LidType::RainGarden
            | LidType::GreenRoof => self.surface.alpha <= 0.0,
            _ => true,
        };
        if t == LidType::RainBarrel {
            self.storage.void_frac = 1.0;
            self.storage.k_sat = 0.0;
        }
        if t == LidType::GreenRoof {
            self.storage.thickness = self.drain_mat.thickness;
            self.storage.void_frac = self.drain_mat.void_frac;
            self.storage.clog_factor = 0.0;
            self.storage.k_sat = 0.0;
        }
        Ok(())
    }

    /// `isLidPervious`.
    #[must_use]
    pub fn is_pervious(&self) -> bool {
        self.storage.thickness == 0.0 || self.storage.k_sat > 0.0
    }
}

/// Water balance of a unit (`TWaterBalance`), ft.
#[derive(Debug, Clone, Default, PartialEq)]
#[allow(missing_docs)]
pub struct WaterBalance {
    pub inflow: f64,
    pub evap: f64,
    pub infil: f64,
    pub surf_flow: f64,
    pub drain_flow: f64,
    pub init_vol: f64,
    pub final_vol: f64,
}

/// Where a unit's underdrain discharges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DrainTo {
    /// The subcatchment's own outlet (EPA SWMM's default).
    Outlet,
    /// A node, by index.
    Node(usize),
    /// A subcatchment, by index.
    Subcatch(usize),
}

/// An LID control placed in a subcatchment (`TLidUnit`), with its state.
#[derive(Debug, Clone, PartialEq)]
#[allow(missing_docs)]
pub struct LidUnit {
    pub lid_index: usize,
    pub number: i64,
    /// Area of one replicate, ft².
    pub area: f64,
    pub full_width: f64,
    pub init_sat: f64,
    pub from_imperv: f64,
    pub from_perv: f64,
    pub to_perv: bool,
    pub drain_subcatch: Option<usize>,
    pub drain_node: Option<usize>,
    pub soil_infil: GreenAmpt,
    pub surface_depth: f64,
    pub pave_depth: f64,
    pub soil_moisture: f64,
    pub storage_depth: f64,
    pub old_flux_rates: [f64; MAX_LAYERS],
    pub dry_time: f64,
    pub old_drain_flow: f64,
    pub new_drain_flow: f64,
    pub vol_treated: f64,
    pub next_regen_day: f64,
    pub water_balance: WaterBalance,
    /// The unit's detailed report file (`TLidRptFile`), if it has one.
    pub rpt: Option<LidRpt>,
}

/// A unit's detailed report file (`TLidRptFile`): its text so far, written as EPA SWMM writes
/// it (`initLidRptFile`, `lidproc_saveResults`).
#[derive(Debug, Clone, PartialEq)]
pub struct LidRpt {
    /// Where the file goes, as the deck names it.
    pub path: String,
    /// The file's text so far.
    pub text: String,
    /// Successive dry periods (`wasDry`).
    pub was_dry: i64,
    /// The last period's line (`results`).
    pub results: String,
}

impl LidRpt {
    /// `initLidRptFile`: the title lines and column headings.
    #[must_use]
    pub fn new(path: String, title: &str, lid_id: &str, subcatch_id: &str, us: bool) -> Self {
        const HEAD1: [&str; 14] = [
            "\n                    \t",
            "  Elapsed\t",
            "    Total\t",
            "    Total\t",
            "  Surface\t",
            " Pavement\t",
            "     Soil\t",
            "  Storage\t",
            "  Surface\t",
            "    Drain\t",
            "  Surface\t",
            " Pavement\t",
            "     Soil\t",
            "  Storage",
        ];
        const HEAD2: [&str; 14] = [
            "\n                    \t",
            "     Time\t",
            "   Inflow\t",
            "     Evap\t",
            "    Infil\t",
            "     Perc\t",
            "     Perc\t",
            "    Exfil\t",
            "   Runoff\t",
            "  OutFlow\t",
            "    Level\t",
            "    Level\t",
            " Moisture\t",
            "    Level",
        ];
        const UNITS1: [&str; 14] = [
            "\nDate        Time    \t",
            "    Hours\t",
            "    in/hr\t",
            "    in/hr\t",
            "    in/hr\t",
            "    in/hr\t",
            "    in/hr\t",
            "    in/hr\t",
            "    in/hr\t",
            "    in/hr\t",
            "   inches\t",
            "   inches\t",
            "  Content\t",
            "   inches",
        ];
        const UNITS2: [&str; 14] = [
            "\nDate        Time    \t",
            "    Hours\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "    mm/hr\t",
            "       mm\t",
            "       mm\t",
            "  Content\t",
            "       mm",
        ];
        let mut text = format!(
            "SWMM5 LID Report File\n\nProject:  {title}\nLID Unit: {lid_id} in Subcatchment {subcatch_id}\n"
        );
        text.extend(HEAD1);
        text.extend(HEAD2);
        text.extend(if us { UNITS1 } else { UNITS2 });
        text.push_str("\n----------- --------");
        for _ in 1..14 {
            text.push_str("\t ---------");
        }
        Self {
            path,
            text,
            was_dry: 1,
            results: String::new(),
        }
    }
}

impl LidUnit {
    /// A unit as `[LID_USAGE]` gives it (`addLidUnit`), in EPA SWMM's internal units.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        lid_index: usize,
        number: i64,
        area: f64,
        full_width: f64,
        init_sat: f64,
        from_imperv: f64,
        to_perv: bool,
        from_perv: f64,
        drain_to: DrainTo,
    ) -> Self {
        let (drain_subcatch, drain_node) = match drain_to {
            DrainTo::Outlet => (None, None),
            DrainTo::Node(n) => (None, Some(n)),
            DrainTo::Subcatch(s) => (Some(s), None),
        };
        Self {
            lid_index,
            number,
            area,
            full_width,
            init_sat,
            from_imperv,
            from_perv,
            to_perv,
            drain_subcatch,
            drain_node,
            soil_infil: GreenAmpt::default(),
            surface_depth: 0.0,
            pave_depth: 0.0,
            soil_moisture: 0.0,
            storage_depth: 0.0,
            old_flux_rates: [0.0; MAX_LAYERS],
            dry_time: 0.0,
            old_drain_flow: 0.0,
            new_drain_flow: 0.0,
            vol_treated: 0.0,
            next_regen_day: 0.0,
            water_balance: WaterBalance::default(),
            rpt: None,
        }
    }
}

/// The result of one unit over a step (`lidproc_getOutflow`'s outputs), ft/s.
#[derive(Debug, Clone, Copy, Default)]
pub struct UnitFlows {
    /// Surface outflow.
    pub surface_outflow: f64,
    /// Evaporation.
    pub evap: f64,
    /// Infiltration out of the bottom.
    pub infil: f64,
    /// Underdrain flow.
    pub drain: f64,
    /// Whether the unit is wet (`HasWetLids`).
    pub wet: bool,
}

/// `lidproc.c`'s module variables for one evaluation.
struct Proc<'a> {
    p: &'a LidProc,
    u: &'a mut LidUnit,
    tstep: f64,
    evap_rate: f64,
    max_native_infil: f64,
    ucf_rainfall: f64,
    ucf_raindepth: f64,
    old_runoff_time_ms: f64,
    surface_inflow: f64,
    surface_infil: f64,
    surface_evap: f64,
    surface_outflow: f64,
    surface_volume: f64,
    pave_evap: f64,
    pave_perc: f64,
    pave_volume: f64,
    soil_evap: f64,
    soil_perc: f64,
    soil_volume: f64,
    storage_inflow: f64,
    storage_exfil: f64,
    storage_evap: f64,
    storage_drain: f64,
    storage_volume: f64,
}

/// What [`get_outflow`] needs from its subcatchment and the run.
#[derive(Debug, Clone, Copy)]
pub struct Context {
    /// Potential evaporation, ft/s.
    pub evap: f64,
    /// Native soil infiltration rate, ft/s.
    pub infil: f64,
    /// Its limit, ft/s.
    pub max_infil: f64,
    /// Time step, s.
    pub tstep: f64,
    /// EPA SWMM's `UCF(RAINFALL)`.
    pub ucf_rainfall: f64,
    /// EPA SWMM's `UCF(RAINDEPTH)`.
    pub ucf_raindepth: f64,
    /// `OldRunoffTime`, ms.
    pub old_runoff_time_ms: f64,
    /// `NewRunoffTime`, ms.
    pub new_runoff_time_ms: f64,
    /// `getDateTime(NewRunoffTime)`.
    pub new_date: crate::datetime::DateTime,
    /// Infiltration factors.
    pub factors: Factors,
}

/// `lidproc_getOutflow` followed by `lidproc_saveResults`' water balance: one unit over a
/// step, with `inflow` (ft/s) on its surface.
#[allow(clippy::too_many_lines)]
pub fn get_outflow(p: &LidProc, u: &mut LidUnit, inflow: f64, c: &Context) -> UnitFlows {
    let mut x = [
        u.surface_depth,
        u.soil_moisture,
        u.storage_depth,
        u.pave_depth,
    ];
    let f_old = u.old_flux_rates;
    let mut x_min = [0.0; MAX_LAYERS];
    let mut x_max = [BIG; MAX_LAYERS];
    let mut s = Proc {
        p,
        u,
        tstep: c.tstep,
        evap_rate: c.evap,
        max_native_infil: c.max_infil,
        ucf_rainfall: c.ucf_rainfall,
        ucf_raindepth: c.ucf_raindepth,
        old_runoff_time_ms: c.old_runoff_time_ms,
        surface_inflow: inflow,
        surface_infil: 0.0,
        surface_evap: 0.0,
        surface_outflow: 0.0,
        surface_volume: 0.0,
        pave_evap: 0.0,
        pave_perc: 0.0,
        pave_volume: 0.0,
        soil_evap: 0.0,
        soil_perc: 0.0,
        soil_volume: 0.0,
        storage_inflow: 0.0,
        storage_exfil: 0.0,
        storage_evap: 0.0,
        storage_drain: 0.0,
        storage_volume: 0.0,
    };
    let lid_type = p.lid_type.expect("validated");
    if lid_type == LidType::PorousPavement {
        s.surface_infil = 0.0;
    } else if s.u.soil_infil.ks > 0.0 {
        let depth = s.u.surface_depth;
        s.surface_infil =
            s.u.soil_infil
                .infil(c.factors, c.tstep, inflow, depth, true);
    } else {
        s.surface_infil = c.infil;
    }
    if p.soil.thickness > 0.0 {
        x_min[SOIL] = p.soil.wilt_point;
        x_max[SOIL] = p.soil.porosity;
    }
    if p.pavement.thickness > 0.0 {
        x_max[PAVE] = p.pavement.thickness;
    }
    if p.storage.thickness > 0.0 {
        x_max[STOR] = p.storage.thickness;
    }
    if lid_type == LidType::GreenRoof {
        x_max[STOR] = p.drain_mat.thickness;
    }
    let omega = if lid_type == LidType::VegSwale {
        0.5
    } else {
        0.0
    };
    let mut q = [0.0; MAX_LAYERS];
    // modpuls_solve
    let x_old = x;
    let mut x_prev = x;
    let mut steps = 1;
    while steps < 20 {
        let mut can_stop = true;
        s.flux_rates(lid_type, &x, &mut q);
        for i in 0..MAX_LAYERS {
            x[i] = x_old[i] + (omega * f_old[i] + (1.0 - omega) * q[i]) * c.tstep;
            x[i] = x[i].min(x_max[i]);
            x[i] = x[i].max(x_min[i]);
            if omega > 0.0 && (x[i] - x_prev[i]).abs() > STOPTOL {
                can_stop = false;
            }
            x_prev[i] = x[i];
        }
        if can_stop {
            break;
        }
        steps += 1;
    }
    if p.surface.can_overflow || s.u.full_width == 0.0 {
        s.surface_outflow += s.overflow_rate(&mut x[SURF]);
    }
    s.u.surface_depth = x[SURF];
    s.u.pave_depth = x[PAVE];
    s.u.soil_moisture = x[SOIL];
    s.u.storage_depth = x[STOR];
    s.u.old_flux_rates = q;
    let evap = s.surface_evap + s.pave_evap + s.soil_evap + s.storage_evap;
    // lidproc_saveResults: water balance and the wet test.
    let total_volume = s.surface_volume + s.pave_volume + s.soil_volume + s.storage_volume;
    let t = s.tstep;
    let u = &mut *s.u;
    u.vol_treated += s.surface_inflow * t;
    u.water_balance.inflow += s.surface_inflow * t;
    u.water_balance.evap += evap * t;
    u.water_balance.infil += s.storage_exfil * t;
    u.water_balance.surf_flow += s.surface_outflow * t;
    u.water_balance.drain_flow += s.storage_drain * t;
    u.water_balance.final_vol = total_volume;
    let dry = s.surface_inflow < MINFLOW
        && s.surface_outflow < MINFLOW
        && s.storage_drain < MINFLOW
        && s.storage_exfil < MINFLOW
        && evap < MINFLOW;
    if let Some(r) = &mut u.rpt {
        let (rf, rd) = (s.ucf_rainfall, s.ucf_raindepth);
        let v = [
            s.surface_inflow * rf,
            evap * rf,
            s.surface_infil * rf,
            s.pave_perc * rf,
            s.soil_perc * rf,
            s.storage_exfil * rf,
            s.surface_outflow * rf,
            s.storage_drain * rf,
            u.surface_depth * rd,
            u.pave_depth * rd,
            u.soil_moisture,
            u.storage_depth * rd,
        ];
        if !dry && r.was_dry > 1 {
            r.text.push_str(&r.results);
        }
        let hrs = c.new_runoff_time_ms / 1000.0 / 3600.0;
        r.results = format!(
            "\n{:>20}\t {hrs:8.3}\t {:8.3}\t {:8.4}\t {:8.3}\t {:8.3}\t {:8.3}\t {:8.3}\t\
             {:8.3}\t {:8.3}\t {:8.3}\t {:8.3}\t {:8.3}\t {:8.3}",
            time_stamp(c.new_date),
            v[0],
            v[1],
            v[2],
            v[3],
            v[4],
            v[5],
            v[6],
            v[7],
            v[8],
            v[9],
            v[10],
            v[11]
        );
        // snprintf into a 256-byte buffer.
        if r.results.len() > 255 {
            let mut n = 255;
            while !r.results.is_char_boundary(n) {
                n -= 1;
            }
            r.results.truncate(n);
        }
        if dry {
            if r.was_dry == 0 {
                r.text.push_str(&r.results);
            }
            r.was_dry += 1;
        } else {
            r.text.push_str(&r.results);
            r.was_dry = 0;
        }
    }
    UnitFlows {
        surface_outflow: s.surface_outflow,
        evap,
        infil: s.storage_exfil,
        drain: s.storage_drain,
        wet: !dry,
    }
}

impl Proc<'_> {
    fn flux_rates(&mut self, t: LidType, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        match t {
            LidType::BioCell | LidType::RainGarden => self.biocell(x, f),
            LidType::GreenRoof => self.green_roof(x, f),
            LidType::InfilTrench => self.trench(x, f),
            LidType::PorousPavement => self.pavement(x, f),
            LidType::RainBarrel => self.barrel(x, f),
            LidType::RoofDiscon => self.roof(x, f),
            LidType::VegSwale => self.swale(x, f),
        }
    }

    fn roof(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let mut surface_depth = x[SURF];
        self.evap_rates(surface_depth, 0.0, 0.0, 0.0, 1.0);
        self.surface_volume = surface_depth;
        self.surface_infil = 0.0;
        if self.p.surface.alpha > 0.0 {
            self.surface_outflow = self.outflow_rate(surface_depth);
        } else {
            self.overflow_rate(&mut surface_depth);
        }
        self.storage_drain = (self.p.drain.coeff / self.ucf_rainfall).min(self.surface_outflow);
        self.surface_outflow -= self.storage_drain;
        f[SURF] =
            self.surface_inflow - self.surface_evap - self.storage_drain - self.surface_outflow;
    }

    fn green_roof(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let p = self.p;
        let soil_thickness = p.soil.thickness;
        let storage_thickness = p.storage.thickness;
        let soil_porosity = p.soil.porosity;
        let storage_void_frac = p.storage.void_frac;
        let soil_field_cap = p.soil.field_cap;
        let soil_wilt_point = p.soil.wilt_point;
        let (surface_depth, soil_theta, storage_depth) = (x[SURF], x[SOIL], x[STOR]);
        self.surface_volume = surface_depth * p.surface.void_frac;
        self.soil_volume = soil_theta * soil_thickness;
        self.storage_volume = storage_depth * storage_void_frac;
        let avail = self.soil_volume - soil_wilt_point * soil_thickness;
        self.evap_rates(self.surface_volume, 0.0, avail, self.storage_volume, 1.0);
        if soil_theta >= soil_porosity {
            self.storage_evap = 0.0;
        }
        self.soil_perc = self.soil_perc_rate(soil_theta);
        let avail = (soil_theta - soil_field_cap) * soil_thickness;
        let max_rate = avail.max(0.0) / self.tstep - self.soil_evap;
        self.soil_perc = self.soil_perc.min(max_rate);
        self.soil_perc = self.soil_perc.max(0.0);
        self.storage_exfil = 0.0;
        self.storage_drain = self.drain_mat_outflow(storage_depth);
        if soil_theta >= soil_porosity && storage_depth >= storage_thickness {
            let max_rate = self.soil_perc.min(self.storage_drain);
            self.soil_perc = max_rate;
            self.storage_drain = max_rate;
            self.surface_infil = self.surface_infil.min(max_rate);
        } else {
            let mut max_rate = storage_depth * storage_void_frac / self.tstep - self.storage_evap;
            if storage_depth >= storage_thickness {
                max_rate += self.soil_perc;
            }
            max_rate = max_rate.max(0.0);
            self.storage_drain = self.storage_drain.min(max_rate);
            let max_rate = (storage_thickness - storage_depth) * storage_void_frac / self.tstep
                + self.storage_drain
                + self.storage_evap;
            self.soil_perc = self.soil_perc.min(max_rate);
            let max_rate = (soil_porosity - soil_theta) * soil_thickness / self.tstep
                + self.soil_perc
                + self.soil_evap;
            self.surface_infil = self.surface_infil.min(max_rate);
        }
        self.surface_outflow = self.outflow_rate(surface_depth);
        f[SURF] =
            (self.surface_inflow - self.surface_evap - self.surface_infil - self.surface_outflow)
                / p.surface.void_frac;
        f[SOIL] = (self.surface_infil - self.soil_evap - self.soil_perc) / p.soil.thickness;
        f[STOR] = (self.soil_perc - self.storage_evap - self.storage_drain) / p.storage.void_frac;
    }

    #[allow(clippy::too_many_lines)]
    fn biocell(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let p = self.p;
        let soil_thickness = p.soil.thickness;
        let soil_porosity = p.soil.porosity;
        let soil_field_cap = p.soil.field_cap;
        let soil_wilt_point = p.soil.wilt_point;
        let storage_thickness = p.storage.thickness;
        let storage_void_frac = p.storage.void_frac;
        let (surface_depth, soil_theta, storage_depth) = (x[SURF], x[SOIL], x[STOR]);
        self.surface_volume = surface_depth * p.surface.void_frac;
        self.soil_volume = soil_theta * soil_thickness;
        self.storage_volume = storage_depth * storage_void_frac;
        let avail = self.soil_volume - soil_wilt_point * soil_thickness;
        self.evap_rates(self.surface_volume, 0.0, avail, self.storage_volume, 1.0);
        if soil_theta >= soil_porosity {
            self.storage_evap = 0.0;
        }
        self.soil_perc = self.soil_perc_rate(soil_theta);
        let avail = (soil_theta - soil_field_cap) * soil_thickness;
        let max_rate = avail.max(0.0) / self.tstep - self.soil_evap;
        self.soil_perc = self.soil_perc.min(max_rate);
        self.soil_perc = self.soil_perc.max(0.0);
        self.storage_exfil = self.storage_exfil_rate();
        self.storage_drain = 0.0;
        if p.drain.coeff > 0.0 {
            self.storage_drain =
                self.storage_drain_rate(storage_depth, soil_theta, 0.0, surface_depth);
        }
        if storage_thickness == 0.0 {
            self.storage_evap = 0.0;
            let max_rate = self.soil_perc.min(self.storage_exfil);
            self.soil_perc = max_rate;
            self.storage_exfil = max_rate;
            let max_rate = (soil_porosity - soil_theta) * soil_thickness / self.tstep
                + self.soil_perc
                + self.soil_evap;
            self.surface_infil = self.surface_infil.min(max_rate);
        } else if soil_theta >= soil_porosity && storage_depth >= storage_thickness {
            let mut max_rate = self.storage_exfil + self.storage_drain;
            if self.soil_perc < max_rate {
                max_rate = self.soil_perc;
                if max_rate > self.storage_exfil {
                    self.storage_drain = max_rate - self.storage_exfil;
                } else {
                    self.storage_exfil = max_rate;
                    self.storage_drain = 0.0;
                }
            } else {
                self.soil_perc = max_rate;
            }
            self.surface_infil = self.surface_infil.min(max_rate);
        } else {
            let max_rate =
                self.soil_perc - self.storage_evap + storage_depth * storage_void_frac / self.tstep;
            self.storage_exfil = self.storage_exfil.min(max_rate);
            self.storage_exfil = self.storage_exfil.max(0.0);
            if self.storage_drain > 0.0 {
                let mut max_rate = -self.storage_exfil - self.storage_evap;
                if storage_depth >= storage_thickness {
                    max_rate += self.soil_perc;
                }
                if p.drain.offset <= storage_depth {
                    max_rate += (storage_depth - p.drain.offset) * storage_void_frac / self.tstep;
                }
                max_rate = max_rate.max(0.0);
                self.storage_drain = self.storage_drain.min(max_rate);
            }
            let max_rate = self.storage_exfil
                + self.storage_drain
                + self.storage_evap
                + (storage_thickness - storage_depth) * storage_void_frac / self.tstep;
            self.soil_perc = self.soil_perc.min(max_rate);
            let max_rate = (soil_porosity - soil_theta) * soil_thickness / self.tstep
                + self.soil_perc
                + self.soil_evap;
            self.surface_infil = self.surface_infil.min(max_rate);
        }
        self.surface_outflow = self.outflow_rate(surface_depth);
        f[SURF] =
            (self.surface_inflow - self.surface_evap - self.surface_infil - self.surface_outflow)
                / p.surface.void_frac;
        f[SOIL] = (self.surface_infil - self.soil_evap - self.soil_perc) / p.soil.thickness;
        f[STOR] = if storage_thickness == 0.0 {
            0.0
        } else {
            (self.soil_perc - self.storage_evap - self.storage_exfil - self.storage_drain)
                / p.storage.void_frac
        };
    }

    fn trench(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let p = self.p;
        let storage_thickness = p.storage.thickness;
        let storage_void_frac = p.storage.void_frac;
        let (surface_depth, storage_depth) = (x[SURF], x[STOR]);
        self.surface_volume = surface_depth * p.surface.void_frac;
        self.soil_volume = 0.0;
        self.storage_volume = storage_depth * storage_void_frac;
        self.evap_rates(self.surface_volume, 0.0, 0.0, self.storage_volume, 1.0);
        if surface_depth > 0.0 {
            self.storage_evap = 0.0;
        }
        self.storage_inflow = self.surface_inflow + self.surface_volume / self.tstep;
        self.storage_exfil = self.storage_exfil_rate();
        self.storage_drain = 0.0;
        if p.drain.coeff > 0.0 {
            self.storage_drain = self.storage_drain_rate(storage_depth, 0.0, 0.0, surface_depth);
        }
        let max_rate = self.storage_inflow - self.storage_evap
            + storage_depth * storage_void_frac / self.tstep;
        self.storage_exfil = self.storage_exfil.min(max_rate);
        self.storage_exfil = self.storage_exfil.max(0.0);
        if self.storage_drain > 0.0 {
            let mut max_rate = -self.storage_exfil - self.storage_evap;
            if storage_depth >= storage_thickness {
                max_rate += self.storage_inflow;
            }
            if p.drain.offset <= storage_depth {
                max_rate += (storage_depth - p.drain.offset) * storage_void_frac / self.tstep;
            }
            max_rate = max_rate.max(0.0);
            self.storage_drain = self.storage_drain.min(max_rate);
        }
        let max_rate = (storage_thickness - storage_depth) * storage_void_frac / self.tstep
            + self.storage_exfil
            + self.storage_evap
            + self.storage_drain;
        self.storage_inflow = self.storage_inflow.min(max_rate);
        self.surface_infil = self.storage_inflow;
        self.surface_outflow = self.outflow_rate(surface_depth);
        f[SURF] =
            (self.surface_inflow - self.surface_evap - self.storage_inflow - self.surface_outflow)
                / p.surface.void_frac;
        f[STOR] =
            (self.storage_inflow - self.storage_evap - self.storage_exfil - self.storage_drain)
                / p.storage.void_frac;
        f[SOIL] = 0.0;
    }

    #[allow(clippy::too_many_lines)]
    fn pavement(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let p = self.p;
        let perv_frac = 1.0 - p.pavement.imperv_frac;
        let pave_void_frac = p.pavement.void_frac * perv_frac;
        let pave_thickness = p.pavement.thickness;
        let soil_thickness = p.soil.thickness;
        let soil_porosity = p.soil.porosity;
        let soil_field_cap = p.soil.field_cap;
        let soil_wilt_point = p.soil.wilt_point;
        let storage_thickness = p.storage.thickness;
        let storage_void_frac = p.storage.void_frac;
        let (surface_depth, pave_depth, soil_theta, storage_depth) =
            (x[SURF], x[PAVE], x[SOIL], x[STOR]);
        self.surface_volume = surface_depth * p.surface.void_frac;
        self.pave_volume = pave_depth * pave_void_frac;
        self.soil_volume = soil_theta * soil_thickness;
        self.storage_volume = storage_depth * storage_void_frac;
        let avail = self.soil_volume - soil_wilt_point * soil_thickness;
        self.evap_rates(
            self.surface_volume,
            self.pave_volume,
            avail,
            self.storage_volume,
            perv_frac,
        );
        if pave_depth >= pave_thickness || (soil_thickness > 0.0 && soil_theta >= soil_porosity) {
            self.storage_evap = 0.0;
        }
        self.surface_infil = self.surface_inflow + (self.surface_volume / self.tstep);
        self.pave_perc = self.pavement_perm_rate() * perv_frac;
        self.surface_infil = self.surface_infil.min(self.pave_perc);
        let max_rate =
            (self.pave_volume / self.tstep + self.surface_infil - self.pave_evap).max(0.0);
        self.pave_perc = self.pave_perc.min(max_rate);
        if soil_thickness > 0.0 {
            self.soil_perc = self.soil_perc_rate(soil_theta);
            let avail = (soil_theta - soil_field_cap) * soil_thickness;
            let max_rate = avail.max(0.0) / self.tstep - self.soil_evap;
            self.soil_perc = self.soil_perc.min(max_rate);
            self.soil_perc = self.soil_perc.max(0.0);
        } else {
            self.soil_perc = self.pave_perc;
        }
        self.storage_exfil = self.storage_exfil_rate();
        self.storage_drain = 0.0;
        if p.drain.coeff > 0.0 {
            self.storage_drain =
                self.storage_drain_rate(storage_depth, soil_theta, pave_depth, surface_depth);
        }
        if soil_thickness == 0.0
            && storage_depth >= storage_thickness
            && pave_depth >= pave_thickness
        {
            let max_rate = self.storage_evap + self.storage_drain + self.storage_exfil;
            if self.pave_perc > max_rate {
                self.pave_perc = max_rate;
            } else {
                self.storage_exfil = self.storage_exfil.min(self.pave_perc);
                self.storage_drain = self.pave_perc - self.storage_exfil;
            }
            self.soil_perc = self.pave_perc;
            self.surface_infil = self.surface_infil.min(self.pave_perc);
        } else if soil_thickness > 0.0
            && storage_depth >= storage_thickness
            && soil_theta >= soil_porosity
            && pave_depth >= pave_thickness
        {
            let mut max_rate = self.storage_exfil + self.storage_drain;
            if self.soil_perc < max_rate {
                max_rate = self.soil_perc;
            } else {
                max_rate = max_rate.min(self.pave_perc);
            }
            if max_rate > self.storage_exfil {
                self.storage_drain = max_rate - self.storage_exfil;
            } else {
                self.storage_exfil = max_rate;
                self.storage_drain = 0.0;
            }
            self.soil_perc = max_rate;
            self.pave_perc = max_rate;
            self.surface_infil = self.surface_infil.min(self.pave_perc);
        } else if soil_thickness > 0.0
            && storage_depth >= storage_thickness
            && soil_theta >= soil_porosity
        {
            let max_rate = self.storage_drain + self.storage_exfil;
            if self.soil_perc > max_rate {
                self.soil_perc = max_rate;
            } else {
                self.storage_exfil = self.storage_exfil.min(self.soil_perc);
                self.storage_drain = self.soil_perc - self.storage_exfil;
            }
            self.pave_perc = self.pave_perc.min(self.soil_perc);
            let avail = (pave_thickness - pave_depth) * pave_void_frac;
            let max_rate = avail / self.tstep + self.pave_perc + self.pave_evap;
            self.surface_infil = self.surface_infil.min(max_rate);
        } else if soil_thickness > 0.0
            && pave_depth >= pave_thickness
            && soil_theta >= soil_porosity
        {
            self.pave_perc = self.pave_perc.min(self.soil_perc);
            self.soil_perc = self.pave_perc;
            self.surface_infil = self.surface_infil.min(self.pave_perc);
            let max_rate =
                (self.storage_volume / self.tstep + self.soil_perc - self.storage_evap).max(0.0);
            self.storage_exfil = self.storage_exfil.min(max_rate);
        } else {
            let max_rate =
                (self.soil_perc - self.storage_evap + self.storage_volume / self.tstep).max(0.0);
            self.storage_exfil = self.storage_exfil.min(max_rate);
            if self.storage_drain > 0.0 {
                let mut max_rate = -self.storage_exfil - self.storage_evap;
                if storage_depth >= storage_thickness {
                    max_rate += self.soil_perc;
                }
                if p.drain.offset <= storage_depth {
                    max_rate += (storage_depth - p.drain.offset) * storage_void_frac / self.tstep;
                }
                max_rate = max_rate.max(0.0);
                self.storage_drain = self.storage_drain.min(max_rate);
            }
            let avail = (storage_thickness - storage_depth) * storage_void_frac;
            let mut max_rate =
                (avail / self.tstep + self.storage_evap + self.storage_drain + self.storage_exfil)
                    .max(0.0);
            if soil_thickness > 0.0 {
                self.soil_perc = self.soil_perc.min(max_rate);
                max_rate =
                    (soil_porosity - soil_theta) * soil_thickness / self.tstep + self.soil_perc;
            }
            self.pave_perc = self.pave_perc.min(max_rate);
            let avail = (pave_thickness - pave_depth) * pave_void_frac;
            let max_rate = avail / self.tstep + self.pave_perc + self.pave_evap;
            self.surface_infil = self.surface_infil.min(max_rate);
        }
        self.surface_outflow = self.outflow_rate(surface_depth);
        f[SURF] =
            self.surface_inflow - self.surface_evap - self.surface_infil - self.surface_outflow;
        f[PAVE] = (self.surface_infil - self.pave_evap - self.pave_perc) / pave_void_frac;
        let storage_inflow;
        if p.soil.thickness > 0.0 {
            f[SOIL] = (self.pave_perc - self.soil_evap - self.soil_perc) / soil_thickness;
            storage_inflow = self.soil_perc;
        } else {
            f[SOIL] = 0.0;
            storage_inflow = self.pave_perc;
            self.soil_perc = 0.0;
        }
        f[STOR] = (storage_inflow - self.storage_evap - self.storage_exfil - self.storage_drain)
            / storage_void_frac;
    }

    fn swale(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let p = self.p;
        let depth = x[SURF].min(p.surface.thickness);
        let d_store = 0.0;
        let mut slope = p.surface.side_slope;
        let top_width = self.u.full_width.max(0.5);
        let mut bot_width = top_width - 2.0 * slope * p.surface.thickness;
        if bot_width < 0.5 {
            bot_width = 0.5;
            slope = 0.5 * (top_width - 0.5) / p.surface.thickness;
        }
        let lid_area = self.u.area;
        let length = lid_area / top_width;
        let surf_width = bot_width + 2.0 * slope * depth;
        let surf_area = length * surf_width;
        let mut flow_area = (depth * (bot_width + slope * depth)) * p.surface.void_frac;
        let volume = length * flow_area;
        let surf_inflow = self.surface_inflow * lid_area;
        self.surface_evap = self.evap_rate * surf_area;
        self.surface_evap = self.surface_evap.min(volume / self.tstep);
        self.storage_exfil = self.surface_infil * surf_area;
        let x_depth = depth - d_store;
        if x_depth <= ZERO {
            self.surface_outflow = 0.0;
        } else {
            flow_area -= (d_store * (bot_width + slope * d_store)) * p.surface.void_frac;
            if flow_area < ZERO {
                self.surface_outflow = 0.0;
            } else {
                let bw = bot_width + 2.0 * d_store * slope;
                let mut hyd_radius = bw + 2.0 * x_depth * (1.0 + slope * slope).sqrt();
                hyd_radius = flow_area / hyd_radius;
                self.surface_outflow = p.surface.alpha * flow_area * hyd_radius.powf(2. / 3.);
            }
        }
        let mut dvdt = surf_inflow - self.surface_evap - self.storage_exfil - self.surface_outflow;
        if depth == p.surface.thickness && dvdt > 0.0 {
            self.surface_outflow += dvdt;
            dvdt = 0.0;
        }
        self.surface_evap /= lid_area;
        self.storage_exfil /= lid_area;
        self.surface_outflow /= lid_area;
        f[SURF] = dvdt / surf_area;
        f[SOIL] = 0.0;
        f[STOR] = 0.0;
        self.surface_volume = volume / lid_area;
        self.soil_volume = 0.0;
        self.storage_volume = 0.0;
    }

    fn barrel(&mut self, x: &[f64; MAX_LAYERS], f: &mut [f64; MAX_LAYERS]) {
        let p = self.p;
        let storage_depth = x[STOR];
        self.surface_volume = 0.0;
        self.soil_volume = 0.0;
        self.storage_volume = storage_depth;
        self.surface_infil = 0.0;
        self.surface_outflow = 0.0;
        self.storage_drain = 0.0;
        if p.drain.delay == 0.0 || self.u.dry_time >= p.drain.delay {
            let head = storage_depth - p.drain.offset;
            if head > 0.0 {
                self.storage_drain = self.storage_drain_rate(storage_depth, 0.0, 0.0, 0.0);
                self.storage_drain = self.storage_drain.min(head / self.tstep);
            }
        }
        self.storage_inflow = self.surface_inflow;
        let max_value = (p.storage.thickness - storage_depth) / self.tstep + self.storage_drain;
        self.storage_inflow = self.storage_inflow.min(max_value);
        self.surface_infil = self.storage_inflow;
        f[SURF] = self.surface_inflow - self.storage_inflow;
        f[STOR] = self.storage_inflow - self.storage_drain;
        f[SOIL] = 0.0;
    }

    fn outflow_rate(&self, depth: f64) -> f64 {
        let delta = depth - self.p.surface.thickness;
        if delta < 0.0 {
            return 0.0;
        }
        let outflow =
            self.p.surface.alpha * delta.powf(5.0 / 3.0) * self.u.full_width / self.u.area;
        outflow.min(delta / self.tstep)
    }

    fn pavement_perm_rate(&mut self) -> f64 {
        let mut perm_reduction = 0.0;
        let clog_factor = self.p.pavement.clog_factor;
        let regen_days = self.p.pavement.regen_days;
        if clog_factor > 0.0 {
            if regen_days > 0.0
                && self.old_runoff_time_ms / 1000.0 / 86_400.0 >= self.u.next_regen_day
            {
                self.u.vol_treated *= 1.0 - self.p.pavement.regen_degree;
                self.u.next_regen_day += regen_days;
            }
            perm_reduction = (self.u.vol_treated / clog_factor).min(1.0);
        }
        self.p.pavement.k_sat * (1.0 - perm_reduction)
    }

    fn soil_perc_rate(&self, theta: f64) -> f64 {
        if theta <= self.p.soil.field_cap {
            return 0.0;
        }
        let delta = self.p.soil.porosity - theta;
        self.p.soil.k_sat * (-delta * self.p.soil.k_slope).exp()
    }

    fn storage_exfil_rate(&self) -> f64 {
        if self.p.storage.k_sat == 0.0 || self.max_native_infil == 0.0 {
            return 0.0;
        }
        let mut clog_factor = self.p.storage.clog_factor;
        if clog_factor > 0.0 {
            clog_factor = (self.u.water_balance.inflow / clog_factor).min(1.0);
        }
        let infil = self.p.storage.k_sat * (1.0 - clog_factor);
        infil.min(self.max_native_infil)
    }

    fn storage_drain_rate(
        &self,
        storage_depth: f64,
        soil_theta: f64,
        pave_depth: f64,
        surface_depth: f64,
    ) -> f64 {
        let p = self.p;
        let mut head = storage_depth;
        let mut outflow = 0.0;
        if storage_depth >= p.storage.thickness {
            if p.soil.thickness > 0.0 {
                if soil_theta > p.soil.field_cap {
                    head += (soil_theta - p.soil.field_cap) / (p.soil.porosity - p.soil.field_cap)
                        * p.soil.thickness;
                    if soil_theta >= p.soil.porosity {
                        if p.pavement.thickness > 0.0 {
                            head += pave_depth;
                            if pave_depth >= p.pavement.thickness {
                                head += surface_depth;
                            }
                        } else {
                            head += surface_depth;
                        }
                    }
                }
            } else if p.pavement.thickness > 0.0 {
                head += pave_depth;
                if pave_depth >= p.pavement.thickness {
                    head += surface_depth;
                }
            }
        }
        if self.u.old_drain_flow == 0.0 && head <= p.drain.h_open {
            return 0.0;
        }
        if self.u.old_drain_flow > 0.0 && head <= p.drain.h_close {
            return 0.0;
        }
        head -= p.drain.offset;
        if head > ZERO {
            head *= self.ucf_raindepth;
            outflow = p.drain.coeff * head.powf(p.drain.expon);
            if let Some(c) = &p.drain.q_curve {
                outflow *= table_lookup(c, head);
            }
            outflow /= self.ucf_rainfall;
        }
        outflow
    }

    fn drain_mat_outflow(&self, depth: f64) -> f64 {
        let mut result = self.soil_perc;
        if self.p.drain_mat.alpha > 0.0 {
            result = self.p.drain_mat.alpha * depth.powf(5.0 / 3.0) * self.u.full_width
                / self.u.area
                * self.p.drain_mat.void_frac;
        }
        result
    }

    fn evap_rates(
        &mut self,
        surface_vol: f64,
        pave_vol: f64,
        soil_vol: f64,
        storage_vol: f64,
        perv_frac: f64,
    ) {
        let mut avail = self.evap_rate;
        self.surface_evap = avail.min(surface_vol / self.tstep);
        self.surface_evap = self.surface_evap.max(0.0);
        avail = (avail - self.surface_evap).max(0.0);
        avail *= perv_frac;
        if self.surface_infil > 0.0 {
            self.pave_evap = 0.0;
            self.soil_evap = 0.0;
            self.storage_evap = 0.0;
        } else {
            self.pave_evap = avail.min(pave_vol / self.tstep);
            avail = (avail - self.pave_evap).max(0.0);
            self.soil_evap = avail.min(soil_vol / self.tstep);
            avail = (avail - self.soil_evap).max(0.0);
            self.storage_evap = avail.min(storage_vol / self.tstep);
        }
    }

    fn overflow_rate(&self, surface_depth: &mut f64) -> f64 {
        let delta = *surface_depth - self.p.surface.thickness;
        if delta <= 0.0 {
            return 0.0;
        }
        *surface_depth = self.p.surface.thickness;
        delta * self.p.surface.void_frac / self.tstep
    }
}

/// `table_lookup` (`table.c`): the curve's value at `x`, held flat beyond its ends; 0 for a
/// curve with no points.
fn table_lookup(pts: &[(f64, f64)], x: f64) -> f64 {
    let Some(&(mut x1, mut y1)) = pts.first() else {
        return 0.0;
    };
    if x <= x1 {
        return y1;
    }
    for &(x2, y2) in &pts[1..] {
        if x <= x2 {
            return crate::table::interpolate(x, x1, y1, x2, y2);
        }
        x1 = x2;
        y1 = y2;
    }
    y1
}

/// `datetime_getTimeStamp(M_D_Y, ...)`: `MM/DD/YYYY HH:MM:SS`.
fn time_stamp(date: crate::datetime::DateTime) -> String {
    let (y, m, d) = crate::datetime::decode_date(date);
    let (hr, min, sec) = crate::datetime::decode_time(date);
    format!("{m:02}/{d:02}/{y:04} {hr:02}:{min:02}:{sec:02}")
}

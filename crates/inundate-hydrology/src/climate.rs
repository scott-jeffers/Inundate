//! EPA SWMM 5.2.4's climate (`climate.c`, public domain), ported exactly: evaporation in all
//! its forms, air temperature from a time series or a climate file, wind speed, the monthly
//! adjustments and soil recovery pattern, and the four climate file formats (user prepared,
//! NCDC GHCN Daily, NCDC TD-3200, Canadian DLY02/DLY04).

use crate::cscan::{Spec, TextFile, Val, atof, atoi, scan_f64, sscanf, sub};
use crate::datetime::{
    DateTime, NO_DATE, day_of_year, days_per_month, decode_date, encode_date, month_of_year,
};
use crate::gage::Series;
use crate::table::Cursor;
/// EPA SWMM's `PI` (`consts.h`), a rounded value.
#[allow(clippy::approx_constant)]
const PI: f64 = 3.141_592_654;

/// EPA SWMM's `MISSING`.
pub const MISSING: f64 = -1.0e10;
/// EPA SWMM's `MMperINCH`.
const MM_PER_INCH: f64 = 25.40;

/// How evaporation rates are given (`EvapTypeWords`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EvapType {
    /// One rate.
    #[default]
    Constant,
    /// A rate for each month.
    Monthly,
    /// A time series (index into the runoff model's series).
    Timeseries(usize),
    /// Hargreaves' method from the climate file's temperatures.
    Temperature,
    /// The climate file's pan evaporation, times monthly pan coefficients.
    File,
}

/// Where air temperature comes from (`Temp.dataSource`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TempSource {
    /// No temperature data.
    #[default]
    None,
    /// A time series (index into the runoff model's series).
    Series(usize),
    /// The climate file's daily minimum and maximum.
    File,
}

/// Units of a GHCN Daily file's values (`TempUnitsWords`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FileUnits {
    /// Tenths of a degree C, tenths of a mm, km/day or tenths of m/s.
    C10,
    /// Degrees C, mm, km/day or m/s.
    C,
    /// Degrees F, inches, miles or mph.
    F,
}

/// Climate inputs: `[EVAPORATION]`, `[TEMPERATURE]` and `[ADJUSTMENTS]`, in user units except
/// where noted.
#[derive(Debug, Clone, PartialEq)]
pub struct ClimateInput {
    /// Form of the evaporation data.
    pub evap_type: EvapType,
    /// Monthly evaporation (constant: all twelve the same), in/day or mm/day.
    pub monthly_evap: [f64; 12],
    /// Monthly pan coefficients for file evaporation.
    pub pan_coeff: [f64; 12],
    /// Monthly soil recovery factors (`RECOVERY` pattern), if a monthly pattern is given.
    pub recovery: Option<[f64; 12]>,
    /// `DRY_ONLY`.
    pub dry_only: bool,
    /// Additive monthly temperature adjustments, °F or °C.
    pub adjust_temp: [f64; 12],
    /// Additive monthly evaporation adjustments, in/day or mm/day.
    pub adjust_evap: [f64; 12],
    /// Multiplicative monthly rainfall adjustments.
    pub adjust_rain: [f64; 12],
    /// Multiplicative monthly conductivity adjustments.
    pub adjust_hydcon: [f64; 12],
    /// Source of air temperature.
    pub temp_source: TempSource,
    /// The climate file's name and contents, if one is used.
    pub file: Option<(String, String)>,
    /// Date to start reading the climate file at (`NO_DATE`: the simulation start).
    pub file_start: DateTime,
    /// Units of a GHCN Daily file (default °F for US input, °C for SI).
    pub file_units: Option<FileUnits>,
    /// Wind speeds from the climate file (otherwise monthly).
    pub wind_from_file: bool,
    /// Monthly average wind speeds, mph or km/h.
    pub wind_monthly: [f64; 12],
    /// Snow parameters: dividing temperature (°F), ATI weight, negative melt ratio.
    pub snotmp: f64,
    /// ATI weight (`Snow.tipm`).
    pub tipm: f64,
    /// Negative melt ratio (`Snow.rnm`).
    pub rnm: f64,
    /// Elevation, ft.
    pub elev: f64,
    /// Latitude, degrees.
    pub anglat: f64,
    /// Longitude correction, hours.
    pub dtlong: f64,
    /// Areal depletion curves, impervious and pervious.
    pub adc: [[f64; 10]; 2],
}

impl Default for ClimateInput {
    /// EPA SWMM's defaults (`project.c`, `setDefaults`).
    fn default() -> Self {
        Self {
            evap_type: EvapType::Constant,
            monthly_evap: [0.0; 12],
            pan_coeff: [1.0; 12],
            recovery: None,
            dry_only: false,
            adjust_temp: [0.0; 12],
            adjust_evap: [0.0; 12],
            adjust_rain: [1.0; 12],
            adjust_hydcon: [1.0; 12],
            temp_source: TempSource::None,
            file: None,
            file_start: NO_DATE,
            file_units: None,
            wind_from_file: false,
            wind_monthly: [0.0; 12],
            snotmp: 34.0,
            tipm: 0.5,
            rnm: 0.6,
            elev: 0.0,
            anglat: 40.0,
            dtlong: 0.0,
            adc: [[1.0; 10]; 2],
        }
    }
}

const TMIN: usize = 0;
const TMAX: usize = 1;
const EVAP: usize = 2;
const WIND: usize = 3;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    User,
    Ghcnd,
    Td3200,
    Dly0204,
}

/// The climate file and its reading state (`climate.c`'s `File*` variables).
#[derive(Debug, Clone)]
struct ClimateFile {
    f: TextFile,
    name: String,
    format: Format,
    year: i64,
    month: i64,
    day: i64,
    last_day: i64,
    elapsed_days: i64,
    value: [f64; 4],
    data: [[f64; 32]; 4],
    line: String,
    field_pos: [Option<usize>; 4],
    date_pos: usize,
    wind_wdmv: bool,
    units: FileUnits,
    si: bool,
}

/// The 7-day moving average of daily temperatures (`TMovAve`).
#[derive(Debug, Clone, Copy, Default)]
struct MovAve {
    t_ave: f64,
    t_rng: f64,
    ta: [f64; 7],
    tr: [f64; 7],
    count: usize,
    front: usize,
}

/// The climate state (`Temp`, `Evap`, `Wind`, `Adjust` and `climate.c`'s shared variables).
#[derive(Debug, Clone)]
pub struct Climate {
    input: ClimateInput,
    si: bool,
    ucf_evaprate: f64,
    ucf_windspeed: f64,
    file: Option<ClimateFile>,
    evap_cursor: Cursor,
    temp_cursor: Cursor,
    /// Air temperature, °F (`Temp.ta`).
    pub ta: f64,
    /// Saturation vapour pressure, in Hg (`Temp.ea`).
    pub ea: f64,
    /// Psychrometric constant (`Temp.gamma`).
    pub gamma: f64,
    tan_anglat: f64,
    prev_tmax: f64,
    tmin: f64,
    tmax: f64,
    trng: f64,
    trng1: f64,
    tave: f64,
    hrsr: f64,
    hrss: f64,
    hrday: f64,
    dhrdy: f64,
    dydif: f64,
    last_day: DateTime,
    tma: MovAve,
    next_evap_date: DateTime,
    next_evap_rate: f64,
    /// Evaporation rate, ft/s (`Evap.rate`).
    pub evap_rate: f64,
    /// Soil recovery factor (`Evap.recoveryFactor`).
    pub recovery_factor: f64,
    /// Wind speed, mph (`Wind.ws`).
    pub ws: f64,
    /// Rainfall adjustment of the current month (`Adjust.rainFactor`).
    pub rain_factor: f64,
    /// Conductivity adjustment of the current month (`Adjust.hydconFactor`).
    pub hydcon_factor: f64,
    /// `Snow.season`, set on each new day when temperatures are given.
    pub season: f64,
}

impl Climate {
    /// `climate_validate` and `climate_openFile`. `si` is the unit system, `start` the
    /// simulation start date (`StartDate`, without its time).
    ///
    /// # Errors
    ///
    /// EPA SWMM's message for a missing or unreadable climate file, or invalid snow melt
    /// parameters.
    pub fn new(mut input: ClimateInput, si: bool, start: DateTime) -> Result<Self, String> {
        let ucf_evaprate = if si { 26_334_720.0 } else { 1_036_800.0 };
        let ucf_windspeed = if si { 1.608 } else { 1.0 };
        let needs_file = input.wind_from_file
            || matches!(input.evap_type, EvapType::File | EvapType::Temperature);
        if needs_file && input.file.is_none() {
            return Err(
                "evaporation or wind speed from a climate file, but no climate file \
                        is given in [TEMPERATURE]"
                    .into(),
            );
        }
        let mut c = Self {
            si,
            ucf_evaprate,
            ucf_windspeed,
            file: None,
            evap_cursor: Cursor::default(),
            temp_cursor: Cursor::default(),
            ta: 70.0,
            ea: 0.0,
            gamma: 0.0,
            tan_anglat: 0.0,
            prev_tmax: MISSING,
            tmin: 0.0,
            tmax: 0.0,
            trng: 0.0,
            trng1: 0.0,
            tave: 0.0,
            hrsr: 0.0,
            hrss: 0.0,
            hrday: 0.0,
            dhrdy: 0.0,
            dydif: 0.0,
            last_day: NO_DATE,
            tma: MovAve::default(),
            next_evap_date: 0.0,
            next_evap_rate: 0.0,
            evap_rate: 0.0,
            recovery_factor: 1.0,
            ws: 0.0,
            rain_factor: 1.0,
            hydcon_factor: 1.0,
            season: 0.0,
            input: input.clone(),
        };
        if let Some((name, text)) = input.file.take() {
            let units = input
                .file_units
                .unwrap_or(if si { FileUnits::C } else { FileUnits::F });
            c.file = Some(ClimateFile::open(
                name,
                text,
                units,
                si,
                c.ta,
                if input.file_start == NO_DATE {
                    start
                } else {
                    input.file_start
                },
            )?);
        }
        let i = &mut c.input;
        if i.tipm < 0.0 || i.tipm > 1.0 || i.rnm < 0.0 || i.rnm > 1.0 {
            return Err("invalid snow melt parameters in [TEMPERATURE]".into());
        }
        let a = i.anglat;
        if a <= -89.99 || a >= 89.99 {
            return Err("invalid latitude in [TEMPERATURE] SNOWMELT".into());
        }
        c.tan_anglat = (a * PI / 180.0).tan();
        let z = i.elev / 1000.0;
        let pa = if z <= 0.0 {
            29.9
        } else {
            29.9 - 1.02 * z + 0.0032 * z.powf(2.4)
        };
        c.gamma = 0.000_359 * pa;
        for m in 0..12 {
            if si {
                i.adjust_temp[m] *= 9.0 / 5.0;
            }
            i.adjust_evap[m] /= ucf_evaprate;
        }
        Ok(c)
    }

    /// `climate_initState` and the `table_tseriesInit` that follows it in `project_init`.
    /// `start` is the simulation start date (`StartDate`, without its time), `end_date_time`
    /// the end of the simulation (`EndDateTime`).
    pub fn init(&mut self, series: &[Series], start: DateTime, end_date_time: DateTime) {
        self.last_day = NO_DATE;
        self.prev_tmax = MISSING;
        self.next_evap_date = start;
        self.next_evap_rate = 0.0;
        if let EvapType::Timeseries(k) = self.input.evap_type {
            let s = &series[k];
            if let Some((d, r)) = self.evap_cursor.first_entry(s) {
                self.next_evap_date = d;
                self.next_evap_rate = r;
            } else {
                self.next_evap_date = 0.0;
                self.next_evap_rate = 0.0;
            }
            if self.next_evap_date < start {
                self.set_next_evap_date(start, series, end_date_time);
            }
            self.evap_rate = self.next_evap_rate / self.ucf_evaprate;
            self.set_next_evap_date(self.next_evap_date, series, end_date_time);
        }
        if self.input.evap_type == EvapType::Temperature {
            self.tma = MovAve::default();
        }
        // project_init: table_tseriesInit for every series, after climate_initState.
        if let EvapType::Timeseries(k) = self.input.evap_type {
            self.evap_cursor.tseries_init(&series[k]);
        }
        if let TempSource::Series(k) = self.input.temp_source {
            self.temp_cursor.tseries_init(&series[k]);
        }
    }

    /// `climate_setState`: returns whether a new day began with temperatures given (when
    /// EPA SWMM updates its snow melt coefficients for `self.season`).
    ///
    /// # Errors
    ///
    /// A climate file that cannot be read.
    pub fn set_state(
        &mut self,
        date: DateTime,
        start_date_time: DateTime,
        end_date_time: DateTime,
        series: &[Series],
    ) -> Result<bool, String> {
        if let Some(f) = &mut self.file {
            f.update(date, start_date_time)?;
        }
        let mut new_day = false;
        if self.input.temp_source != TempSource::None {
            new_day = self.set_temp(date, series);
        }
        self.set_evap(date);
        self.set_wind(date);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let m = (month_of_year(date) - 1) as usize;
        self.rain_factor = self.input.adjust_rain[m];
        self.hydcon_factor = self.input.adjust_hydcon[m];
        self.set_next_evap_date(date, series, end_date_time);
        Ok(new_day)
    }

    /// `climate_getNextEvapDate`.
    #[must_use]
    pub fn next_evap_date(&self) -> DateTime {
        self.next_evap_date
    }

    /// Whether evaporation is only applied in dry periods (`Evap.dryOnly`).
    #[must_use]
    pub fn dry_only(&self) -> bool {
        self.input.dry_only
    }

    /// The climate inputs.
    #[must_use]
    pub fn input(&self) -> &ClimateInput {
        &self.input
    }

    /// `setNextEvapDate`.
    fn set_next_evap_date(&mut self, date: DateTime, series: &[Series], end: DateTime) {
        if self.next_evap_date > date {
            return;
        }
        match self.input.evap_type {
            EvapType::Constant | EvapType::Temperature => self.next_evap_date = date + 365.,
            EvapType::Monthly => {
                let (mut yr, mut mon, _) = decode_date(date);
                if mon == 12 {
                    mon = 1;
                    yr += 1;
                } else {
                    mon += 1;
                }
                self.next_evap_date = encode_date(yr, mon, 1).unwrap_or(0.0);
            }
            EvapType::Timeseries(k) => {
                self.next_evap_date = date + 365.;
                while let Some((d, e)) = self.evap_cursor.next_entry(&series[k]) {
                    if d > end {
                        break;
                    }
                    if d >= date {
                        self.next_evap_date = d;
                        self.next_evap_rate = e;
                        break;
                    }
                }
            }
            EvapType::File => self.next_evap_date = date.floor() + 1.0,
        }
    }

    /// `setTemp`: returns whether a new day began.
    fn set_temp(&mut self, date: DateTime, series: &[Series]) -> bool {
        let mon = month_of_year(date);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let mi = (mon - 1) as usize;
        let the_day = date.floor();
        let mut new_day = false;
        if the_day > self.last_day {
            let day = day_of_year(date);
            if self.input.temp_source == TempSource::File {
                let v = self.file.as_ref().map_or([0.0; 4], |f| f.value);
                self.tmin = v[TMIN] + self.input.adjust_temp[mi];
                self.tmax = v[TMAX] + self.input.adjust_temp[mi];
                if self.tmin > self.tmax {
                    std::mem::swap(&mut self.tmin, &mut self.tmax);
                }
                self.update_temp_times(day);
                if self.input.evap_type == EvapType::Temperature {
                    self.update_temp_move_ave(self.tmin, self.tmax);
                    let e = self.temp_evap(day, self.tma.t_ave, self.tma.t_rng);
                    if let Some(f) = &mut self.file {
                        f.value[EVAP] = e;
                    }
                }
            }
            #[allow(clippy::cast_precision_loss)]
            {
                self.season = (0.017_261_5 * (day as f64 - 81.0)).sin();
            }
            new_day = true;
            self.last_day = date;
        }
        match self.input.temp_source {
            TempSource::File => {
                let hour = (date - the_day) * 24.0;
                self.ta = if hour < self.hrsr {
                    self.tmin + self.trng1 / 2.0 * (PI / self.dydif * (self.hrsr - hour)).sin()
                } else if hour >= self.hrsr && hour <= self.hrss {
                    self.tave + self.trng * (PI / self.dhrdy * (self.hrday - hour)).sin()
                } else {
                    self.tmax - self.trng * (PI / self.dydif * (hour - self.hrss)).sin()
                };
            }
            TempSource::Series(k) => {
                self.ta = self.temp_cursor.tseries_lookup(&series[k], date, true);
                if self.si {
                    self.ta = (9. / 5.) * self.ta + 32.0;
                }
                self.ta += self.input.adjust_temp[mi];
            }
            TempSource::None => {}
        }
        self.ea = 8.1175e6 * (-7701.544 / (self.ta + 405.0265)).exp();
        new_day
    }

    /// `setEvap`.
    fn set_evap(&mut self, date: DateTime) {
        let mon = month_of_year(date);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let mi = (mon - 1) as usize;
        let file_evap = self.file.as_ref().map_or(0.0, |f| f.value[EVAP]);
        match self.input.evap_type {
            EvapType::Constant => self.evap_rate = self.input.monthly_evap[0] / self.ucf_evaprate,
            EvapType::Monthly => self.evap_rate = self.input.monthly_evap[mi] / self.ucf_evaprate,
            EvapType::Timeseries(_) => {
                if date >= self.next_evap_date {
                    self.evap_rate = self.next_evap_rate / self.ucf_evaprate;
                }
            }
            EvapType::File => {
                self.evap_rate = file_evap / self.ucf_evaprate;
                self.evap_rate *= self.input.pan_coeff[mi];
            }
            EvapType::Temperature => self.evap_rate = file_evap / self.ucf_evaprate,
        }
        self.evap_rate += self.input.adjust_evap[mi];
        self.recovery_factor = self.input.recovery.map_or(1.0, |p| p[mi]);
    }

    /// `setWind`.
    fn set_wind(&mut self, date: DateTime) {
        if self.input.wind_from_file {
            self.ws = self.file.as_ref().map_or(0.0, |f| f.value[WIND]);
        } else {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let mi = (month_of_year(date) - 1) as usize;
            self.ws = self.input.wind_monthly[mi] / self.ucf_windspeed;
        }
    }

    /// `updateTempTimes`.
    fn update_temp_times(&mut self, day: i64) {
        #[allow(clippy::cast_precision_loss)]
        let decl = 0.40928 * (0.017_202 * (172.0 - day as f64)).cos();
        let mut arg = -decl.tan() * self.tan_anglat;
        if arg <= -1.0 {
            arg = PI;
        } else if arg >= 1.0 {
            arg = 0.0;
        } else {
            arg = arg.acos();
        }
        let hrang = 3.8197 * arg;
        self.hrsr = 12.0 - hrang + self.input.dtlong;
        self.hrss = 12.0 + hrang + self.input.dtlong - 3.0;
        self.dhrdy = self.hrsr - self.hrss;
        self.dydif = 24.0 + self.hrsr - self.hrss;
        self.hrday = f64::midpoint(self.hrsr, self.hrss);
        self.tave = f64::midpoint(self.tmin, self.tmax);
        self.trng = (self.tmax - self.tmin) / 2.0;
        if self.prev_tmax == MISSING {
            self.trng1 = self.tmax - self.tmin;
        } else {
            self.trng1 = self.prev_tmax - self.tmin;
        }
        self.prev_tmax = self.tmax;
    }

    /// `getTempEvap`: Hargreaves' evaporation, in/day or mm/day.
    fn temp_evap(&self, day: i64, tave: f64, trng: f64) -> f64 {
        let a = 2.0 * PI / 365.0;
        let ta = (tave - 32.0) * 5.0 / 9.0;
        let tr = trng * 5.0 / 9.0;
        let lamda = 2.50 - 0.002_361 * ta;
        #[allow(clippy::cast_precision_loss)]
        let dayf = day as f64;
        let dr = 1.0 + 0.033 * (a * dayf).cos();
        let phi = self.input.anglat * 2.0 * PI / 360.0;
        let del = 0.4093 * (a * (284. + dayf)).sin();
        let omega = (-phi.tan() * del.tan()).acos();
        let ra = 37.6 * dr * (omega * phi.sin() * del.sin() + phi.cos() * del.cos() * omega.sin());
        let mut e = 0.0023 * ra / lamda * tr.sqrt() * (ta + 17.8);
        if e < 0.0 {
            e = 0.0;
        }
        if !self.si {
            e /= MM_PER_INCH;
        }
        e
    }

    /// `updateTempMoveAve`.
    fn update_temp_move_ave(&mut self, tmin: f64, tmax: f64) {
        let t = &mut self.tma;
        let kount = t.count;
        #[allow(clippy::cast_precision_loss)]
        let count = kount as f64;
        let ta = f64::midpoint(tmin, tmax);
        let tr = (tmax - tmin).abs();
        if kount == 7 {
            t.t_ave = (t.t_ave * count + ta - t.ta[t.front]) / count;
            t.t_rng = (t.t_rng * count + tr - t.tr[t.front]) / count;
            t.ta[t.front] = ta;
            t.tr[t.front] = tr;
            t.front += 1;
            if t.front == kount {
                t.front = 0;
            }
        } else {
            t.t_ave = (t.t_ave * count + ta) / (count + 1.0);
            t.t_rng = (t.t_rng * count + tr) / (count + 1.0);
            t.ta[t.front] = ta;
            t.tr[t.front] = tr;
            t.count += 1;
            t.front += 1;
            if t.count == 7 {
                t.front = 0;
            }
        }
    }
}

impl ClimateFile {
    /// `climate_openFile`.
    fn open(
        name: String,
        text: String,
        units: FileUnits,
        si: bool,
        ta: f64,
        from: DateTime,
    ) -> Result<Self, String> {
        let mut c = Self {
            f: TextFile::new(text),
            name,
            format: Format::User,
            year: 0,
            month: 0,
            day: 0,
            last_day: 0,
            elapsed_days: 0,
            value: [ta, ta, 0.0, 0.0],
            data: [[MISSING; 32]; 4],
            line: String::new(),
            field_pos: [None; 4],
            date_pos: 0,
            wind_wdmv: true,
            units,
            si,
        };
        // getFileFormat
        let first = c.f.gets().unwrap_or_default();
        c.format = c
            .file_format(&first)
            .ok_or_else(|| format!("climate file {}: unknown format", c.name))?;
        c.f.rewind();
        c.line.clear();
        let (y0, m0, d0) = decode_date(from);
        c.year = y0;
        c.month = m0;
        c.day = d0;
        let (mut y, mut m) = (i64::MIN, i64::MIN);
        while !c.f.eof() {
            c.line.clear();
            c.read_line(&mut y, &mut m)?;
            if y == c.year && m == c.month {
                break;
            }
        }
        if c.f.eof() {
            return Err(format!(
                "climate file {}: ends before the simulation period",
                c.name
            ));
        }
        c.elapsed_days = 0;
        c.last_day = days_per_month(c.year, c.month);
        c.read_values()?;
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
        let d = c.day as usize;
        for i in TMIN..=WIND {
            if c.data[i][d] != MISSING {
                c.value[i] = c.data[i][d];
            }
        }
        Ok(c)
    }

    /// `getFileFormat` (and `isGhcndFormat`).
    fn file_format(&mut self, line: &str) -> Option<Format> {
        if sub(line, 0, 3) == "DLY" && sub(line, 23, 4) == "9999" {
            return Some(Format::Td3200);
        }
        if line.len() >= 233 {
            let n = atoi(sub(line, 13, 3));
            if n == 1 || n == 2 || n == 151 {
                return Some(Format::Dly0204);
            }
        }
        let v = sscanf(
            line,
            &[
                Spec::Str,
                Spec::Int(usize::MAX),
                Spec::Int(usize::MAX),
                Spec::Int(usize::MAX),
                Spec::Str,
            ],
        );
        if v.len() == 5 {
            return Some(Format::User);
        }
        // isGhcndFormat
        let p = line.find("DATE")?;
        self.date_pos = p;
        self.field_pos = [
            line.find("TMIN"),
            line.find("TMAX"),
            line.find("EVAP"),
            None,
        ];
        self.wind_wdmv = true;
        let mut w = line.find("WDMV");
        if w.is_none() {
            self.wind_wdmv = false;
            w = line.find("AWND");
        }
        self.field_pos[WIND] = w;
        self.field_pos
            .iter()
            .any(Option::is_some)
            .then_some(Format::Ghcnd)
    }

    /// `readFileLine`: year and month of the next line (left as they were at the end).
    fn read_line(&mut self, y: &mut i64, m: &mut i64) -> Result<(), String> {
        while self.line.is_empty() {
            let Some(l) = self.f.gets() else {
                return Ok(());
            };
            self.line = l;
            if self.line.starts_with('\n') {
                self.line.clear();
            }
        }
        let bad = || format!("climate file {}: cannot read a line", self.name);
        match self.format {
            Format::User => {
                let v = sscanf(
                    &self.line,
                    &[Spec::Str, Spec::Int(usize::MAX), Spec::Int(usize::MAX)],
                );
                if v.len() < 3 {
                    return Err(bad());
                }
                if let (Val::Int(a), Val::Int(b)) = (v[1], v[2]) {
                    *y = a;
                    *m = b;
                }
            }
            Format::Td3200 => {
                if self.line.len() < 30 || sub(&self.line, 0, 3) != "DLY" {
                    return Err(bad());
                }
                *y = atoi(sub(&self.line, 17, 4));
                *m = atoi(sub(&self.line, 21, 2));
            }
            Format::Dly0204 => {
                if self.line.len() < 16 {
                    return Err(bad());
                }
                *y = atoi(sub(&self.line, 7, 4));
                *m = atoi(sub(&self.line, 11, 2));
            }
            Format::Ghcnd => {
                let s = self.line.get(self.date_pos..).unwrap_or("");
                let v = sscanf(s, &[Spec::Int(4), Spec::Int(2)]);
                if let [Val::Int(a), Val::Int(b)] = v[..] {
                    *y = a;
                    *m = b;
                } else {
                    *y = -99_999;
                    *m = -99_999;
                }
            }
        }
        Ok(())
    }

    /// `readFileValues`: the next month of data.
    fn read_values(&mut self) -> Result<(), String> {
        self.data = [[MISSING; 32]; 4];
        let (mut y, mut m) = (i64::MIN, i64::MIN);
        loop {
            if self.f.eof() {
                return Ok(());
            }
            let was_empty = self.line.is_empty();
            self.read_line(&mut y, &mut m)?;
            if was_empty && self.line.is_empty() {
                // fgets found the end: y and m are stale and the empty line parses to
                // nothing.
                continue;
            }
            if y > self.year || m > self.month {
                return Ok(());
            }
            match self.format {
                Format::User => self.parse_user_line(),
                Format::Td3200 => self.parse_td3200_line(),
                Format::Dly0204 => self.parse_dly0204_line(),
                Format::Ghcnd => self.parse_ghcnd_line(),
            }
            self.line.clear();
        }
    }

    /// `parseUserFileLine`.
    fn parse_user_line(&mut self) {
        let i = Spec::Int(usize::MAX);
        let v = sscanf(
            &self.line,
            &[
                Spec::Str,
                i,
                i,
                i,
                Spec::Str,
                Spec::Str,
                Spec::Str,
                Spec::Str,
            ],
        );
        if v.len() < 4 {
            return;
        }
        let Val::Int(d) = v[3] else { return };
        if !(1..=31).contains(&d) {
            return;
        }
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
        let d = d as usize;
        let s = |k: usize| match v.get(k) {
            Some(Val::Str(s)) if !s.starts_with('*') => Some(atof(s)),
            _ => None,
        };
        if let Some(mut x) = s(4) {
            if self.si {
                x = 9. / 5. * x + 32.0;
            }
            self.data[TMAX][d] = x;
        }
        if let Some(mut x) = s(5) {
            if self.si {
                x = 9. / 5. * x + 32.0;
            }
            self.data[TMIN][d] = x;
        }
        if let Some(x) = s(6) {
            self.data[EVAP][d] = x;
        }
        if let Some(x) = s(7) {
            self.data[WIND][d] = x;
        }
    }

    /// `parseTD3200FileLine` and `setTD3200FileValues`.
    fn parse_td3200_line(&mut self) {
        let param = sub(&self.line, 11, 4).to_string();
        for (i, word) in ["TMIN", "TMAX", "EVAP", "WDMV"].iter().enumerate() {
            if param != *word {
                continue;
            }
            let n = atoi(sub(&self.line, 27, 3));
            #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
            let n = n.max(0) as usize;
            if self.line.len() < 12 * n + 30 {
                continue;
            }
            for j in 0..n {
                let k = 30 + j * 12;
                let day = atoi(sub(&self.line, k, 2));
                let sign = sub(&self.line, k + 4, 1);
                let value = sub(&self.line, k + 5, 5);
                let flag2 = sub(&self.line, k + 11, 1);
                if value != "99999" && (flag2 == "0" || flag2 == "1") && day > 0 && day <= 31 {
                    let mut x = atof(value);
                    if sign == "-" {
                        x = -x;
                    }
                    if i == EVAP {
                        x /= 100.0;
                        if self.si {
                            x *= MM_PER_INCH;
                        }
                    }
                    if i == WIND {
                        x /= 24.0;
                    }
                    #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
                    {
                        self.data[i][day as usize] = x;
                    }
                }
            }
        }
    }

    /// `parseDLY0204FileLine`.
    fn parse_dly0204_line(&mut self) {
        let p = match atoi(sub(&self.line, 13, 3)) {
            1 => TMAX,
            2 => TMIN,
            151 => EVAP,
            _ => return,
        };
        if self.line.len() < 233 {
            return;
        }
        let mut k = 16;
        for j in 1..=31 {
            let sign = sub(&self.line, k, 1);
            let value = sub(&self.line, k + 1, 5);
            k += 7;
            if value != "99999" && value != "     " {
                let x = if p == EVAP {
                    let mut x = atof(value) / 10.0;
                    if !self.si {
                        x /= MM_PER_INCH;
                    }
                    x
                } else {
                    let mut x = atof(value) / 10.0;
                    if sign == "-" {
                        x = -x;
                    }
                    9. / 5. * x + 32.0
                };
                self.data[p][j] = x;
            }
        }
    }

    /// `parseGhcndFileLine`.
    fn parse_ghcnd_line(&mut self) {
        let s = self.line.get(self.date_pos..).unwrap_or("");
        let v = sscanf(s, &[Spec::Int(4), Spec::Int(2), Spec::Int(2)]);
        let [_, _, Val::Int(d)] = v[..] else { return };
        if !(1..=31).contains(&d) {
            return;
        }
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
        let d = d as usize;
        for i in TMIN..=WIND {
            if let Some(p) = self.field_pos[i]
                && let Some((v, _)) = scan_f64(self.line.get(p..).unwrap_or(""), 8)
                && v.abs() < 9999.
            {
                self.data[i][d] = self.ghcnd_value(i, v);
            }
        }
    }

    /// `convertGhcndValue`.
    fn ghcnd_value(&self, var: usize, v: f64) -> f64 {
        let us = !self.si;
        match var {
            TMIN | TMAX => match self.units {
                FileUnits::C10 => v / 10. * 9.0 / 5.0 + 32.0,
                FileUnits::C => v * 9.0 / 5.0 + 32.0,
                FileUnits::F => v,
            },
            EVAP => match self.units {
                FileUnits::C10 => {
                    let v = v / 10.;
                    if us { v / MM_PER_INCH } else { v }
                }
                FileUnits::C => {
                    if us {
                        v / MM_PER_INCH
                    } else {
                        v
                    }
                }
                FileUnits::F => {
                    if us {
                        v
                    } else {
                        v * MM_PER_INCH
                    }
                }
            },
            _ => match (self.units, self.wind_wdmv) {
                (FileUnits::C10 | FileUnits::C, true) => v * 0.62137 / 24.,
                (FileUnits::C10, false) => v / 10. / 1000. * 0.62137 * 3600.,
                (FileUnits::C, false) => v / 1000. * 0.62137 * 3600.,
                (FileUnits::F, true) => v / 24.,
                (FileUnits::F, false) => v,
            },
        }
    }

    /// `updateFileValues`.
    fn update(&mut self, date: DateTime, start_date_time: DateTime) -> Result<(), String> {
        #[allow(clippy::cast_possible_truncation)]
        let delta_days = (date.floor() - start_date_time.floor()) as i64;
        if delta_days > self.elapsed_days {
            self.elapsed_days += 1;
            self.day += 1;
            if self.day > self.last_day {
                self.month += 1;
                if self.month > 12 {
                    self.month = 1;
                    self.year += 1;
                }
                self.read_values()?;
                self.day = 1;
                self.last_day = days_per_month(self.year, self.month);
            }
            #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
            let d = self.day as usize;
            for i in TMIN..=WIND {
                if self.data[i][d] != MISSING {
                    self.value[i] = self.data[i][d];
                }
            }
        }
        Ok(())
    }
}

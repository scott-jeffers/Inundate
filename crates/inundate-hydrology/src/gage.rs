//! EPA SWMM 5.2.4's rain gages (`gage.c`, public domain), ported exactly, for gages that read
//! a time series or a rain file's record ([`crate::rain`]).

use crate::datetime::{DateTime, NO_DATE, ONE_SECOND, add_seconds};

/// How a gage's values are recorded (`RainTypeWords`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RainType {
    /// Intensity, depth per hour.
    Intensity,
    /// Depth over each interval.
    Volume,
    /// Cumulative depth.
    Cumulative,
}

impl RainType {
    /// EPA SWMM's keyword match (a case-blind prefix match).
    #[must_use]
    pub fn from_keyword(s: &str) -> Option<Self> {
        let up = s.to_ascii_uppercase();
        [
            ("INTENSITY", Self::Intensity),
            ("VOLUME", Self::Volume),
            ("CUMULATIVE", Self::Cumulative),
        ]
        .into_iter()
        .find(|(k, _)| up.starts_with(k))
        .map(|(_, m)| m)
    }
}

/// A time series as EPA SWMM keeps it: dates (days) and values.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Series {
    /// Entry dates, EPA SWMM `DateTime`.
    pub x: Vec<DateTime>,
    /// Entry values, user units.
    pub y: Vec<f64>,
    /// Read from an external file (`file.mode == USE_FILE`).
    pub file: bool,
    /// From a file whose last line holds the last entry and has no newline, so that reading
    /// that entry reaches the end of the file (`feof`).
    pub eof_after_last: bool,
    /// The smallest spacing EPA SWMM found validating the file, when it differs from the
    /// entries' own (a file whose first lines have no date).
    pub dx_min_override: Option<f64>,
}

impl Series {
    /// `table_validate`'s smallest spacing of the dates (`dxMin`), or `BIG` for fewer than
    /// two entries.
    #[must_use]
    pub fn dx_min(&self) -> f64 {
        if let Some(d) = self.dx_min_override {
            return d;
        }
        self.x
            .windows(2)
            .map(|w| w[1] - w[0])
            .fold(1.0e10, f64::min)
    }
}

/// A rain gage reading a time series, with its state.
#[derive(Debug, Clone, PartialEq)]
pub struct Gage {
    /// Index of its series in the list passed to the runoff model.
    pub series: usize,
    /// How the series is recorded.
    pub rain_type: RainType,
    /// Recording interval, s.
    pub interval: i64,
    /// Snow catch factor, applied to precipitation that falls as snow.
    pub snow_factor: f64,
    /// Used by a subcatchment.
    pub is_used: bool,
    /// The lower-numbered gage reading the same series, if any (`coGage`).
    pub co_gage: Option<usize>,
    // --- state
    /// Current rainfall, user units per hour.
    pub rainfall: f64,
    pub(crate) start_date: DateTime,
    pub(crate) end_date: DateTime,
    pub(crate) next_date: DateTime,
    pub(crate) next_rainfall: f64,
    pub(crate) report_rainfall: f64,
    rain_accum: f64,
    cursor: usize,
    /// `Adjust.rainFactor` when values are read: the current month's rainfall adjustment.
    pub rain_factor: f64,
    /// `unitsFactor`: converts a rain file's depth units to the project's.
    pub units_factor: f64,
    /// Reads a rain file's record (EPA SWMM's `RAIN_FILE` data source) rather than a time
    /// series: no co-gage, and none of `gage_validate`'s checks.
    pub from_file: bool,
}

impl Gage {
    /// A gage on series `series`, recorded as `rain_type` every `interval` seconds.
    #[must_use]
    pub fn new(series: usize, rain_type: RainType, interval: i64, snow_factor: f64) -> Self {
        Self {
            series,
            rain_type,
            interval,
            snow_factor,
            is_used: false,
            co_gage: None,
            rainfall: 0.0,
            start_date: NO_DATE,
            end_date: NO_DATE,
            next_date: NO_DATE,
            next_rainfall: 0.0,
            report_rainfall: 0.0,
            rain_accum: 0.0,
            cursor: 0,
            rain_factor: 1.0,
            units_factor: 1.0,
            from_file: false,
        }
    }

    /// `convertRainfall`: a recorded value as an intensity per hour (no rain adjustment).
    fn convert(&mut self, r: f64) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let interval = self.interval as f64;
        let r1 = match self.rain_type {
            RainType::Intensity => r,
            RainType::Volume => r / interval * 3600.0,
            RainType::Cumulative => {
                let r1 = if r < self.rain_accum {
                    r / interval * 3600.0
                } else {
                    (r - self.rain_accum) / interval * 3600.0
                };
                self.rain_accum = r;
                r1
            }
        };
        r1 * self.units_factor * self.rain_factor
    }

    /// `getNextRainfall`: the next non-zero entry.
    fn get_next(&mut self, s: &Series) -> bool {
        self.next_rainfall = 0.0;
        loop {
            if self.cursor + 1 >= s.x.len() {
                return false;
            }
            self.cursor += 1;
            self.next_date = s.x[self.cursor];
            let r = self.convert(s.y[self.cursor]);
            if r != 0.0 {
                self.next_rainfall = r;
                return true;
            }
        }
    }

    /// `gage_initState` (time series gages): `start` is the simulation start.
    pub fn init(&mut self, s: &Series, start: DateTime) {
        self.rainfall = 0.0;
        self.report_rainfall = 0.0;
        self.start_date = NO_DATE;
        self.rain_accum = 0.0;
        // getFirstRainfall
        if s.x.is_empty() {
            return;
        }
        self.cursor = 0;
        self.start_date = s.x[0];
        self.rainfall = self.convert(s.y[0]);
        #[allow(clippy::cast_precision_loss)]
        let interval = self.interval as f64;
        self.end_date = add_seconds(self.start_date, interval);
        if self.start_date > start {
            self.next_date = self.start_date;
            self.next_rainfall = self.rainfall;
            self.start_date = start;
            self.end_date = self.next_date;
            self.rainfall = 0.0;
        } else if !self.get_next(s) {
            self.next_date = NO_DATE;
        }
    }

    /// `gage_setState` for a gage without a co-gage.
    pub fn set_state(&mut self, s: &Series, t: DateTime) {
        if !self.is_used {
            return;
        }
        let t = t + ONE_SECOND;
        #[allow(clippy::cast_precision_loss)]
        let interval = self.interval as f64;
        loop {
            if self.start_date == NO_DATE || t < self.start_date {
                self.rainfall = 0.0;
                return;
            }
            if t < self.end_date {
                return;
            }
            if self.next_date == NO_DATE || t < self.next_date {
                self.rainfall = 0.0;
                return;
            }
            self.start_date = self.next_date;
            self.end_date = add_seconds(self.start_date, interval);
            self.rainfall = self.next_rainfall;
            if !self.get_next(s) {
                self.next_date = NO_DATE;
            }
        }
    }

    /// `gage_getNextRainDate`.
    #[must_use]
    pub fn next_rain_date(&self, date: DateTime) -> DateTime {
        if !self.is_used {
            return date;
        }
        let d = date + ONE_SECOND;
        if d < self.start_date {
            return self.start_date;
        }
        if d < self.end_date {
            return self.end_date;
        }
        self.next_date
    }

    /// `gage_setReportRainfall` for a gage without a co-gage.
    pub fn set_report_rainfall(&mut self, report_date: DateTime) {
        let d = report_date + ONE_SECOND;
        self.report_rainfall = if d < self.end_date {
            self.rainfall
        } else if d < self.next_date {
            0.0
        } else {
            self.next_rainfall
        };
    }
}

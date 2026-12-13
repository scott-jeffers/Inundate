//! EPA SWMM 5.2.4's rainfall files (`rain.c`, public domain), ported exactly: the records a
//! rain gage reads from an external rainfall file, as EPA SWMM writes them to its rainfall
//! interface file. Formats: EPA SWMM's standard space-delimited format, NCDC NWS TD-3240 and
//! TD-3260 (fixed width, space and comma delimited, with or without station names), NWS
//! online retrieval (hourly and 15 minute), Canadian AES hourly, and CMC hourly and
//! 15 minute.

use crate::cscan::{Got, MAXLINE, TextFile, int, scanf};
use crate::datetime::{DateTime, NO_DATE, add_seconds, encode_date, encode_time, time_diff};
use crate::gage::RainType;

const MM_PER_INCH: f64 = 25.40;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    NwsTape,
    NwsSpace,
    NwsComma,
    NwsOnline60,
    NwsOnline15,
    AesHly,
    CmcHly,
    CmcFif,
    Std,
}

/// A gage's rain file request (`[RAINGAGES] ... FILE name station units [start]`).
#[derive(Debug, Clone, PartialEq)]
pub struct RainFileGage {
    /// How values are recorded (read for the standard format only).
    pub rain_type: RainType,
    /// The gage's recording interval, s (used for the standard format only).
    pub interval: i64,
    /// Station ID in the file.
    pub station: String,
    /// Depths in millimetres (`MM`), else inches.
    pub mm: bool,
    /// First date to read (`NO_DATE`: from the file's start).
    pub start: DateTime,
}

/// A gage's record on EPA SWMM's rainfall interface file: its recording interval and each
/// period's start date and depth in inches (single precision, as stored).
#[derive(Debug, Clone, PartialEq)]
pub struct RainRecord {
    /// Recording interval, s.
    pub interval: i64,
    /// Start of each recorded period with rain, and its depth, in.
    pub values: Vec<(DateTime, f32)>,
}

/// `rain.c`'s shared variables for the gage being read.
struct Reader<'a> {
    name: &'a str,
    format: Format,
    has_station_name: bool,
    units_factor: f64,
    interval: i64,
    time_offset: i64,
    data_offset: usize,
    value_offset: usize,
    rain_type: RainType,
    station: Option<String>,
    rain_accum: f32,
    accum_start: DateTime,
    previous: DateTime,
    out: Vec<(DateTime, f32)>,
}

/// `datetime_encodeDate`, `-DateDelta` (EPA SWMM's `NO_DATE`) for a date that does not exist.
fn date(y: i64, m: i64, d: i64) -> DateTime {
    encode_date(y, m, d).unwrap_or(NO_DATE)
}

/// `getNWSInterval`.
fn nws_interval(elem: &str) -> i64 {
    match elem {
        "HPCP" => 3600,
        "QPCP" | "QGAG" => 900,
        _ => 0,
    }
}

/// `&line[k]`: the line from byte `k` (empty past its end).
fn from(line: &str, k: usize) -> &str {
    line.get(k..).unwrap_or("")
}

/// Reads gage `g`'s record from rain file `name` with contents `text`, as `addGageToRainFile`
/// writes it.
///
/// # Errors
///
/// EPA SWMM's message for a file of unknown format, records out of sequence, or no data for
/// the gage.
pub fn read_rain_file(name: &str, text: String, g: &RainFileGage) -> Result<RainRecord, String> {
    let mut f = TextFile::new(text);
    let mut r = Reader {
        name,
        format: Format::Std,
        has_station_name: false,
        units_factor: 1.0,
        interval: 0,
        time_offset: 0,
        data_offset: 0,
        value_offset: 0,
        rain_type: g.rain_type,
        station: None,
        rain_accum: 0.0,
        accum_start: NO_DATE,
        previous: NO_DATE,
        out: Vec::new(),
    };
    let hdr = r
        .find_format(&mut f, g)
        .ok_or_else(|| format!("rain file {name}: unknown format"))?;
    // readFile
    f.rewind();
    for _ in 0..hdr {
        if f.gets().is_none() {
            return r.finish();
        }
    }
    let (day1, day2) = (g.start, NO_DATE);
    while let Some(line) = f.gets() {
        let n = match r.format {
            Format::Std => r.read_std_line(&line, day1, day2)?,
            Format::AesHly | Format::CmcHly | Format::CmcFif => r.read_cmc_line(&line, day1, day2),
            _ => r.read_nws_line(&line, day1, day2),
        };
        if n < 0 {
            break;
        }
    }
    r.finish()
}

impl Reader<'_> {
    fn finish(self) -> Result<RainRecord, String> {
        if self.out.is_empty() {
            return Err(format!(
                "rain file {}: no rainfall for its gage's station",
                self.name
            ));
        }
        Ok(RainRecord {
            interval: self.interval,
            values: self.out,
        })
    }

    /// `findFileFormat`: the number of header lines, or `None` for an unknown format.
    #[allow(clippy::too_many_lines)]
    fn find_format(&mut self, f: &mut TextFile, g: &RainFileGage) -> Option<usize> {
        self.has_station_name = false;
        self.units_factor = 1.0;
        self.interval = 0;
        let mut hdr = 0;
        for _ in 1..=5 {
            let line = f.gets()?;
            let nws = |v: &[Got<'_>], k: usize| match v.get(k) {
                Some(Got::Str(e)) => nws_interval(e),
                _ => 0,
            };
            let v = scanf(&line, "%6ld %2d %4s");
            if v.len() == 3 {
                self.interval = nws(&v, 2);
                self.time_offset = self.interval;
                if self.interval > 0 {
                    self.format = Format::NwsSpace;
                    break;
                }
            }
            // &line[37] past the end of a short line reads stale memory in EPA SWMM; it
            // is taken as no match here.
            let v = scanf(from(&line, 37), "%2d %4s %2s %4d");
            if line.len() > 37 && v.len() == 4 {
                self.interval = nws(&v, 1);
                self.time_offset = self.interval;
                if self.interval > 0 {
                    self.format = Format::NwsSpace;
                    self.has_station_name = true;
                    break;
                }
            }
            let v = scanf(&line, "%6ld,%2d,%4s");
            if v.len() == 3 {
                self.interval = nws(&v, 2);
                self.time_offset = self.interval;
                if self.interval > 0 {
                    self.format = Format::NwsComma;
                    break;
                }
            }
            let v = scanf(from(&line, 37), "%2d,%4s,%2s,%4d");
            if line.len() > 37 && v.len() == 4 {
                self.interval = nws(&v, 1);
                self.time_offset = self.interval;
                if self.interval > 0 {
                    self.format = Format::NwsComma;
                    self.has_station_name = true;
                    break;
                }
            }
            let v = scanf(&line, "%3s%6ld%2d%4s");
            if v.len() == 4 {
                self.interval = nws(&v, 3);
                self.time_offset = self.interval;
                if self.interval > 0 {
                    self.format = Format::NwsTape;
                    break;
                }
            }
            let v = scanf(&line, "%5s%6ld");
            if v.len() == 2 && v[0] == Got::Str("COOP:") {
                let fmt = self.find_online_format(f)?;
                self.format = fmt;
                break;
            }
            let v = scanf(&line, "%7ld%3d%2d%2d%3d");
            if v.len() == 5 && int(v.get(4)) == Some(123) && line.len() >= 185 {
                self.format = Format::AesHly;
                self.interval = 3600;
                self.time_offset = self.interval;
                self.units_factor = 1.0 / MM_PER_INCH;
                break;
            }
            let v = scanf(&line, "%7ld%4d%2d%2d%3d");
            if v.len() == 5 {
                let elem = int(v.get(4));
                let mut found = false;
                if elem == Some(159) && line.len() >= 691 {
                    self.format = Format::CmcFif;
                    self.interval = 900;
                    found = true;
                } else if elem == Some(123) && line.len() >= 186 {
                    self.format = Format::CmcHly;
                    self.interval = 3600;
                    found = true;
                }
                if found {
                    self.time_offset = self.interval;
                    self.units_factor = 1.0 / MM_PER_INCH;
                    break;
                }
            }
            if self.parse_std_line(&line).is_some() {
                self.format = Format::Std;
                self.rain_type = g.rain_type;
                self.interval = g.interval;
                if g.mm {
                    self.units_factor = 1.0 / MM_PER_INCH;
                }
                self.time_offset = 0;
                self.station = Some(g.station.clone());
                break;
            }
            hdr += 1;
            if hdr == 5 {
                return None;
            }
        }
        Some(hdr)
    }

    /// `findNWSOnlineFormat`.
    fn find_online_format(&mut self, f: &mut TextFile) -> Option<Format> {
        f.rewind();
        let line = f.gets().unwrap_or_default();
        let fmt = if let Some(p) = line.find("HPCP") {
            self.interval = 3600;
            self.value_offset = p;
            Format::NwsOnline60
        } else {
            let p = line.find("QPCP")?;
            self.interval = 900;
            self.value_offset = p;
            Format::NwsOnline15
        };
        self.time_offset = self.interval;
        for _ in 1..=5 {
            let line = f.gets()?;
            if !line.contains("COOP:") {
                continue;
            }
            let p = line.rfind(':')?;
            self.data_offset = p.checked_sub(11)?;
            return Some(fmt);
        }
        None
    }

    /// `parseStdLine`.
    fn parse_std_line(&self, line: &str) -> Option<(i64, i64, i64, i64, i64, f32)> {
        let v = scanf(line, "%s %d %d %d %d %d %f");
        if v.len() < 7 {
            return None;
        }
        if let (Some(st), Got::Str(tok)) = (&self.station, v[0])
            && !tok.eq_ignore_ascii_case(st)
        {
            return None;
        }
        let i = |k: usize| int(v.get(k)).unwrap_or(0);
        #[allow(clippy::cast_possible_truncation)]
        let x = match v[6] {
            Got::Float(x) => x as f32,
            _ => 0.0,
        };
        Some((i(1), i(2), i(3), i(4), i(5), x))
    }

    /// `readStdLine`.
    fn read_std_line(&mut self, line: &str, day1: DateTime, day2: DateTime) -> Result<i32, String> {
        let Some((y, m, d, hour, minute, mut x)) = self.parse_std_line(line) else {
            return Ok(0);
        };
        let date1 = date(y, m, d);
        if day1 != NO_DATE && date1 < day1 {
            return Ok(0);
        }
        if day2 != NO_DATE && date1 > day2 {
            return Ok(-1);
        }
        let date2 = date1 + encode_time(hour, minute, 0);
        if date2 <= self.previous {
            return Err(format!(
                "rain file {}: records out of sequence at {}",
                self.name,
                line.trim_end()
            ));
        }
        self.previous = date2;
        match self.rain_type {
            RainType::Intensity => {
                #[allow(clippy::cast_precision_loss)]
                let iv = self.interval as f32;
                x = x * iv / 3600.0_f32;
            }
            RainType::Cumulative => {
                if x >= self.rain_accum {
                    x -= self.rain_accum;
                    self.rain_accum += x;
                } else {
                    self.rain_accum = x;
                }
            }
            RainType::Volume => {}
        }
        #[allow(clippy::cast_possible_truncation)]
        {
            x *= self.units_factor as f32;
        }
        self.save(date1, hour, minute, x, false);
        Ok(1)
    }

    /// `readNWSLine`.
    #[allow(clippy::too_many_lines)]
    fn read_nws_line(&mut self, line: &str, day1: DateTime, day2: DateTime) -> i32 {
        // strlen(line) - 1: the line without its newline (or last character).
        let len = line.len().saturating_sub(1);
        let (y, m, d, mut k);
        match self.format {
            Format::NwsTape => {
                if len <= 30 {
                    return 0;
                }
                let v = scanf(from(line, 17), "%4d%2d%4d%3d");
                if v.len() < 4 {
                    return 0;
                }
                // EPA SWMM reads "%4d%2d%4d" into year, month and day here.
                (y, m, d) = (int(v.first()), int(v.get(1)), int(v.get(2)));
                k = 30;
            }
            Format::NwsSpace => {
                let name_len = if self.has_station_name { 31 } else { 0 };
                if len <= 28 + name_len {
                    return 0;
                }
                k = 18 + name_len;
                let v = scanf(from(line, k), "%4d %2d %2d");
                if v.len() < 3 {
                    return 0;
                }
                (y, m, d) = (int(v.first()), int(v.get(1)), int(v.get(2)));
                k += 10;
            }
            Format::NwsComma => {
                if len <= 28 {
                    return 0;
                }
                let v = scanf(from(line, 18), "%4d,%2d,%2d");
                if v.len() < 3 {
                    return 0;
                }
                (y, m, d) = (int(v.first()), int(v.get(1)), int(v.get(2)));
                k = 28;
            }
            Format::NwsOnline60 | Format::NwsOnline15 => {
                if len <= self.data_offset + 23 {
                    return 0;
                }
                let v = scanf(from(line, self.data_offset), "%4d%2d%2d");
                if v.len() < 3 {
                    return 0;
                }
                (y, m, d) = (int(v.first()), int(v.get(1)), int(v.get(2)));
                k = self.data_offset + 8;
            }
            _ => return 0,
        }
        let (y, m, d) = (y.unwrap_or(0), m.unwrap_or(0), d.unwrap_or(0));
        let mut date1 = date(y, m, d);
        if day1 != NO_DATE && date1 < day1 {
            return 0;
        }
        if day2 != NO_DATE && date1 > day2 {
            return -1;
        }
        while k < len {
            let mut flag1 = 0u8;
            let mut v: i64 = 99_999;
            let mut hour = 25;
            let mut minute = 0;
            let n;
            let take =
                |g: &[Got<'_>], hour: &mut i64, minute: &mut i64, v: &mut i64, f1: &mut u8| {
                    if let Some(Got::Int(x)) = g.first() {
                        *hour = *x;
                    }
                    if let Some(Got::Int(x)) = g.get(1) {
                        *minute = *x;
                    }
                    if let Some(Got::Int(x)) = g.get(2) {
                        *v = *x;
                    }
                    if let Some(Got::Char(c)) = g.get(3) {
                        *f1 = *c;
                    }
                };
            match self.format {
                Format::NwsTape => {
                    let g = scanf(from(line, k), "%2d%2d%6ld%c%c");
                    n = g.len();
                    take(&g, &mut hour, &mut minute, &mut v, &mut flag1);
                    k += 12;
                }
                Format::NwsSpace => {
                    let g = scanf(from(line, k), " %2d%2d %6ld %c %c");
                    n = g.len();
                    take(&g, &mut hour, &mut minute, &mut v, &mut flag1);
                    k += 16;
                }
                Format::NwsComma => {
                    let g = scanf(from(line, k), ",%2d%2d,%6ld,%c,%c");
                    n = g.len();
                    take(&g, &mut hour, &mut minute, &mut v, &mut flag1);
                    k += 16;
                }
                _ => {
                    let g = scanf(from(line, k), " %2d:%2d");
                    if let Some(Got::Int(x)) = g.first() {
                        hour = *x;
                    }
                    if let Some(Got::Int(x)) = g.get(1) {
                        minute = *x;
                    }
                    // readNwsOnlineValue
                    let s = from(line, self.value_offset);
                    let m = if s.contains('.') {
                        let g2 = scanf(s, "%f %c");
                        if let Some(Got::Float(x)) = g2.first() {
                            #[allow(clippy::cast_possible_truncation)]
                            let x = *x as f32;
                            #[allow(clippy::cast_possible_truncation)]
                            {
                                v = (100.0_f32 * x + 0.5_f32) as i64;
                            }
                        } else {
                            // x keeps its initial 99.99.
                            #[allow(clippy::cast_possible_truncation)]
                            {
                                v = (100.0_f32 * 99.99_f32 + 0.5_f32) as i64;
                            }
                        }
                        if let Some(Got::Char(c)) = g2.get(1) {
                            flag1 = *c;
                        }
                        g2.len()
                    } else {
                        let g2 = scanf(s, "%ld %c");
                        if let Some(Got::Int(x)) = g2.first() {
                            v = *x;
                        }
                        if let Some(Got::Char(c)) = g2.get(1) {
                            flag1 = *c;
                        }
                        g2.len()
                    };
                    n = g.len() + m;
                    if hour == 0 {
                        hour = 24;
                        date1 -= 1.0;
                    }
                    k += len;
                }
            }
            if n < 3 || hour >= 25 {
                break;
            }
            let condition_missing = matches!(flag1, b'{' | b'}' | b'[' | b']');
            let is_missing = condition_missing || flag1 == b'M' || v >= 9999;
            if flag1 == b'a' {
                self.accum_start = date1 + encode_time(hour, minute, 0);
            } else if flag1 == b'A' {
                self.save_accum(date1, hour, minute, v);
            } else {
                #[allow(clippy::cast_precision_loss)]
                let x = v as f32 / 100.0_f32;
                if x > 0.0 || is_missing {
                    self.save(date1, hour, minute, x, is_missing);
                }
            }
        }
        1
    }

    /// `readCMCLine`.
    fn read_cmc_line(&mut self, line: &str, day1: DateTime, day2: DateTime) -> i32 {
        let (mut y, m, d, elem, mut col);
        if self.format == Format::AesHly {
            let v = scanf(line, "%7ld%3d%2d%2d%3d");
            if v.len() < 5 {
                return 0;
            }
            y = int(v.get(1)).unwrap_or(0);
            (m, d, elem) = (int(v.get(2)), int(v.get(3)), int(v.get(4)));
            y += if y < 100 { 2000 } else { 1000 };
            col = 17;
        } else {
            let v = scanf(line, "%7ld%4d%2d%2d%3d");
            if v.len() < 5 {
                return 0;
            }
            y = int(v.get(1)).unwrap_or(0);
            (m, d, elem) = (int(v.get(2)), int(v.get(3)), int(v.get(4)));
            col = 18;
        }
        let date1 = date(y, m.unwrap_or(0), d.unwrap_or(0));
        if day1 != NO_DATE && date1 < day1 {
            return 0;
        }
        if day2 != NO_DATE && date1 > day2 {
            return -1;
        }
        let want = if self.format == Format::CmcFif {
            159
        } else {
            123
        };
        if elem != Some(want) {
            return 0;
        }
        let (mut hour, mut minute) = (0, 0);
        let j_max = if self.format == Format::CmcFif {
            96
        } else {
            24
        };
        for _ in 1..=j_max {
            let g = scanf(from(line, col), "%6ld%c");
            if g.len() < 2 {
                return 0;
            }
            let v = int(g.first()).unwrap_or(0);
            col += 7;
            let is_missing = v == -99_999;
            #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
            let x = (v as f64 / 10.0 / MM_PER_INCH) as f32;
            if x > 0.0 || is_missing {
                self.save(date1, hour, minute, x, is_missing);
            }
            if self.format == Format::CmcFif {
                minute += 15;
                if minute == 60 {
                    minute = 0;
                    hour += 1;
                }
            } else {
                hour += 1;
            }
        }
        1
    }

    /// `saveAccumRainfall`.
    fn save_accum(&mut self, date1: DateTime, hour: i64, minute: i64, v: i64) {
        if self.accum_start == NO_DATE {
            return;
        }
        let date2 = date1 + encode_time(hour, minute, 0);
        let n = time_diff(date2, self.accum_start) / self.interval + 1;
        if v == 99_999 {
            return;
        }
        #[allow(clippy::cast_precision_loss)]
        let x = v as f32 / n as f32 / 100.0_f32;
        if x > 0.0 {
            #[allow(clippy::cast_precision_loss)]
            let mut d = add_seconds(self.accum_start, -(self.time_offset as f64));
            for _ in 0..n {
                self.out.push((d, x));
                #[allow(clippy::cast_precision_loss)]
                {
                    d = add_seconds(d, self.interval as f64);
                }
            }
        }
        self.accum_start = NO_DATE;
    }

    /// `saveRainfall`.
    fn save(&mut self, date1: DateTime, hour: i64, minute: i64, x: f32, missing: bool) {
        if !missing {
            let seconds = 3600 * hour + 60 * minute - self.time_offset;
            #[allow(clippy::cast_precision_loss)]
            let date2 = add_seconds(date1, seconds as f64);
            self.out.push((date2, x));
        }
    }
}

/// Lines longer than this are split by `fgets`.
const _: () = assert!(MAXLINE == 1024);

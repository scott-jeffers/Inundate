//! EPA SWMM 5.2.4's time series tables (`table.c`, public domain), ported exactly: reading a
//! series from an external file, and the entry cursor and time bracket that evaporation and
//! temperature series are read through.

use crate::cscan::{TextFile, tokens};
use crate::datetime::{DateTime, get_double, str_to_date, str_to_time};
use crate::gage::Series;

/// `table_parseFileLine`: `Err(())` for a comment or blank line, `Ok(None)` for a line that
/// cannot be read, else the entry.
fn parse_file_line(line: &str, last_date: &mut DateTime) -> Result<Option<(f64, f64)>, ()> {
    let t = tokens(line, 3);
    // strtok(line, SEPSTR): the first token, or a comment.
    match line.split([' ', '\t', '\n', '\r']).find(|s| !s.is_empty()) {
        None => return Err(()),
        Some(s) if s.starts_with(';') => return Err(()),
        Some(_) => {}
    }
    let (ts, ys) = match t.len() {
        2 => (t[0], t[1]),
        3 => {
            let Some(d) = str_to_date(t[0]) else {
                return Ok(None);
            };
            *last_date = d;
            (t[1], t[2])
        }
        _ => return Ok(None),
    };
    let time = match get_double(ts) {
        Some(h) => h / 24.0,
        None => match str_to_time(ts) {
            Some(x) => x,
            None => return Ok(None),
        },
    };
    let Some(y) = get_double(ys) else {
        return Ok(None);
    };
    Ok(Some((*last_date + time, y)))
}

/// One pass over a series file as `table_getFirstEntry` and `table_getNextEntry` read it:
/// the entries until the first line that cannot be read, and whether the file was read to its
/// end.
fn file_pass(f: &mut TextFile, last_date: &mut DateTime) -> (Vec<(f64, f64)>, bool, bool) {
    f.rewind();
    let mut out = Vec::new();
    let mut eof_after_last = false;
    loop {
        if f.eof() {
            return (out, true, eof_after_last);
        }
        let Some(line) = f.gets() else {
            return (out, true, eof_after_last);
        };
        match parse_file_line(&line, last_date) {
            Err(()) => {}
            Ok(None) => return (out, f.eof(), eof_after_last),
            Ok(Some(e)) => {
                out.push(e);
                eof_after_last = f.eof();
            }
        }
    }
}

/// A time series read from an external file as EPA SWMM reads it: validated in one pass from
/// the simulation start (`table_validate`), then read again during the run, when a first line
/// without a date takes the last date of the previous pass.
///
/// # Errors
///
/// EPA SWMM's message for a file with no valid data, one it cannot read to the end, or times
/// that do not increase.
pub fn series_from_file(name: &str, text: String, start: DateTime) -> Result<Series, String> {
    let mut f = TextFile::new(text);
    let mut last = start;
    let (first, read_all, _) = file_pass(&mut f, &mut last);
    if first.is_empty() {
        return Err(format!("time series {name}: no valid data in its file"));
    }
    let mut dx_min = 1.0e10_f64;
    for w in first.windows(2) {
        let dx = w[1].0 - w[0].0;
        if dx <= 0.0 {
            return Err(format!("time series {name}: times must increase"));
        }
        dx_min = dx_min.min(dx);
    }
    if !read_all {
        return Err(format!("time series {name}: its file could not be read"));
    }
    let (run, _, eof_after_last) = file_pass(&mut f, &mut last);
    let own = Series {
        x: run.iter().map(|e| e.0).collect(),
        y: run.iter().map(|e| e.1).collect(),
        file: true,
        eof_after_last,
        dx_min_override: None,
    };
    let dx_min_override = (own.dx_min() != dx_min).then_some(dx_min);
    Ok(Series {
        dx_min_override,
        ..own
    })
}

/// A table's current entry and time bracket (`thisEntry`, `x1`, `y1`, `x2`, `y2`), and for a
/// file series whether its end has been read (`feof`).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Cursor {
    this: usize,
    x1: f64,
    y1: f64,
    x2: f64,
    y2: f64,
    eof: bool,
}

impl Cursor {
    /// `table_getFirstEntry`.
    pub fn first_entry(&mut self, s: &Series) -> Option<(f64, f64)> {
        if s.x.is_empty() {
            if s.file {
                self.eof = true;
            }
            return None;
        }
        self.this = 0;
        self.eof = s.file && s.x.len() == 1 && s.eof_after_last;
        Some((s.x[0], s.y[0]))
    }

    /// `table_getNextEntry`.
    pub fn next_entry(&mut self, s: &Series) -> Option<(f64, f64)> {
        if s.file && self.eof {
            return None;
        }
        let k = self.this + 1;
        if k >= s.x.len() {
            if s.file {
                self.eof = true;
            }
            return None;
        }
        self.this = k;
        if s.file && k + 1 == s.x.len() && s.eof_after_last {
            self.eof = true;
        }
        Some((s.x[k], s.y[k]))
    }

    /// `table_tseriesInit`.
    pub fn tseries_init(&mut self, s: &Series) {
        let (x, y) = self.first_entry(s).unwrap_or((0.0, 0.0));
        self.x1 = x;
        self.y1 = y;
        self.x2 = x;
        self.y2 = y;
        if let Some((x, y)) = self.next_entry(s) {
            self.x2 = x;
            self.y2 = y;
        }
    }

    /// `table_tseriesLookup`.
    pub fn tseries_lookup(&mut self, s: &Series, x: f64, extend: bool) -> f64 {
        if self.x1 <= x && self.x2 >= x && self.x1 != self.x2 {
            return interpolate(x, self.x1, self.y1, self.x2, self.y2);
        }
        if s.file && self.eof {
            return if extend { self.y1 } else { 0.0 };
        }
        if self.x1 == self.x2 || x < self.x1 {
            let (a, b) = self.first_entry(s).unwrap_or((0.0, 0.0));
            self.x1 = a;
            self.y1 = b;
            if x < self.x1 {
                return if extend { self.y1 } else { 0.0 };
            }
        }
        self.x1 = self.x2;
        self.y1 = self.y2;
        while let Some((a, b)) = self.next_entry(s) {
            self.x2 = a;
            self.y2 = b;
            if x <= self.x2 {
                return interpolate(x, self.x1, self.y1, self.x2, self.y2);
            }
            self.x1 = self.x2;
            self.y1 = self.y2;
        }
        if extend { self.y1 } else { 0.0 }
    }
}

/// `table_interpolate`.
#[must_use]
pub fn interpolate(x: f64, x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    let dx = x2 - x1;
    if dx.abs() < 1.0e-20 {
        return f64::midpoint(y1, y2);
    }
    y1 + (x - x1) * (y2 - y1) / dx
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn file_series_take_dates_from_earlier_lines() {
        let start = 100.0;
        let s = series_from_file(
            "T",
            "; comment\n01/02/1900 0:00 1.5\n6 2.5\n\n01/03/1900 12:00 3".into(),
            start,
        )
        .expect("reads");
        assert_eq!(s.x, vec![3.0, 3.25, 4.5]);
        assert_eq!(s.y, vec![1.5, 2.5, 3.0]);
        assert!(s.eof_after_last);
        let mut c = Cursor::default();
        c.tseries_init(&s);
        assert_eq!(c.tseries_lookup(&s, 3.125, true), 2.0);
        // At the end of the file EPA SWMM holds the bracket's first value.
        assert!((c.tseries_lookup(&s, 4.0, true) - 2.8).abs() < 1e-12);
        assert_eq!(c.tseries_lookup(&s, 5.0, true), 2.5);
    }
}

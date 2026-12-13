//! EPA SWMM 5.2.4's calendar arithmetic (`datetime.c`, public domain), ported exactly.
//!
//! A date and time is a count of days, as a double, since 30 December 1899 (EPA SWMM's
//! `DateTime`). Runoff time steps, rain intervals and report times are all computed in this
//! form in EPA SWMM, with its rounding to whole seconds, so Inundate does the same.

/// Days since 30 December 1899, with the time of day as the fraction.
pub type DateTime = f64;

/// Days from 1 January of year 1 to 30 December 1899 (`DateDelta`).
const DATE_DELTA: i64 = 693_594;
/// Seconds in a day.
pub const SECS_PER_DAY: f64 = 86_400.0;
/// EPA SWMM's `OneSecond` (`gage.c`), a rounded 1/86400.
pub const ONE_SECOND: f64 = 1.157_407_4e-5;
/// EPA SWMM's `NO_DATE` (1 January of year 1).
pub const NO_DATE: DateTime = -693_594.0;

const DAYS_PER_MONTH: [[i64; 12]; 2] = [
    [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31],
    [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31],
];

fn leap(year: i64) -> usize {
    usize::from((year % 4 == 0 && year % 100 != 0) || year % 400 == 0)
}

/// `datetime_encodeDate`: `None` for a date that does not exist.
#[must_use]
pub fn encode_date(year: i64, month: i64, day: i64) -> Option<DateTime> {
    let i = leap(year);
    if !((1..=9999).contains(&year) && (1..=12).contains(&month)) {
        return None;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = (month - 1) as usize;
    if !(1..=DAYS_PER_MONTH[i][m]).contains(&day) {
        return None;
    }
    let mut d = day;
    for j in 0..m {
        d += DAYS_PER_MONTH[i][j];
    }
    let y = year - 1;
    #[allow(clippy::cast_precision_loss)]
    Some((y * 365 + y / 4 - y / 100 + y / 400 + d - DATE_DELTA) as f64)
}

/// `datetime_encodeTime`: hours, minutes and seconds as a fraction of a day.
#[must_use]
pub fn encode_time(hour: i64, minute: i64, second: i64) -> DateTime {
    if hour >= 0 && minute >= 0 && second >= 0 {
        #[allow(clippy::cast_precision_loss)]
        let s = (hour * 3600 + minute * 60 + second) as f64;
        s / SECS_PER_DAY
    } else {
        0.0
    }
}

/// `datetime_decodeTime`: hour, minute and second of the day, rounded to the second.
#[must_use]
pub fn decode_time(time: DateTime) -> (i64, i64, i64) {
    let frac_day = (time - time.floor()) * SECS_PER_DAY;
    #[allow(clippy::cast_possible_truncation)]
    let mut secs = (frac_day + 0.5).floor() as i64;
    if secs >= 86_400 {
        secs = 86_399;
    }
    let (mins, s) = (secs / 60, secs % 60);
    let (mut h, m) = (mins / 60, mins % 60);
    if h > 23 {
        h = 0;
    }
    (h, m, s)
}

/// `datetime_decodeDate`: year, month and day.
#[must_use]
pub fn decode_date(date: DateTime) -> (i64, i64, i64) {
    const D1: i64 = 365;
    const D4: i64 = D1 * 4 + 1;
    const D100: i64 = D4 * 25 - 1;
    const D400: i64 = D100 * 4 + 1;
    #[allow(clippy::cast_possible_truncation)]
    let mut t = date.floor() as i64 + DATE_DELTA;
    if t <= 0 {
        return (0, 1, 1);
    }
    t -= 1;
    let mut y = 1;
    while t >= D400 {
        t -= D400;
        y += 400;
    }
    let (mut i, mut d) = (t / D100, t % D100);
    if i == 4 {
        i -= 1;
        d += D100;
    }
    y += i * 100;
    let (i, d) = (d / D4, d % D4);
    y += i * 4;
    let (mut i, mut d) = (d / D1, d % D1);
    if i == 4 {
        i -= 1;
        d += D1;
    }
    y += i;
    let k = leap(y);
    let mut m = 1;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    loop {
        let days = DAYS_PER_MONTH[k][(m - 1) as usize];
        if d < days {
            break;
        }
        d -= days;
        m += 1;
    }
    (y, m, d + 1)
}

/// `datetime_monthOfYear`.
#[must_use]
pub fn month_of_year(date: DateTime) -> i64 {
    decode_date(date).1
}

/// `datetime_dayOfYear`: 1 for 1 January.
#[must_use]
pub fn day_of_year(date: DateTime) -> i64 {
    let (y, _, _) = decode_date(date);
    let start = encode_date(y, 1, 1).unwrap_or(0.0);
    #[allow(clippy::cast_possible_truncation)]
    let d = (date.floor() - start) as i64;
    d + 1
}

/// `datetime_daysPerMonth`: 0 for a month outside 1 to 12.
#[must_use]
pub fn days_per_month(year: i64, month: i64) -> i64 {
    if !(1..=12).contains(&month) {
        return 0;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    DAYS_PER_MONTH[leap(year)][(month - 1) as usize]
}

/// `datetime_addSeconds`: the time of day is first rounded to the second.
#[must_use]
pub fn add_seconds(date: DateTime, seconds: f64) -> DateTime {
    let d = date.floor();
    let (h, m, s) = decode_time(date);
    #[allow(clippy::cast_precision_loss)]
    let hms = 3600.0 * h as f64 + 60.0 * m as f64 + s as f64;
    d + (hms + seconds) / SECS_PER_DAY
}

/// `datetime_timeDiff`: `date1 − date2` in whole seconds.
#[must_use]
pub fn time_diff(date1: DateTime, date2: DateTime) -> i64 {
    let (d1, d2) = (date1.floor(), date2.floor());
    let (h, m, s) = decode_time(date1);
    let s1 = 3600 * h + 60 * m + s;
    let (h, m, s) = decode_time(date2);
    let s2 = 3600 * h + 60 * m + s;
    #[allow(clippy::cast_possible_truncation)]
    let secs = ((d1 - d2) * SECS_PER_DAY + 0.5).floor() as i64;
    secs + (s1 - s2)
}

/// C's `strtod` over a whole token (EPA SWMM's `getDouble`): `None` unless the whole token is
/// a number.
#[must_use]
pub fn get_double(s: &str) -> Option<f64> {
    s.parse::<f64>().ok()
}

/// The leading integer of `s` as `sscanf("%d")` reads it, and the rest of `s`.
fn scan_int(s: &str) -> Option<(i64, &str)> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut k = usize::from(b.first().is_some_and(|c| *c == b'+' || *c == b'-'));
    let start = k;
    while k < b.len() && b[k].is_ascii_digit() {
        k += 1;
    }
    if k == start {
        return None;
    }
    Some((t[..k].parse().ok()?, &t[k..]))
}

/// `datetime_strToTime`: decimal hours, or `hr:min:sec` with any trailing fields left out.
#[must_use]
pub fn str_to_time(s: &str) -> Option<DateTime> {
    if let Some(h) = get_double(s) {
        return Some(h / 24.0);
    }
    // sscanf(s, "%d:%d:%d", ...): stops at the first field it cannot read.
    let (hr, rest) = scan_int(s)?;
    let (mut min, mut sec) = (0, 0);
    if let Some(r) = rest.strip_prefix(':')
        && let Some((m, rest)) = scan_int(r)
    {
        min = m;
        if let Some(r) = rest.strip_prefix(':')
            && let Some((x, _)) = scan_int(r)
        {
            sec = x;
        }
    }
    (hr >= 0 && min >= 0 && sec >= 0).then(|| encode_time(hr, min, sec))
}

/// `datetime_strToDate` in EPA SWMM's default month-day-year order: month, day and year
/// separated by `/` or `-`, the month a number or its first three letters.
#[must_use]
pub fn str_to_date(s: &str) -> Option<DateTime> {
    if !s.contains(['/', '-']) {
        return None;
    }
    let p: Vec<&str> = s.split(['/', '-']).collect();
    let [m, d, y] = p[..] else { return None };
    let month = match scan_int(m) {
        Some((m, "")) => m,
        _ => {
            const MONTHS: [&str; 12] = [
                "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC",
            ];
            let up = m.get(..3.min(m.len()))?.to_ascii_uppercase();
            1 + i64::try_from(MONTHS.iter().position(|n| up == *n)?).ok()?
        }
    };
    encode_date(scan_int(y)?.0, month, scan_int(d)?.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dates_round_trip_and_match_epa_swmm_epoch() {
        // EPA SWMM's epoch: 12/30/1899 is day 0, so 1/1/1900 is day 2.
        assert_eq!(encode_date(1900, 1, 1), Some(2.0));
        assert_eq!(str_to_date("06/01/2024"), Some(45_444.0));
        assert_eq!(str_to_date("JUN-01-2024"), Some(45_444.0));
        assert_eq!(decode_date(45_444.75), (2024, 6, 1));
        assert_eq!(str_to_date("02/30/2024"), None);
        assert_eq!(str_to_time("0:05"), Some(300.0 / 86_400.0));
        assert_eq!(str_to_time("1.5"), Some(1.5 / 24.0));
        assert_eq!(str_to_time("12:30:15"), Some(45_015.0 / 86_400.0));
    }

    #[test]
    fn seconds_are_added_and_differenced_on_whole_seconds() {
        let d = 45_444.0 + encode_time(23, 59, 0);
        let e = add_seconds(d, 120.0);
        assert_eq!(decode_date(e), (2024, 6, 2));
        assert_eq!(decode_time(e), (0, 1, 0));
        assert_eq!(time_diff(e, d), 120);
    }
}

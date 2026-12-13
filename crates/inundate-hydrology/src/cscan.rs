//! The C library's text parsing as EPA SWMM 5.2.4 uses it on climate, rain and RDII files
//! (`atof`, `atoi`, `sscanf` with `%s`, `%d`, `%Nd` and `%Nlf`), and its `fgets`/`feof` reading
//! of a text file, so that files are read exactly as EPA SWMM reads them.

/// EPA SWMM's `MAXLINE`: `fgets` reads at most this many bytes less one.
pub(crate) const MAXLINE: usize = 1024;

/// Length of the longest prefix of `s` that C's `strtod` reads as a number (after any leading
/// white space, which is counted), or 0.
fn float_prefix(s: &[u8]) -> usize {
    let mut k = 0;
    while k < s.len() && s[k].is_ascii_whitespace() {
        k += 1;
    }
    let lead = k;
    if k < s.len() && (s[k] == b'+' || s[k] == b'-') {
        k += 1;
    }
    let mut digits = 0;
    while k < s.len() && s[k].is_ascii_digit() {
        k += 1;
        digits += 1;
    }
    if k < s.len() && s[k] == b'.' {
        k += 1;
        while k < s.len() && s[k].is_ascii_digit() {
            k += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return 0;
    }
    if k < s.len() && (s[k] == b'e' || s[k] == b'E') {
        let mut e = k + 1;
        if e < s.len() && (s[e] == b'+' || s[e] == b'-') {
            e += 1;
        }
        let start = e;
        while e < s.len() && s[e].is_ascii_digit() {
            e += 1;
        }
        if e > start {
            k = e;
        }
    }
    let _ = lead;
    k
}

/// C's `atof`: the leading number of `s`, 0 if none.
#[must_use]
pub(crate) fn atof(s: &str) -> f64 {
    let b = s.as_bytes();
    let k = float_prefix(b);
    if k == 0 {
        return 0.0;
    }
    s[..k].trim_start().parse().unwrap_or(0.0)
}

/// C's `atoi`: the leading integer of `s`, 0 if none.
#[must_use]
pub(crate) fn atoi(s: &str) -> i64 {
    scan_int(s, usize::MAX).map_or(0, |(v, _)| v)
}

/// `sscanf("%Nd")`: skips white space, then reads an integer of at most `width` characters
/// (sign included). Returns the value and the rest of `s`.
#[must_use]
pub(crate) fn scan_int(s: &str, width: usize) -> Option<(i64, &str)> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let lim = width.min(b.len());
    let mut k = usize::from(lim > 0 && (b[0] == b'+' || b[0] == b'-'));
    let start = k;
    while k < lim && b[k].is_ascii_digit() {
        k += 1;
    }
    if k == start {
        return None;
    }
    // C clamps an overflowing value; files never hold such numbers.
    let v = t[..k].parse::<i64>().unwrap_or(0);
    Some((v, &t[k..]))
}

/// `sscanf("%Nlf")`: skips white space, then reads a number from at most `width` characters.
#[must_use]
pub(crate) fn scan_f64(s: &str, width: usize) -> Option<(f64, &str)> {
    let t = s.trim_start();
    let w = width.min(t.len());
    // Cut at a character boundary.
    let mut w = w;
    while !t.is_char_boundary(w) {
        w -= 1;
    }
    let k = float_prefix(&t.as_bytes()[..w]);
    if k == 0 {
        return None;
    }
    Some((t[..k].parse().ok()?, &t[k..]))
}

/// `sscanf("%s %s ...")`: up to `n` white-space separated tokens.
#[must_use]
pub(crate) fn tokens(s: &str, n: usize) -> Vec<&str> {
    s.split_ascii_whitespace().take(n).collect()
}

/// C's `sstrncpy(dest, &s[from], n)`: at most `n` bytes of `s` from byte `from` (fewer at the
/// end of `s`), as a string.
#[must_use]
pub(crate) fn sub(s: &str, from: usize, n: usize) -> &str {
    let b = s.as_bytes();
    if from >= b.len() {
        return "";
    }
    let end = (from + n).min(b.len());
    std::str::from_utf8(&b[from..end]).unwrap_or("")
}

/// A text file read with C's `fgets` and `feof`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TextFile {
    data: String,
    pos: usize,
    eof: bool,
}

impl TextFile {
    /// A file with contents `data`.
    #[must_use]
    pub fn new(data: String) -> Self {
        Self {
            data,
            pos: 0,
            eof: false,
        }
    }

    /// `rewind`.
    pub fn rewind(&mut self) {
        self.pos = 0;
        self.eof = false;
    }

    /// `feof`.
    #[must_use]
    pub fn eof(&self) -> bool {
        self.eof
    }

    /// `fgets(line, MAXLINE, f)`: the next line, newline included, or `None` at the end.
    pub fn gets(&mut self) -> Option<String> {
        let b = self.data.as_bytes();
        if self.pos >= b.len() {
            self.eof = true;
            return None;
        }
        let mut end = self.pos;
        while end < b.len() && end - self.pos < MAXLINE - 1 {
            end += 1;
            if b[end - 1] == b'\n' {
                break;
            }
        }
        while !self.data.is_char_boundary(end) {
            end -= 1;
        }
        let line = self.data[self.pos..end].to_string();
        self.pos = end;
        if end >= b.len() && !line.ends_with('\n') {
            self.eof = true;
        }
        Some(line)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn c_parsing() {
        assert_eq!(atof(" 12.5abc"), 12.5);
        assert_eq!(atof("abc"), 0.0);
        assert_eq!(atof("1e3"), 1000.0);
        assert_eq!(atof("1e"), 1.0);
        assert_eq!(atoi("-42x"), -42);
        assert_eq!(scan_int("20240131", 4), Some((2024, "0131")));
        assert_eq!(scan_f64("   -12.75   9", 8), Some((-12.75, "   9")));
        let mut f = TextFile::new("a\nb".into());
        assert_eq!(f.gets().as_deref(), Some("a\n"));
        assert!(!f.eof());
        assert_eq!(f.gets().as_deref(), Some("b"));
        assert!(f.eof());
        assert_eq!(f.gets(), None);
    }
}

/// One conversion of a `sscanf` format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Spec {
    /// `%s`.
    Str,
    /// `%Nd` (`usize::MAX` for `%d`).
    Int(usize),
}

/// A value `sscanf` read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Val<'a> {
    /// From `%s`.
    Str(&'a str),
    /// From `%d`.
    Int(i64),
}

/// `sscanf(s, format)` for a format of `%s` and `%d` conversions separated by white space:
/// the values read, up to the first that fails.
#[must_use]
pub(crate) fn sscanf<'a>(s: &'a str, specs: &[Spec]) -> Vec<Val<'a>> {
    let mut out = Vec::new();
    let mut rest = s;
    for spec in specs {
        match spec {
            Spec::Str => {
                let t = rest.trim_start_matches(|c: char| c.is_ascii_whitespace());
                let end = t.find(|c: char| c.is_ascii_whitespace()).unwrap_or(t.len());
                if end == 0 {
                    break;
                }
                out.push(Val::Str(&t[..end]));
                rest = &t[end..];
            }
            Spec::Int(w) => {
                let Some((v, r)) = scan_int(rest, *w) else {
                    break;
                };
                out.push(Val::Int(v));
                rest = r;
            }
        }
    }
    out
}

/// A value read by [`scanf`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Got<'a> {
    /// `%d` or `%ld`.
    Int(i64),
    /// `%f` (single precision) or `%lf`.
    Float(f64),
    /// `%s`.
    Str(&'a str),
    /// `%c`.
    Char(u8),
}

/// C's `sscanf(s, fmt)` for the conversions EPA SWMM's file readers use: `%[N]d`, `%[N]ld`,
/// `%[N]s`, `%c`, `%[N]f`, `%[N]lf`, white space (any amount, none included) and literal
/// characters. Returns the values converted before the first failure. `%f` rounds to single
/// precision, as a `float` would hold it.
#[must_use]
pub(crate) fn scanf<'a>(s: &'a str, fmt: &str) -> Vec<Got<'a>> {
    let b = s.as_bytes();
    let f = fmt.as_bytes();
    let mut out = Vec::new();
    let (mut i, mut k) = (0, 0);
    let skip_ws = |i: &mut usize| {
        while *i < b.len() && b[*i].is_ascii_whitespace() {
            *i += 1;
        }
    };
    while k < f.len() {
        let c = f[k];
        if c.is_ascii_whitespace() {
            skip_ws(&mut i);
            k += 1;
            continue;
        }
        if c != b'%' {
            if i < b.len() && b[i] == c {
                i += 1;
                k += 1;
                continue;
            }
            break;
        }
        k += 1;
        let mut width = 0usize;
        while k < f.len() && f[k].is_ascii_digit() {
            width = width * 10 + usize::from(f[k] - b'0');
            k += 1;
        }
        let mut long = false;
        if k < f.len() && f[k] == b'l' {
            long = true;
            k += 1;
        }
        let Some(&conv) = f.get(k) else { break };
        k += 1;
        let w = if width == 0 { usize::MAX } else { width };
        match conv {
            b'c' => {
                if i >= b.len() {
                    break;
                }
                out.push(Got::Char(b[i]));
                i += 1;
            }
            b'd' => {
                skip_ws(&mut i);
                let start = i;
                let mut j = i;
                if j < b.len() && j - start < w && (b[j] == b'+' || b[j] == b'-') {
                    j += 1;
                }
                let ds = j;
                while j < b.len() && j - start < w && b[j].is_ascii_digit() {
                    j += 1;
                }
                if j == ds {
                    break;
                }
                let Some(t) = s.get(start..j) else { break };
                out.push(Got::Int(t.parse().unwrap_or(0)));
                i = j;
            }
            b's' => {
                skip_ws(&mut i);
                let start = i;
                while i < b.len() && i - start < w && !b[i].is_ascii_whitespace() {
                    i += 1;
                }
                let Some(t) = s.get(start..i).filter(|t| !t.is_empty()) else {
                    break;
                };
                out.push(Got::Str(t));
            }
            b'f' => {
                skip_ws(&mut i);
                let end = if w == usize::MAX {
                    b.len()
                } else {
                    (i + w).min(b.len())
                };
                let n = float_prefix(&b[i..end]);
                if n == 0 {
                    break;
                }
                let Some(t) = s.get(i..i + n) else { break };
                let t = t.trim_start();
                // strtof rounds the decimal once, to single precision.
                let v = if long {
                    t.parse::<f64>().unwrap_or(0.0)
                } else {
                    f64::from(t.parse::<f32>().unwrap_or(0.0))
                };
                out.push(Got::Float(v));
                i += n;
            }
            _ => break,
        }
    }
    out
}

/// The integer of a [`scanf`] value.
pub(crate) fn int(g: Option<&Got<'_>>) -> Option<i64> {
    match g {
        Some(Got::Int(v)) => Some(*v),
        _ => None,
    }
}

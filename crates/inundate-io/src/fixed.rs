//! Fast fixed-point formatting of `f64` with 12 decimals: the text of `format!("{x:.12}")`,
//! bit for bit, for the results writers.
//!
//! `{:.12}` prints the exact binary value rounded to 12 decimals, ties to even, and keeps the
//! sign of a negative value that rounds to zero. The standard library finds the digits with
//! Grisu and falls back to Dragon4 (bignum arithmetic) when Grisu cannot decide, which made
//! the coupled CSV writer a sixth of a small coupled run. Here a finite `x = m 2^e` with
//! `|x| < 2^53` is formatted from the integer `m 10^12 2^e`, rounded exactly in `u128`
//! (`m < 2^53`, `10^12 < 2^40`); other values go to the standard library.

use std::fmt::Write as _;

/// `10^12`.
const SCALE: u128 = 1_000_000_000_000;

/// Appends `format!("{x:.12}")` to `s`.
pub(crate) fn push_fixed12(s: &mut String, x: f64) {
    let bits = x.to_bits();
    let negative = bits >> 63 == 1;
    let biased = i32::try_from((bits >> 52) & 0x7ff).expect("11-bit exponent");
    let fraction = bits & ((1 << 52) - 1);
    // x = m 2^e, |x| < 2^53 when e ≤ 0; infinities, NaN and larger values go to std.
    let (m, e) = if biased == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), biased - 1075)
    };
    if biased == 0x7ff || e > 0 {
        let _ = write!(s, "{x:.12}");
        return;
    }
    let n = u128::from(m) * SCALE;
    let shift = e.unsigned_abs();
    // round(n / 2^shift), ties to even. n < 2^93, so a shift of 94 or more rounds to zero.
    let q = if shift == 0 {
        n
    } else if shift >= 94 {
        0
    } else {
        let q = n >> shift;
        let r = n & ((1 << shift) - 1);
        let half = 1 << (shift - 1);
        if r > half || (r == half && q & 1 == 1) {
            q + 1
        } else {
            q
        }
    };
    if negative {
        s.push('-');
    }
    let whole = u64::try_from(q / SCALE).expect("below 2^53");
    let frac = u64::try_from(q % SCALE).expect("below 10^12");
    push_u64(s, whole);
    s.push('.');
    let mut digits = [b'0'; 12];
    let mut f = frac;
    for d in digits.iter_mut().rev() {
        *d = b'0' + u8::try_from(f % 10).expect("a digit");
        f /= 10;
    }
    s.push_str(std::str::from_utf8(&digits).expect("ASCII digits"));
}

/// Appends the decimal digits of `v`.
fn push_u64(s: &mut String, v: u64) {
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    let mut v = v;
    loop {
        i -= 1;
        buf[i] = b'0' + u8::try_from(v % 10).expect("a digit");
        v /= 10;
        if v == 0 {
            break;
        }
    }
    s.push_str(std::str::from_utf8(&buf[i..]).expect("ASCII digits"));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(x: f64) {
        let mut s = String::new();
        push_fixed12(&mut s, x);
        assert_eq!(s, format!("{x:.12}"), "{x:e} ({:#x})", x.to_bits());
    }

    /// Agrees with `{:.12}` on special values, ties, both signs, subnormals, the edges of the
    /// fast path, and over a million random values at every scale.
    #[test]
    fn matches_std_formatting() {
        for x in [
            0.0,
            -0.0,
            1.0,
            -1.0,
            0.5,
            1e-12,
            5e-13,
            -4e-13,
            -1e-20,
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE * 0.5,
            f64::from_bits(1),
            9007.5,
            2f64.powi(53) - 1.0,
            2f64.powi(53),
            -(2f64.powi(53)),
            1e300,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ] {
            check(x);
        }
        // Exact ties: k 2^-13 · 10^12 has a fractional part of one half for odd k.
        for k in 0..20_000 {
            check(f64::from(k) * 2f64.powi(-13));
            check(-f64::from(k) * 2f64.powi(-13));
            check(f64::from(k) * 2f64.powi(-12) + 2f64.powi(-14));
        }
        let mut rng = inundate_testkit::Rng::new(12);
        for _ in 0..200_000 {
            // Random bit patterns (every exponent), and values at the scales results take.
            check(f64::from_bits(rng.next_u64()));
            let mag = 10f64.powf(rng.range(-15.0, 16.0));
            check(rng.range(-1.0, 1.0) * mag);
            // Near a rounding boundary: (k + 1/2) 10^-12, give or take an ulp.
            let k = (rng.range(0.0, 1e6)).floor();
            let b = (k + 0.5) * 1e-12;
            for v in [b, b.next_up(), b.next_down()] {
                check(v);
                check(-v);
            }
        }
    }
}

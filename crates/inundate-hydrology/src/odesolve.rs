//! EPA SWMM 5.2.4's ODE solver (`odesolve.c`, public domain, after Press et al.'s Cash–Karp
//! Runge–Kutta driver), ported exactly: [`integrate`] for one equation (the subarea depth of
//! `subcatch.c`) and [`integrate_n`] for a system (the two groundwater zones of `gwater.c`).

const MAXSTP: usize = 10_000;
const TINY: f64 = 1.0e-30;
const SAFETY: f64 = 0.9;
const PGROW: f64 = -0.2;
const PSHRNK: f64 = -0.25;
const ERRCON: f64 = 1.89e-4;

/// One Cash–Karp step from `x` over `h`: the new value and the error estimate.
fn rkck(y: f64, dydx: f64, x: f64, h: f64, derivs: &impl Fn(f64, f64) -> f64) -> (f64, f64) {
    let (a2, a3, a4, a5, a6) = (0.2, 0.3, 0.6, 1.0, 0.875);
    let (b21, b31, b32, b41, b42, b43) = (0.2, 3.0 / 40.0, 9.0 / 40.0, 0.3, -0.9, 1.2);
    let (b51, b52, b53, b54) = (-11.0 / 54.0, 2.5, -70.0 / 27.0, 35.0 / 27.0);
    let (b61, b62, b63, b64, b65) = (
        1631.0 / 55296.0,
        175.0 / 512.0,
        575.0 / 13824.0,
        44275.0 / 110_592.0,
        253.0 / 4096.0,
    );
    let (c1, c3, c4, c6) = (37.0 / 378.0, 250.0 / 621.0, 125.0 / 594.0, 512.0 / 1771.0);
    let dc5 = -277.0 / 14336.0;
    let (dc1, dc3, dc4, dc6) = (
        c1 - 2825.0 / 27648.0,
        c3 - 18575.0 / 48384.0,
        c4 - 13525.0 / 55296.0,
        c6 - 0.25,
    );
    let ak2 = derivs(x + a2 * h, y + b21 * h * dydx);
    let ak3 = derivs(x + a3 * h, y + h * (b31 * dydx + b32 * ak2));
    let ak4 = derivs(x + a4 * h, y + h * (b41 * dydx + b42 * ak2 + b43 * ak3));
    let ak5 = derivs(
        x + a5 * h,
        y + h * (b51 * dydx + b52 * ak2 + b53 * ak3 + b54 * ak4),
    );
    let ak6 = derivs(
        x + a6 * h,
        y + h * (b61 * dydx + b62 * ak2 + b63 * ak3 + b64 * ak4 + b65 * ak5),
    );
    let ytemp = y + h * (c1 * dydx + c3 * ak3 + c4 * ak4 + c6 * ak6);
    let yerr = h * (dc1 * dydx + dc3 * ak3 + dc4 * ak4 + dc5 * ak5 + dc6 * ak6);
    (ytemp, yerr)
}

/// `odesolve_integrate` for one equation: integrates `y` from `x1` to `x2` to accuracy `eps`
/// from a first step `h1`. Returns EPA SWMM's code: 0 on success. On failure `y` is left as
/// it was, as in EPA SWMM.
pub fn integrate(
    y: &mut f64,
    x1: f64,
    x2: f64,
    eps: f64,
    h1: f64,
    derivs: impl Fn(f64, f64) -> f64,
) -> i32 {
    let mut x = x1;
    let mut h = h1;
    let mut yy = *y;
    for _ in 1..=MAXSTP {
        let dydx = derivs(x, yy);
        let yscal = yy.abs() + (dydx * h).abs() + TINY;
        if (x + h - x2) * (x + h - x1) > 0.0 {
            h = x2 - x;
        }
        // rkqs
        let xold = x;
        let mut hh = h;
        let hnext;
        loop {
            let (ytemp, yerr) = rkck(yy, dydx, xold, hh, &derivs);
            let errmax = (yerr / yscal).abs().max(0.0) / eps;
            if errmax > 1.0 {
                let htemp = SAFETY * hh * errmax.powf(PSHRNK);
                hh = if hh >= 0.0 {
                    if htemp > 0.1 * hh { htemp } else { 0.1 * hh }
                } else if htemp < 0.1 * hh {
                    htemp
                } else {
                    0.1 * hh
                };
                if xold + hh == xold {
                    // rkqs fails; odesolve_integrate stops with code 3.
                    return 3;
                }
                continue;
            }
            hnext = if errmax > ERRCON {
                SAFETY * hh * errmax.powf(PGROW)
            } else {
                5.0 * hh
            };
            x += hh;
            yy = ytemp;
            break;
        }
        if (x - x2) * (x2 - x1) >= 0.0 {
            *y = yy;
            return 0;
        }
        if hnext.abs() <= 0.0 {
            return 2;
        }
        h = hnext;
    }
    3
}

/// `rkck` for `N` equations, as `odesolve.c` loops over them.
fn rkck_n<const N: usize>(
    y: &[f64; N],
    dydx: &[f64; N],
    x: f64,
    h: f64,
    derivs: &mut impl FnMut(f64, &[f64; N]) -> [f64; N],
) -> ([f64; N], [f64; N]) {
    let (a2, a3, a4, a5, a6) = (0.2, 0.3, 0.6, 1.0, 0.875);
    let (b21, b31, b32, b41, b42, b43) = (0.2, 3.0 / 40.0, 9.0 / 40.0, 0.3, -0.9, 1.2);
    let (b51, b52, b53, b54) = (-11.0 / 54.0, 2.5, -70.0 / 27.0, 35.0 / 27.0);
    let (b61, b62, b63, b64, b65) = (
        1631.0 / 55296.0,
        175.0 / 512.0,
        575.0 / 13824.0,
        44275.0 / 110_592.0,
        253.0 / 4096.0,
    );
    let (c1, c3, c4, c6) = (37.0 / 378.0, 250.0 / 621.0, 125.0 / 594.0, 512.0 / 1771.0);
    let dc5 = -277.0 / 14336.0;
    let (dc1, dc3, dc4, dc6) = (
        c1 - 2825.0 / 27648.0,
        c3 - 18575.0 / 48384.0,
        c4 - 13525.0 / 55296.0,
        c6 - 0.25,
    );
    let mut t = [0.0; N];
    for i in 0..N {
        t[i] = y[i] + b21 * h * dydx[i];
    }
    let ak2 = derivs(x + a2 * h, &t);
    for i in 0..N {
        t[i] = y[i] + h * (b31 * dydx[i] + b32 * ak2[i]);
    }
    let ak3 = derivs(x + a3 * h, &t);
    for i in 0..N {
        t[i] = y[i] + h * (b41 * dydx[i] + b42 * ak2[i] + b43 * ak3[i]);
    }
    let ak4 = derivs(x + a4 * h, &t);
    for i in 0..N {
        t[i] = y[i] + h * (b51 * dydx[i] + b52 * ak2[i] + b53 * ak3[i] + b54 * ak4[i]);
    }
    let ak5 = derivs(x + a5 * h, &t);
    for i in 0..N {
        t[i] =
            y[i] + h * (b61 * dydx[i] + b62 * ak2[i] + b63 * ak3[i] + b64 * ak4[i] + b65 * ak5[i]);
    }
    let ak6 = derivs(x + a6 * h, &t);
    let mut ytemp = [0.0; N];
    let mut yerr = [0.0; N];
    for i in 0..N {
        ytemp[i] = y[i] + h * (c1 * dydx[i] + c3 * ak3[i] + c4 * ak4[i] + c6 * ak6[i]);
    }
    for i in 0..N {
        yerr[i] = h * (dc1 * dydx[i] + dc3 * ak3[i] + dc4 * ak4[i] + dc5 * ak5[i] + dc6 * ak6[i]);
    }
    (ytemp, yerr)
}

/// `odesolve_integrate` for `N` equations: integrates `y` from `x1` to `x2` to accuracy `eps`
/// from a first step `h1`. Returns EPA SWMM's code: 0 on success. On failure `y` is left as
/// it was, as in EPA SWMM.
pub fn integrate_n<const N: usize>(
    y: &mut [f64; N],
    x1: f64,
    x2: f64,
    eps: f64,
    h1: f64,
    mut derivs: impl FnMut(f64, &[f64; N]) -> [f64; N],
) -> i32 {
    let mut x = x1;
    let mut h = h1;
    let mut yy = *y;
    for _ in 1..=MAXSTP {
        let dydx = derivs(x, &yy);
        let mut yscal = [0.0; N];
        for i in 0..N {
            yscal[i] = yy[i].abs() + (dydx[i] * h).abs() + TINY;
        }
        if (x + h - x2) * (x + h - x1) > 0.0 {
            h = x2 - x;
        }
        // rkqs
        let xold = x;
        let mut hh = h;
        let hnext;
        loop {
            let (ytemp, yerr) = rkck_n(&yy, &dydx, xold, hh, &mut derivs);
            let mut errmax = 0.0;
            for i in 0..N {
                let err = (yerr[i] / yscal[i]).abs();
                if err > errmax {
                    errmax = err;
                }
            }
            errmax /= eps;
            if errmax > 1.0 {
                let htemp = SAFETY * hh * errmax.powf(PSHRNK);
                hh = if hh >= 0.0 {
                    if htemp > 0.1 * hh { htemp } else { 0.1 * hh }
                } else if htemp < 0.1 * hh {
                    htemp
                } else {
                    0.1 * hh
                };
                if xold + hh == xold {
                    return 3;
                }
                continue;
            }
            hnext = if errmax > ERRCON {
                SAFETY * hh * errmax.powf(PGROW)
            } else {
                5.0 * hh
            };
            x += hh;
            yy = ytemp;
            break;
        }
        if (x - x2) * (x2 - x1) >= 0.0 {
            *y = yy;
            return 0;
        }
        if hnext.abs() <= 0.0 {
            return 2;
        }
        h = hnext;
    }
    3
}

#[cfg(test)]
mod tests {
    #[test]
    fn integrates_exponential_decay() {
        let mut y = 1.0;
        assert_eq!(super::integrate(&mut y, 0.0, 1.0, 1e-8, 1.0, |_, y| -y), 0);
        assert!((y - (-1.0_f64).exp()).abs() < 1e-7);
    }
}

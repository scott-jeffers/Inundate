//! The first pass of Inundate's explicit-outflow limiter (spec 4.2; `step.rs`, `solve_links`),
//! cut out on flat arrays so that the same kernel can be written in Rattle and timed beside it.
//!
//! `from[j]`, `to[j]` are volume indices, or `nv` for a fixed-head boundary. `e[j]` is link
//! `j`'s explicit flux for the step (volume, positive from `from` to `to`). `avail[i]` is the
//! water volume `i` may send away, `max(0, V_i^n + Δt P_i)`.

/// Each volume's explicit outflow: the positive fluxes leaving it.
pub fn outflows(nv: usize, from: &[usize], to: &[usize], e: &[f64], out: &mut Vec<f64>) {
    out.clear();
    out.resize(nv, 0.0);
    for j in 0..e.len() {
        let x = e[j];
        if x > 0.0 && from[j] < nv {
            out[from[j]] += x;
        } else if x < 0.0 && to[j] < nv {
            out[to[j]] -= x;
        }
    }
}

/// Each volume's factor: 1, or `avail / out` where it would send away more than it has.
pub fn factors(avail: &[f64], out: &[f64], factor: &mut Vec<f64>) {
    factor.clear();
    for i in 0..out.len() {
        let a = avail[i];
        factor.push(if out[i] > a { a / out[i] } else { 1.0 });
    }
}

/// Scales each link's flux by the factor of the volume it leaves; returns the links scaled.
pub fn scale(nv: usize, from: &[usize], to: &[usize], factor: &[f64], e: &mut [f64]) -> usize {
    let mut limited = 0;
    for j in 0..e.len() {
        let x = e[j];
        let f = if x > 0.0 && from[j] < nv {
            factor[from[j]]
        } else if x < 0.0 && to[j] < nv {
            factor[to[j]]
        } else {
            1.0
        };
        if f < 1.0 {
            e[j] = x * f;
            limited += 1;
        }
    }
    limited
}

/// The same three steps shaped as the Rattle port is (`../rattle/src/lib.rt`): each returns a
/// new `Vec`, and loops index with `while`. Timed beside it for a like-for-like comparison.
pub mod same_shape {
    /// As `outflows`, returning a new vector.
    pub fn outflows(nv: usize, from: &[usize], to: &[usize], e: &[f64]) -> Vec<f64> {
        let mut out = Vec::new();
        let mut i = 0;
        while i < nv {
            out.push(0.0);
            i += 1;
        }
        let mut j = 0;
        while j < e.len() {
            let x = e[j];
            if x > 0.0 {
                let a = from[j];
                if a < nv {
                    out[a] += x;
                }
            } else if x < 0.0 {
                let b = to[j];
                if b < nv {
                    out[b] -= x;
                }
            }
            j += 1;
        }
        out
    }

    /// As `factors`, returning a new vector.
    pub fn factors(avail: &[f64], out: &[f64]) -> Vec<f64> {
        let mut factor = Vec::new();
        let mut i = 0;
        while i < out.len() {
            let o = out[i];
            let a = avail[i];
            if o > a {
                factor.push(a / o);
            } else {
                factor.push(1.0);
            }
            i += 1;
        }
        factor
    }

    /// As `scale`, returning the scaled fluxes.
    pub fn scale(nv: usize, from: &[usize], to: &[usize], factor: &[f64], e: &[f64]) -> Vec<f64> {
        let mut scaled = Vec::new();
        let mut j = 0;
        while j < e.len() {
            let x = e[j];
            let mut f = 1.0;
            if x > 0.0 {
                let a = from[j];
                if a < nv {
                    f = factor[a];
                }
            } else if x < 0.0 {
                let b = to[j];
                if b < nv {
                    f = factor[b];
                }
            }
            if f < 1.0 {
                scaled.push(x * f);
            } else {
                scaled.push(x);
            }
            j += 1;
        }
        scaled
    }
}

//! The `θ`-method in time (spec 4.1) on Thacker's planar bowl (A2A-001's case), on one grid.
//!
//! 1. Time refinement over one period: constant steps `Δt = T / N` for several `θ`, with the
//!    L1 depth error against the exact solution and against the same `θ`'s finest-step run
//!    (the time error alone).
//! 2. Numerical damping: the error after ten periods at fixed steps, up to wave Courant
//!    numbers well above 1.
//!
//! The motion is periodic, so after whole periods the exact state is the initial one.
//!
//! ```text
//! cargo run --release -p inundate-mesh --example theta_time_refinement -- [dx] [--local-inertial]
//! ```

use inundate_hydraulics::step::{Momentum, State, StepOptions, step};
use inundate_mesh::{Grid, build};

fn main() {
    let dx: f64 = std::env::args()
        .nth(1)
        .filter(|a| !a.starts_with("--"))
        .map_or(0.05, |a| a.parse().expect("dx"));
    let momentum = if std::env::args().any(|a| a == "--local-inertial") {
        Momentum::LocalInertial
    } else {
        Momentum::Full
    };
    let (h0, l, eta, g): (f64, f64, f64, f64) = (0.1, 1.0, 0.05, 9.81);
    let omega = (2.0 * g * h0).sqrt() / l;
    let period = 2.0 * std::f64::consts::PI / omega;
    let zb = |x: f64, y: f64| h0 * ((x * x + y * y) / (l * l) - 1.0);
    let zs0 = |x: f64| (eta * h0 / (l * l)) * (2.0 * x - eta);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let nx = (2.2_f64 / dx).round() as usize;
    let grid = Grid {
        x0: -1.1,
        y0: -1.1,
        dx,
        nx,
        ny: nx,
        sub: 4,
    };
    let net = build(&grid, zb, 0.0);
    let centre = |c: usize| grid.centre(c % nx, c / nx);
    // Depths after `n` steps of `t_end / n`, or `None` if a step is refused.
    let run = |theta: f64, n: usize, t_end: f64| -> Option<Vec<f64>> {
        let mut s = State {
            eta: (0..grid.cells()).map(|c| zs0(centre(c).0)).collect(),
            q: vec![0.0; net.links()],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        let opts = StepOptions {
            g,
            theta,
            // Below the supported 0.7, for the measurement only (spec 4.1).
            experimental_theta: theta < 0.7,
            momentum,
            ..StepOptions::default()
        };
        let src = vec![0.0; grid.cells()];
        #[allow(clippy::cast_precision_loss)]
        let dt = t_end / n as f64;
        for _ in 0..n {
            if let Err(e) = step(&net, &mut s, &src, dt, &opts) {
                if std::env::var_os("THETA_VERBOSE").is_some() {
                    eprintln!("theta {theta}, n {n}: {e}");
                }
                return None;
            }
        }
        Some(
            (0..grid.cells())
                .map(|c| {
                    let (x, y) = centre(c);
                    (s.eta[c] - zb(x, y)).max(0.0)
                })
                .collect(),
        )
    };
    // L1 over the cells wet in the exact (initial) state.
    let wet: Vec<usize> = (0..grid.cells())
        .filter(|&c| {
            let (x, y) = centre(c);
            zs0(x) > zb(x, y)
        })
        .collect();
    let exact_h = |c: usize| {
        let (x, y) = centre(c);
        (zs0(x) - zb(x, y)).max(0.0)
    };
    let l1 = |a: &[f64], b: &dyn Fn(usize) -> f64| {
        #[allow(clippy::cast_precision_loss)]
        let m = wet.len() as f64;
        wet.iter().map(|&c| (a[c] - b(c)).abs()).sum::<f64>() / m
    };
    let thetas = [1.0, 0.85, 0.7, 0.6, 0.55];
    println!(
        "dx {dx}, {nx} x {nx} cells, {momentum:?}, period {period:.4} s; L1 depth error over the wet cells"
    );
    println!("1. One period. theta, N, error vs exact (m), vs N = 3200 (m), observed time order");
    for theta in thetas {
        let Some(reference) = run(theta, 3200, period) else {
            println!("{theta}, 3200, refused");
            continue;
        };
        let mut last: Option<(usize, f64)> = None;
        for n in [5, 10, 25, 50, 100, 200, 400, 800] {
            if let Some(h) = run(theta, n, period) {
                let e_t = l1(&h, &|c| reference[c]);
                #[allow(clippy::cast_precision_loss)]
                let order = last.map_or(String::new(), |(m, p)| {
                    format!("{:.2}", (p / e_t).ln() / (n as f64 / m as f64).ln())
                });
                println!("{theta}, {n}, {:.4e}, {e_t:.4e}, {order}", l1(&h, &exact_h));
                last = Some((n, e_t));
            } else {
                println!("{theta}, {n}, refused");
                last = None;
            }
        }
    }
    println!("2. Ten periods. theta, steps per period, wave Courant, error vs exact (m)");
    let c0 = (g * h0).sqrt();
    for theta in thetas {
        for n_per in [400, 100, 25, 10, 5] {
            #[allow(clippy::cast_precision_loss)]
            let courant = c0 * period / n_per as f64 / dx;
            let e = run(theta, 10 * n_per, 10.0 * period).map_or_else(
                || "refused".to_string(),
                |h| format!("{:.4e}", l1(&h, &exact_h)),
            );
            println!("{theta}, {n_per}, {courant:.2}, {e}");
        }
    }
}

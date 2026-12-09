//! A radial dam break on a flat, frictionless, wet bed (spec 4.3, cross terms): measures
//! how isotropic the 2D scheme is, by comparing the depth along a grid axis with the depth
//! along the diagonal at the same radius.
//!
//! ```text
//! cargo run --release -p inundate-mesh --example radial_dambreak -- [cells] [--damped-advection]
//! ```

use inundate_hydraulics::step::{FaceAdvection, State, StepOptions, stable_dt, step};
use inundate_mesh::{Grid, build};

fn main() {
    let n: usize = std::env::args()
        .nth(1)
        .map_or(101, |a| a.parse().expect("cells"));
    let sd = !std::env::args().any(|a| a == "--damped-advection");
    let (len, r0, h1, h0, t_end) = (100.0, 20.0, 1.0, 0.1, 4.0);
    #[allow(clippy::cast_precision_loss)]
    let dx = len / n as f64;
    let grid = Grid {
        x0: 0.0,
        y0: 0.0,
        dx,
        nx: n,
        ny: n,
        sub: 1,
    };
    let net = build(&grid, |_, _| 0.0, 0.0);
    let c = 0.5 * len;
    let centre = |i: usize| (i as f64 + 0.5) * dx - c;
    let mut eta = vec![h0; grid.cells()];
    for j in 0..n {
        for i in 0..n {
            if centre(i).hypot(centre(j)) <= r0 {
                eta[grid.cell(i, j)] = h1;
            }
        }
    }
    let opts = StepOptions {
        face_advection: if sd {
            FaceAdvection::StellingDuinmeijer
        } else {
            FaceAdvection::Damped
        },
        wave_courant: Some(0.5),
        ..StepOptions::default()
    };
    let mut s = State {
        eta,
        q: vec![0.0; net.links()],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    let src = vec![0.0; grid.cells()];
    let mut t = 0.0;
    while t < t_end - 1e-12 {
        let dt = stable_dt(&net, &s, &opts, 0.9).min(t_end - t);
        step(&net, &mut s, &src, dt, &opts).expect("step");
        t += dt;
    }
    // Depth at radius r along the axis (+x) and along the diagonal, bilinear in the cells.
    let at = |x: f64, y: f64| {
        let (fx, fy) = ((x + c) / dx - 0.5, (y + c) / dx - 0.5);
        let (i, j) = (fx.floor() as usize, fy.floor() as usize);
        let (a, b) = (fx - i as f64, fy - j as f64);
        let e = |i: usize, j: usize| s.eta[grid.cell(i, j)];
        (1.0 - a) * (1.0 - b) * e(i, j)
            + a * (1.0 - b) * e(i + 1, j)
            + (1.0 - a) * b * e(i, j + 1)
            + a * b * e(i + 1, j + 1)
    };
    let (mut worst, mut sum, mut count) = (0.0_f64, 0.0, 0);
    let mut r = 0.0;
    while r <= 40.0 {
        let d = (at(r, 0.0) - at(r / 2f64.sqrt(), r / 2f64.sqrt())).abs();
        worst = worst.max(d);
        sum += d;
        count += 1;
        r += 0.25;
    }
    println!(
        "cells {n} dx {dx} scheme {} t {t_end}: axis-diagonal depth difference max {worst:.4e} m, mean {:.4e} m",
        if sd { "S-D" } else { "damped" },
        sum / f64::from(count)
    );
}

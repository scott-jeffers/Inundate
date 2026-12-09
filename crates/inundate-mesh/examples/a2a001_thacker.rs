//! Benchmark1D2D A2A-001 (Thacker's parabolic bowl): runs the four grids of the case and
//! writes results in Benchmark1D2D's contract, one CSV per grid.
//!
//! ```text
//! cargo run --release -p inundate-mesh --example a2a001_thacker -- <out_dir>
//! ```
//!
//! The bed is the case's analytic paraboloid, sampled on 4 × 4 subgrid pixels per cell. The
//! start is the case's tilted plane at rest. Full momentum, no friction, 1 s, steps of
//! dx / 10 s or less at advective Courant number 0.9 or less.

use inundate_hydraulics::step::{FaceAdvection, State, StepOptions, stable_dt, step};
use inundate_mesh::{Grid, build};
use std::fmt::Write as _;

fn main() {
    let out = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "target/a2a001".into());
    std::fs::create_dir_all(&out).expect("output directory");
    let (h0, l, eta, g): (f64, f64, f64, f64) = (0.1, 1.0, 0.05, 9.81);
    let omega = (2.0 * g * h0).sqrt() / l;
    let zb = |x: f64, y: f64| h0 * ((x * x + y * y) / (l * l) - 1.0);
    let zs0 = |x: f64| (eta * h0 / (l * l)) * (2.0 * x - eta);
    let _ = omega;
    for (dx, tag) in [
        (0.1, "0.1"),
        (0.05, "0.05"),
        (0.025, "0.025"),
        (0.0125, "0.0125"),
    ] {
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
        let mut eta_c = vec![0.0; grid.cells()];
        for j in 0..nx {
            for i in 0..nx {
                eta_c[grid.cell(i, j)] = zs0(grid.centre(i, j).0);
            }
        }
        let mut s = State {
            eta: eta_c,
            q: vec![0.0; net.links()],
            face_area: Vec::new(),
            conduit_area: Vec::new(),
        };
        // After the output directory: `--damped-advection` selects the damped face advection,
        // `--theta T` the implicitness (spec 4.1).
        let args: Vec<String> = std::env::args().skip(2).collect();
        let damped = args.iter().any(|a| a == "--damped-advection");
        let theta = args
            .iter()
            .position(|a| a == "--theta")
            .map_or(1.0, |i| args[i + 1].parse().expect("--theta T"));
        let opts = StepOptions {
            g,
            theta,
            face_advection: if damped {
                FaceAdvection::Damped
            } else {
                FaceAdvection::StellingDuinmeijer
            },
            ..StepOptions::default()
        };
        let src = vec![0.0; grid.cells()];
        let v0: f64 = net
            .volumes
            .iter()
            .zip(&s.eta)
            .map(|(f, x)| f.volume(*x))
            .sum();
        let (mut t, mut steps) = (0.0_f64, 0);
        while t < 1.0 - 1e-12 {
            let d = (dx / 10.0)
                .min(1.0 - t)
                .min(stable_dt(&net, &s, &opts, 0.9));
            step(&net, &mut s, &src, d, &opts).expect("step");
            t += d;
            steps += 1;
        }
        let v1: f64 = net
            .volumes
            .iter()
            .zip(&s.eta)
            .map(|(f, x)| f.volume(*x))
            .sum();
        // Cell-centre velocity: the mean of the face velocities on each axis (walls are zero).
        let nf0 = net.conduits.len() + net.structures.len();
        let mut u = vec![(0.0, 0, 0.0, 0); grid.cells()];
        for (k, f) in net.faces.iter().enumerate() {
            let lev = |e| match e {
                inundate_hydraulics::step::End::Volume(i) => s.eta[i],
                inundate_hydraulics::step::End::Head(h) => h,
            };
            let a = f.section.volume(lev(f.from).max(lev(f.to)));
            let vel = if a > 0.0 { s.q[nf0 + k] / a } else { 0.0 };
            let x_face = k < (nx - 1) * nx;
            for e in [f.from, f.to] {
                if let inundate_hydraulics::step::End::Volume(c) = e {
                    if x_face {
                        u[c].0 += vel;
                        u[c].1 += 1;
                    } else {
                        u[c].2 += vel;
                        u[c].3 += 1;
                    }
                }
            }
        }
        let mut csv = String::from("t,x,y,h,u,v,p,z\n");
        for j in 0..nx {
            for i in 0..nx {
                let (x, y) = grid.centre(i, j);
                let c = grid.cell(i, j);
                let h = (s.eta[c] - zb(x, y)).max(0.0);
                let (us, un, vs, vn) = u[c];
                #[allow(clippy::cast_precision_loss)]
                let (uc, vc) = if h > 0.0 {
                    (
                        us / f64::from(un.max(1) as u32),
                        vs / f64::from(vn.max(1) as u32),
                    )
                } else {
                    (0.0, 0.0)
                };
                let _ = writeln!(
                    csv,
                    "{t:.12},{x:.10},{y:.10},{h:.12},{uc:.12},{vc:.12},0,{:.12}",
                    zb(x, y)
                );
            }
        }
        let path = format!("{out}/A2A-001_dx{tag}.csv");
        std::fs::write(&path, csv).expect("write");
        eprintln!(
            "dx {dx}: {} cells, {steps} steps, volume change {:.2e} of {v0:.6} m³ -> {path}",
            nx * nx,
            (v1 - v0) / v0
        );
    }
}

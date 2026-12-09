//! Stelling–Duinmeijer face advection (spec 4.3): properties that hold by construction.

use inundate_hydraulics::step::{FaceAdvection, State, StepOptions, stable_dt, step};
use inundate_mesh::{Grid, build};

fn opts() -> StepOptions {
    StepOptions {
        face_advection: FaceAdvection::StellingDuinmeijer,
        ..StepOptions::default()
    }
}

/// A lake at rest over a bumpy subgrid bed, with an island that breaks the surface, stays at
/// rest: no velocity, no level change (well-balanced).
#[test]
fn lake_at_rest_over_an_island() {
    let grid = Grid {
        x0: 0.0,
        y0: 0.0,
        dx: 1.0,
        nx: 12,
        ny: 9,
        sub: 4,
    };
    let bed = |x: f64, y: f64| {
        let island = 1.2 - 0.3 * ((x - 6.0).powi(2) + (y - 4.5).powi(2));
        island.max(0.2 * (1.3 * x).sin() * (0.7 * y).cos())
    };
    let net = build(&grid, bed, 0.03);
    let mut s = State {
        eta: vec![0.5; grid.cells()],
        q: vec![0.0; net.links()],
        face_area: Vec::new(),
    };
    let src = vec![0.0; grid.cells()];
    for _ in 0..50 {
        step(&net, &mut s, &src, 0.5, &opts()).expect("step");
    }
    let qmax = s.q.iter().fold(0.0_f64, |m, q| m.max(q.abs()));
    let dmax = s.eta.iter().fold(0.0_f64, |m, e| m.max((e - 0.5).abs()));
    assert!(qmax < 1e-12, "max |Q| = {qmax}");
    assert!(dmax < 1e-12, "max level change = {dmax}");
    assert_eq!(s.face_area.len(), net.faces.len());
}

/// A dam break on a flat, frictionless bed conserves mass exactly and keeps every depth
/// non-negative under the per-cell Courant limit, with advection active at every Froude
/// number.
#[test]
fn dam_break_stays_positive_and_conserves_mass() {
    let grid = Grid {
        x0: 0.0,
        y0: 0.0,
        dx: 1.0,
        nx: 40,
        ny: 6,
        sub: 1,
    };
    let net = build(&grid, |_, _| 0.0, 0.0);
    let eta: Vec<f64> = (0..grid.cells())
        .map(|c| if c % grid.nx < 12 { 1.0 } else { 0.0 })
        .collect();
    let mut s = State {
        eta,
        q: vec![0.0; net.links()],
        face_area: Vec::new(),
    };
    let src = vec![0.0; grid.cells()];
    let vol = |s: &State| -> f64 {
        net.volumes
            .iter()
            .zip(&s.eta)
            .map(|(f, e)| f.volume(*e))
            .sum()
    };
    let v0 = vol(&s);
    let mut t = 0.0;
    while t < 6.0 {
        let dt = stable_dt(&net, &s, &opts(), 0.9).min(0.5);
        step(&net, &mut s, &src, dt, &opts()).expect("step");
        t += dt;
    }
    assert!((vol(&s) - v0).abs() < 1e-9 * v0);
    assert!(
        s.eta.iter().all(|e| *e >= -1e-12),
        "a level fell below the bed"
    );
    // The front has left the reservoir: water beyond x = 20 m.
    assert!(s.eta[grid.cell(25, 3)] > 1e-3);
}

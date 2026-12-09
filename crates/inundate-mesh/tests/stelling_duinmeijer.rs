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
        conduit_area: Vec::new(),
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
        conduit_area: Vec::new(),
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

/// A radial dam break centred on a square grid keeps the grid's symmetries: reflection in x,
/// in y, and across the diagonal. The flow has velocity along both axes that varies across
/// each face, so the cross terms are active; a wrong neighbour or sign breaks a symmetry.
#[test]
fn radial_dam_break_keeps_the_grids_symmetries() {
    let n = 21;
    let grid = Grid {
        x0: 0.0,
        y0: 0.0,
        dx: 1.0,
        nx: n,
        ny: n,
        sub: 1,
    };
    let net = build(&grid, |_, _| 0.0, 0.0);
    let c = (n as f64 - 1.0) / 2.0;
    let mut eta = vec![0.0; grid.cells()];
    for j in 0..n {
        for i in 0..n {
            let r2 = (i as f64 - c).powi(2) + (j as f64 - c).powi(2);
            eta[grid.cell(i, j)] = if r2 <= 16.0 { 1.0 } else { 0.2 };
        }
    }
    let mut s = State {
        eta,
        q: vec![0.0; net.links()],
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    let src = vec![0.0; grid.cells()];
    for _ in 0..40 {
        let dt = stable_dt(&net, &s, &opts(), 0.5).min(0.1);
        step(&net, &mut s, &src, dt, &opts()).expect("step");
    }
    let mut worst = 0.0_f64;
    for j in 0..n {
        for i in 0..n {
            let e = s.eta[grid.cell(i, j)];
            for (a, b) in [(n - 1 - i, j), (i, n - 1 - j), (j, i)] {
                worst = worst.max((e - s.eta[grid.cell(a, b)]).abs());
            }
        }
    }
    let moved = s
        .eta
        .iter()
        .fold(0.0_f64, |m, &e| m.max((e - 0.2).abs().min((e - 1.0).abs())));
    assert!(moved > 0.05, "the wave has not moved: {moved}");
    assert!(worst < 1e-9, "asymmetry {worst}");
}

/// The cross term on its own: on a flat, frictionless bed at uniform depth, x-velocities
/// `u = a y` carried by a uniform northward velocity `v` change at `−v ∂u/∂y = −v a` in the
/// interior (spec 4.3): the normal term vanishes (`u` does not vary along x) and so does the
/// divergence. Upwind differencing is exact for a linear profile.
#[test]
fn cross_term_carries_shear_across_the_flow() {
    for v in [0.1, -0.1] {
        shear(v);
    }
}

fn shear(v: f64) {
    let n = 31;
    let grid = Grid {
        x0: 0.0,
        y0: 0.0,
        dx: 1.0,
        nx: n,
        ny: n,
        sub: 1,
    };
    let net = build(&grid, |_, _| 0.0, 0.0);
    let (h, a) = (1.0, 0.01);
    let nf0 = net.conduits.len() + net.structures.len();
    let nxf = (n - 1) * n;
    let mut q = vec![0.0; net.links()];
    for (k, f) in net.faces.iter().enumerate() {
        let area = f.section.volume(h);
        q[nf0 + k] = if k < nxf {
            let j = k / (n - 1);
            a * j as f64 * area
        } else {
            v * area
        };
    }
    let mut s = State {
        eta: vec![h; grid.cells()],
        q,
        face_area: Vec::new(),
        conduit_area: Vec::new(),
    };
    let u0 = |s: &State, i: usize, j: usize| {
        let k = j * (n - 1) + i;
        s.q[nf0 + k] / net.faces[k].section.volume(h)
    };
    let before = u0(&s, n / 2, n / 2);
    let dt = 1e-3;
    step(&net, &mut s, &vec![0.0; grid.cells()], dt, &opts()).expect("step");
    // The level moves by O(dt) at the walls only; at the centre the change is the cross term.
    let k = (n / 2) * (n - 1) + n / 2;
    // Q^{n+1} = A^n u^{n+1}, A^n the area the state keeps.
    let after = s.q[nf0 + k] / s.face_area[k];
    let rate = (after - before) / dt;
    assert!(
        (rate + v * a).abs() < 1e-3 * (v * a).abs(),
        "v = {v}: du/dt = {rate}, expected {}",
        -v * a
    );
}

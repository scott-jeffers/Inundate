//! The advective time-step limit of 2D faces is per cell (spec 4.4): the sum over a cell's
//! outflowing faces, not each face on its own.

use inundate_hydraulics::step::{End, State, StepOptions, stable_dt, step};
use inundate_mesh::{Grid, build};

/// A flat 3 × 3 grid at rest 0.5 m deep, except that the centre cell sends `u` out through
/// each of its four faces.
fn spreading(u: f64) -> (inundate_hydraulics::step::Network, State, usize) {
    let grid = Grid {
        x0: 0.0,
        y0: 0.0,
        dx: 1.0,
        nx: 3,
        ny: 3,
        sub: 2,
    };
    let net = build(&grid, |_, _| 0.0, 0.0);
    let centre = grid.cell(1, 1);
    let eta = vec![0.5; grid.cells()];
    let mut q = vec![0.0; net.links()];
    let nf0 = net.conduits.len() + net.structures.len();
    for (k, f) in net.faces.iter().enumerate() {
        let area = f.section.volume(0.5);
        if f.from == End::Volume(centre) {
            q[nf0 + k] = u * area;
        } else if f.to == End::Volume(centre) {
            q[nf0 + k] = -u * area;
        }
    }
    (
        net,
        State {
            eta,
            q,
            face_area: Vec::new(),
        },
        centre,
    )
}

#[test]
fn limit_sums_a_cells_outflowing_faces() {
    let u = 0.2; // Froude 0.09: advection is active on every face
    let (net, s, _) = spreading(u);
    let opts = StepOptions::default();
    let dt = stable_dt(&net, &s, &opts, 0.9);
    // Four outflows of u / dx each: 0.9 / (4 × 0.2) = 1.125 s, not the per-face 4.5 s.
    assert!((dt - 0.9 / (4.0 * u)).abs() < 1e-12, "dt = {dt}");
}

#[test]
fn step_refuses_a_summed_courant_number_above_one() {
    let u = 0.2;
    let (net, s, _) = spreading(u);
    let opts = StepOptions::default();
    let src = vec![0.0; net.volumes.len()];
    let limit = 1.0 / (4.0 * u);
    let mut ok = s.clone();
    let report = step(&net, &mut ok, &src, 0.99 * limit, &opts).expect("under the limit");
    assert!(
        (report.max_courant - 0.99).abs() < 1e-9,
        "{}",
        report.max_courant
    );
    let mut over = s;
    assert!(step(&net, &mut over, &src, 1.01 * limit, &opts).is_err());
}

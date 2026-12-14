//! The small coupled 1D/2D models (`decks/small1d2d`, made by `scripts/small1d2d/make_models.py`
//! with MeshKit and converted by `scripts/openswmm2d.py`): a street on a sloped plane, five
//! manholes and a pipe run, an inflow hydrograph at the top manhole and a 20-minute storm on the
//! surface. They run in seconds, against OpenSWMM 6 in seconds too, so they are the speed tests
//! for the coupled engine (`docs/results/small1d2d.md`). This test runs the smallest, the one
//! of 722 cells, through the whole hour.

use std::path::Path;

use inundate_hydraulics::step::StepOptions;
use inundate_io::coupled::{parse_coupling_in, simulate_coupled};

#[test]
fn plane_h20_runs_and_balances() {
    let dir =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/decks/small1d2d/plane_h20/inundate");
    let text = std::fs::read_to_string(dir.join("coupling.json")).expect("reads");
    let mut cm = parse_coupling_in(&text, &dir).expect("parses");
    let mut state = cm.initial_state();
    let mut opts = StepOptions::default();
    opts.newton.threads = 1;
    let (_, sum) = simulate_coupled(&mut cm, &mut state, 10.0, 0.9, &opts).expect("runs");
    // In: 1,600 m³ of rain (20 mm on 8 ha) and 810 m³ of inflow at M1 (a 0.6 m³/s triangle
    // over 45 min), as OpenSWMM's report has them.
    assert!((sum.inflow - 2410.0).abs() < 1e-6, "{sum:?}");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    let (network, surface) = cm.stored(&state);
    let balance = sum.inflow - sum.outflow - network - surface;
    assert!(balance.abs() < 1e-6, "in - out - stored = {balance}");
    // Most of it has left by the end of the hour.
    assert!(sum.outflow > 0.9 * sum.inflow, "{sum:?}");
}

//! The small coupled 1D/2D models (`decks/small1d2d`, made by `scripts/small1d2d/make_models.py`
//! with MeshKit and converted by `scripts/openswmm2d.py`): a street on a sloped plane, five
//! manholes and a pipe run, an inflow hydrograph at the top manhole and a 20-minute storm on the
//! surface. They run in seconds, against OpenSWMM 6 in seconds too, so they are the speed tests
//! for the coupled engine (`docs/results/small1d2d.md`). This test runs the smallest, the one
//! of 722 cells, through the whole hour.

use std::path::Path;

use inundate_hydraulics::explicit::ExplicitOptions;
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

/// Each manhole's depth at every output time, from a coupled run's rows.
fn manhole_depths(csv: &str) -> std::collections::BTreeMap<String, Vec<f64>> {
    let mut m = std::collections::BTreeMap::<String, Vec<f64>>::new();
    for line in csv.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f[2] == "node" && f[1].starts_with('M') {
            m.entry(f[1].to_string())
                .or_default()
                .push(f[5].parse().expect("a depth"));
        }
    }
    m
}

/// The explicit surface (spec 4.5) conserves the water and keeps each manhole's depth near the
/// implicit surface's: on this model at 5 s sync steps, the root-mean-square difference over
/// the hour is at most 0.034 m (M4). At 10 s steps it was 0.050 m (M5, with the orifice-only
/// manholes of PR 131; 0.061 m before friction became implicit in |Q|,
/// `docs/results/explicit-surface.md`), and 0.063 m (M4) once lateral inflow carried the
/// draining pipe's speed (spec 4.3, `docs/results/node-flux-lateral.md`): the manholes then
/// surcharge faster, and a 10 s step puts the two surfaces' steep rise at M4 about 30 s apart.
#[test]
fn plane_h20_explicit_surface_balances_and_follows_the_implicit() {
    let dir =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/decks/small1d2d/plane_h20/inundate");
    let text = std::fs::read_to_string(dir.join("coupling.json")).expect("reads");
    let mut opts = StepOptions::default();
    opts.newton.threads = 1;
    let mut cm = parse_coupling_in(&text, &dir).expect("parses");
    let mut state = cm.initial_state();
    let (implicit, _) = simulate_coupled(&mut cm, &mut state, 5.0, 0.9, &opts).expect("runs");
    let mut cm = parse_coupling_in(&text, &dir).expect("parses");
    cm.explicit_surface = Some(ExplicitOptions::default());
    let mut state = cm.initial_state();
    let (explicit, sum) = simulate_coupled(&mut cm, &mut state, 5.0, 0.9, &opts).expect("runs");
    assert!((sum.inflow - 2410.0).abs() < 1e-6, "{sum:?}");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    let (network, surface) = cm.stored(&state);
    let balance = sum.inflow - sum.outflow - network - surface;
    assert!(balance.abs() < 1e-6, "in - out - stored = {balance}");
    assert!(sum.surface_work.1 > 0, "{sum:?}");
    let (a, b) = (manhole_depths(&implicit), manhole_depths(&explicit));
    assert_eq!(a.len(), 5);
    for (id, da) in &a {
        let db = &b[id];
        assert_eq!(da.len(), db.len());
        #[allow(clippy::cast_precision_loss)]
        let rms =
            (da.iter().zip(db).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / da.len() as f64).sqrt();
        assert!(rms < 0.06, "{id}: RMS difference {rms} m");
    }
}

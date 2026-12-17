//! Local time steps on the explicit surface (spec 4.5, design `explicit-surface.md` Section 2)
//! in deep, still water: a pond of 50 m cells on a gently tilted bed, its level stepped by
//! 0.3 m halfway across. The depth runs 6 m to 1 m, so the cells fall into several tiers. With a
//! higher-tier cell's level held from the start of its step, the faces of lower tiers beside it
//! answered it late, and cell-to-cell level noise grew where friction is too weak to damp it
//! (EA Test 5's deep reservoir, `docs/results/lts-levels-between-steps.md`).

use inundate_hydraulics::explicit::ExplicitOptions;
use inundate_hydraulics::step::StepOptions;
use inundate_io::coupled::{parse_coupling, simulate_coupled};

/// The largest gap between a cell's level and the mean of its four (or fewer) neighbours'
/// at the end of a `n` x `n` pond run of `duration` s with `levels` tiers.
fn grid_noise(n: usize, duration: f64, levels: u32, interpolate_between: bool) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let side = 50.0 * n as f64;
    let json = format!(
        r#"{{"surface": {{"x0": 0, "x1": {side}, "y0": 0, "y1": {side}, "cell_size": 50,
            "manning_n": 0.04, "bed": {{"type": "plane", "z0": 0, "slope_x": -0.002, "slope_y": 0.0}},
            "boundaries": {{"left": "wall", "right": "wall", "top": "wall", "bottom": "wall"}},
            "initial_level_x": [[0, 6.0], [{h}, 6.0], [{h1}, 6.3], [{side}, 6.3]]}},
            "duration_s": {duration}, "output_interval_s": {duration}}}"#,
        h = side / 2.0,
        h1 = side / 2.0 + 0.01,
    );
    let mut cm = parse_coupling(&json).expect("parses");
    cm.explicit_surface = Some(ExplicitOptions {
        levels,
        interpolate_between,
        ..ExplicitOptions::default()
    });
    let mut state = cm.initial_state();
    let mut opts = StepOptions::default();
    opts.newton.threads = 1;
    let (csv, sum) = simulate_coupled(&mut cm, &mut state, 10.0, 0.9, &opts).expect("runs");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    let mut level = std::collections::HashMap::new();
    for line in csv.lines().skip(1) {
        let f: Vec<f64> = line
            .split(',')
            .map(|s| s.parse().expect("a number"))
            .collect();
        if f[0] == duration {
            #[allow(clippy::cast_possible_truncation)]
            level.insert(((f[1] / 50.0) as i64, (f[2] / 50.0) as i64), f[3] + f[7]);
        }
    }
    assert_eq!(level.len(), n * n);
    level
        .iter()
        .map(|(&(i, j), &l)| {
            let nb: Vec<f64> = [(1, 0), (-1, 0), (0, 1), (0, -1)]
                .iter()
                .filter_map(|(di, dj)| level.get(&(i + di, j + dj)).copied())
                .collect();
            #[allow(clippy::cast_precision_loss)]
            let mean = nb.iter().sum::<f64>() / nb.len() as f64;
            (mean - l).abs()
        })
        .fold(0.0, f64::max)
}

#[test]
fn a_deep_pond_on_local_time_steps_stays_smooth() {
    // One tier: the plain explicit scheme, smooth.
    let one = grid_noise(NX, DURATION, 1, true);
    // Several tiers, a higher-tier cell's level shown between its steps: as smooth.
    let lts = grid_noise(NX, DURATION, 4, true);
    // Held at the start of its step: the noise grows.
    let held = grid_noise(NX, DURATION, 4, false);
    // At 4 h (30 x 30 cells): 0.0052, 0.0014 and 0.165 m. What is left in the
    // first two is the step's slosh, not noise from cell to cell.
    assert!(
        lts < 2.0 * one,
        "four tiers, interpolated: {lts} m against one tier's {one} m"
    );
    assert!(
        held > 0.05 && held > 20.0 * lts,
        "four tiers, held: {held} m against {lts} m"
    );
}

const NX: usize = 30;
const DURATION: f64 = 14400.0;

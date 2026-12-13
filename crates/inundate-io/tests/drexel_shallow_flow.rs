//! Shallow flow down steep pipes at the model's own step (spec 4.1 and 5.2), on the Drexel
//! campus demo deck (US units, 5 s routing step).

use inundate_io::inp::{Span, parse_inp, simulate_inp_span};

/// MH064 drains through C064, a 0.381 m pipe at 2.8 %. Inundate at 0.1 s steps holds it at
/// 0.064 ft at 10 h and 0.083 ft at 11 h, as EPA SWMM 5.2.4 does at 5 s and 0.5 s steps. At 5 s
/// steps Inundate held it at 0.005 and 0.009 ft. An empty manhole was stored below its bed, so
/// its outlet pipe counted as dry in the next step and drained it at twice the flow in the step
/// after, and the lagged friction then kept it nearly empty
/// (`docs/results/drexel-empty-manholes.md`). It must now stand within 0.001 ft of the fine-step
/// depths. With that fixed it still sat empty for the first 6 to 7 hours, until the limiter
/// counted the water arriving through pipes and a dry upstream end took the upstream area (spec
/// 3.1, 4.2): it must now hold the fine-step depths at 2 h and 3 h too.
#[test]
fn steep_shallow_manholes_hold_water_at_five_second_steps() {
    let deck = include_str!("swmm/drexel_campus.inp");
    let mut im = parse_inp(deck, None).expect("parses");
    let mut state = im.model.initial_state();
    let span = Span {
        end: Some(39_600.0),
        ..Span::default()
    };
    let (csv, sum, _) = simulate_inp_span(&mut im, &mut state, 5.0, 0.75, &span).expect("runs");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    let depth = |t: f64| -> f64 {
        csv.lines()
            .skip(1)
            .map(|l| l.split(',').collect::<Vec<_>>())
            .find(|f| f[1] == "MH064" && f[2] == "node" && f[0].parse::<f64>().expect("t") == t)
            .map(|f| f[3].parse().expect("h"))
            .expect("MH064 is reported")
    };
    for (t, fine) in [
        (7_200.0, 0.035_65),
        (10_800.0, 0.038_57),
        (36_000.0, 0.063_54),
        (39_600.0, 0.083_33),
    ] {
        let h = depth(t);
        assert!(
            (h - fine).abs() < 0.001,
            "MH064 at {t} s: {h} ft, fine step {fine} ft"
        );
    }
}

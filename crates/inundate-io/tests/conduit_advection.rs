//! Conduit advection at every Froude number (spec 4.3), on a `.inp` deck.

use inundate_io::inp::{parse_inp, simulate_inp};

/// `decks/supercritical_chain.inp`: a steady 0.27 m³/s down five steep 0.6 m pipes (1 to 2 %
/// slopes, Froude about 1.5 to 2) between 1.167 m² shafts, widening to 1.0 m pipes and a free
/// outfall. It is shaped after a reach of the Bellinge network where storm runs swung between
/// no flow and twice the flow (`docs/results/conduit-full-advection.md`).
/// - With full advection, the default, every conduit carries the inflow after the first hour.
/// - With EPA SWMM's partial damping, advection is off at Froude 1 and above, leaving the
///   local inertial equation, which is unstable there with conduit areas at the mean of the end
///   depths: the flows swing by more than the inflow itself.
/// - With the areas weighted upstream at those Froude numbers (spec 3.1, the default), the
///   local inertial equation is steady there too: the chain is governed from upstream, as
///   supercritical flow is (`docs/results/steep-conduits.md`).
#[test]
fn full_advection_keeps_a_supercritical_chain_steady() {
    let q_in = 0.27;
    let swing = |damped: bool, upwind_area: bool| -> f64 {
        let mut im =
            parse_inp(include_str!("decks/supercritical_chain.inp"), None).expect("parses");
        assert!(im.swmm_damping, "the deck asks for PARTIAL");
        assert!(!im.options.conduit_damping, "the core engine does not damp");
        im.options.conduit_damping = damped;
        im.options.upwind_area = upwind_area;
        let mut state = im.model.initial_state();
        let (csv, sum) = simulate_inp(&mut im, &mut state, 4.0, 0.9).expect("runs");
        assert!(sum.mass_error < 1e-6, "{sum:?}");
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for l in csv.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            if f[2] == "link" && f[0].parse::<f64>().expect("t") >= 3600.0 {
                let q: f64 = f[4].parse().expect("Q");
                lo = lo.min(q);
                hi = hi.max(q);
            }
        }
        (hi - lo) / q_in
    };
    let full = swing(false, true);
    assert!(
        full < 1e-3,
        "full advection: flows swing by {full} of the inflow"
    );
    let damped = swing(true, false);
    assert!(
        damped > 1.0,
        "partial damping, mean areas: flows swing by {damped} of the inflow"
    );
    let damped = swing(true, true);
    assert!(
        damped < 1e-3,
        "partial damping, upwind areas: flows swing by {damped} of the inflow"
    );
}

/// `decks/surcharged_outlet.inp`: a steady 0.95 m³/s enters manhole M5 laterally and leaves by
/// a full 0.6 m pipe to a free outfall, while the pipe from M4 above it carries next to nothing
/// (the pipes of the small 1D/2D models). The outlet pipe draining M5 took its share of the
/// feeders' momentum flux, and the lateral inflow none, so as the pipe from M4 crossed zero flow
/// its upstream flux jumped between its own `Q u` (no feeder) and nothing (a feeder of next to
/// no flow): M5 swung, between 1.5 and 2.3 m deep at the command line's steps and still at 1 s
/// and 0.25 s steps, and by 5 cm at the 5 s steps here. With the lateral
/// inflow carried at the outlet pipe's own speed (spec 4.3), M5 is steady, near EPA SWMM
/// 5.2.4's 1.37 m (`docs/results/node-flux-lateral.md`).
#[test]
fn a_lateral_inflow_beside_an_idle_feeder_keeps_a_surcharged_outlet_steady() {
    let mut im = parse_inp(include_str!("decks/surcharged_outlet.inp"), None).expect("parses");
    let mut state = im.model.initial_state();
    let (csv, sum) = simulate_inp(&mut im, &mut state, 5.0, 0.9).expect("runs");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for l in csv.lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        if f[1] == "M5" && f[0].parse::<f64>().expect("t") >= 1200.0 {
            let h: f64 = f[3].parse().expect("h");
            lo = lo.min(h);
            hi = hi.max(h);
        }
    }
    assert!(hi - lo < 1e-3, "M5 swings from {lo} to {hi} m");
    assert!((hi - 1.37).abs() < 0.05, "M5 at {hi} m, EPA SWMM 1.37 m");
}

/// `decks/overfall_chatter.inp`: 0.15 m³/s falls through a short steep pipe from a manhole with
/// no plan area of its own. At fixed 5 s steps the manhole must stand steady, as at 1 s steps
/// (about 0.143 m; EPA SWMM 5.2.4 0.138 m): over the last ten minutes its depth must stay
/// between 0.12 and 0.16 m and the pipe's flow within 10 % of the inflow. Before reversing
/// pressure areas were relaxed (spec 4.2), each step's passes alternated to the re-solve cap,
/// and the steps alternated between an empty manhole with the pipe carrying 0.3 m³/s and a
/// 0.145 m manhole with none.
#[test]
fn a_free_overfall_from_a_small_manhole_is_steady_at_five_second_steps() {
    let mut im = parse_inp(include_str!("decks/overfall_chatter.inp"), None).expect("parses");
    im.step_control = None;
    let mut state = im.model.initial_state();
    let span = inundate_io::inp::Span::default();
    let (csv, sum, _) =
        inundate_io::inp::simulate_inp_span(&mut im, &mut state, 5.0, 0.75, &span).expect("runs");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    for line in csv.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let t: f64 = f[0].parse().expect("t");
        if t < 3_000.0 {
            continue;
        }
        match (f[1], f[2]) {
            ("J0", "node") => {
                let h: f64 = f[3].parse().expect("h");
                assert!((0.12..0.16).contains(&h), "J0 at {t} s: {h} m");
            }
            ("C0", "link") => {
                let q: f64 = f[4].parse().expect("Q");
                assert!((q - 0.15).abs() < 0.015, "C0 at {t} s: {q} m³/s");
            }
            _ => {}
        }
    }
}

/// `decks/overfall_into_junction.inp`: 0.072 m³/s falls through a 10 m pipe from a junction of
/// no plan area of its own into a sump junction 8.7 m below, drained by a DUMMY link, under the
/// default step control (steps up to 30 s, spec 4.4). The upstream junction must stand steady
/// (about 0.11 m) and the pipe carry the inflow. Before a still conduit's reachable flow bounded
/// the step (spec 4.4), a step that drained the junction left the pipe on a film, which set no
/// Courant limit; the next step, 10 s or more, drained the refilled junction past empty, and
/// the report steps alternated between an empty junction with the pipe at 0.144 m³/s and a
/// 0.32 m junction with none (`docs/results/rtc-parity.md`).
#[test]
fn an_overfall_into_a_junction_is_steady_under_step_control() {
    let mut im = parse_inp(include_str!("decks/overfall_into_junction.inp"), None).expect("parses");
    // As `inundate run` sets it.
    im.step_control = Some(inundate_io::step_control::StepControl {
        level_tol: inundate_io::step_control::LEVEL_TOL,
        min_step: im.routing_step_s.min(10.0),
    });
    let mut state = im.model.initial_state();
    let span = inundate_io::inp::Span::default();
    let (csv, sum, _) = inundate_io::inp::simulate_inp_span(
        &mut im,
        &mut state,
        inundate_io::step_control::CONTROLLED_DT_MAX,
        0.75,
        &span,
    )
    .expect("runs");
    assert!(sum.mass_error < 1e-6, "{sum:?}");
    for line in csv.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let t: f64 = f[0].parse().expect("t");
        if !(1_200.0..=2_700.0).contains(&t) {
            continue;
        }
        match (f[1], f[2]) {
            ("Out_U435", "node") => {
                let h: f64 = f[3].parse().expect("h");
                assert!((0.09..0.13).contains(&h), "Out_U435 at {t} s: {h} m");
            }
            ("fictive", "link") => {
                let q: f64 = f[4].parse().expect("Q");
                assert!((q - 0.072).abs() < 0.0072, "fictive at {t} s: {q} m³/s");
            }
            _ => {}
        }
    }
}

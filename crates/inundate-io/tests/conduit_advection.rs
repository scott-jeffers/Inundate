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

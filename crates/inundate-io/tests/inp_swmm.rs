//! `.inp` decks checked against EPA SWMM 5.2.4 itself.
//!
//! Each deck in `tests/swmm/` comes with reference values written by
//! `scripts/swmm_reference.py` from an EPA SWMM 5.2.4 run (swmm-toolkit 0.17.0). Rerun that
//! script to regenerate them; never edit them by hand.

use inundate_io::inp::parse_inp;

const CFS: f64 = 0.3048 * 0.3048 * 0.3048;

/// Rows `t, id, value` of a reference CSV, header skipped.
fn reference(csv: &str) -> Vec<(f64, String, f64)> {
    csv.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (
                f[0].parse().expect("t"),
                f[1].to_string(),
                f[2].parse().expect("value"),
            )
        })
        .collect()
}

/// Dated and relative time series (spec 8): every node's external inflow equals EPA SWMM
/// 5.2.4's at the start of every fifth routing step over 45 hours. The deck has entries
/// before the start, several entries on a line, month names, a dateless entry after a dated
/// one (timed from that date's midnight, not from the start), a leap day, and a series that
/// begins and ends within the run (zero outside).
#[test]
fn dated_time_series_match_epa_swmm() {
    let im = parse_inp(include_str!("swmm/dated_series.inp"), None).expect("parses");
    let m = &im.model;
    let rows = reference(include_str!("swmm/dated_series.latflow.csv"));
    assert_eq!(rows.len(), 540 * 4);
    let mut worst = 0.0_f64;
    for (t, id, q_swmm) in rows {
        let Some(i) = m.node_ids.iter().position(|n| *n == id) else {
            assert_eq!(id, "O1");
            assert_eq!(q_swmm, 0.0);
            continue;
        };
        // EPA SWMM looks the series up 1 ms after the step's start (swmm5.c, getDateTime adds
        // 1 ms to the elapsed time), with times kept as days in a double, so its values are
        // only good to the series' slope times a millisecond or so (1.4e-6 cfs here).
        let q = m.sources_over(t + 1e-3, t + 1e-3)[i] / CFS;
        let err = (q - q_swmm).abs();
        assert!(err < 1e-5, "{id} at {t} s: Inundate {q}, EPA SWMM {q_swmm}");
        worst = worst.max(err);
    }
    eprintln!("worst difference from EPA SWMM 5.2.4: {worst:e} cfs");
}

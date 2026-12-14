//! Step-error control for `.inp` runs (design spec Section 4.4).
//!
//! After each step, the local error of each volume's level is estimated from the step's own
//! levels and the step before; the root mean square of those estimates sets the next step.
//! Discrete pump switches, which the estimate cannot see, are located by landing a step on
//! them.

use inundate_geom::VolumeFn;
use inundate_hydraulics::step::{Network, State, StructureKind};

use crate::PumpSwitch;

/// Default tolerance on the root mean square of the volumes' local level errors, m (spec 4.4).
pub const LEVEL_TOL: f64 = 3e-4;
/// Default longest step while the control is on, s (spec 4.4).
pub const CONTROLLED_DT_MAX: f64 = 30.0;
/// Safety factor on the step the estimate allows.
const SAFETY: f64 = 0.9;
/// Most a step may grow over the one before.
const MAX_GROWTH: f64 = 2.0;
/// Most a step may shrink below the one before.
const MAX_SHRINK: f64 = 0.2;
/// A volume within this depth of its bed at any of the three levels is not measured, m: a
/// volume wetting or emptying has a kink in its level, not a curvature.
const DRY_DEPTH: f64 = 1e-3;
/// A volume whose storage slope is under this fraction of its full plan area at any of the
/// three levels is pressurized and is not measured: its level follows its links' flows
/// algebraically, through the little storage it has left.
const PRESSURIZED: f64 = 0.01;

/// The control's settings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepControl {
    /// Tolerance on the root mean square of the local level errors, m.
    pub level_tol: f64,
    /// Shortest step the control takes, s: the file's `ROUTING_STEP`, at most 10 s (spec 4.4).
    /// The Courant limit, a report time or a rule time may still end a step sooner.
    pub min_step: f64,
}

/// What the control carries from one step to the next. A snapshot holds it, so that a run
/// resumed from one takes the same steps as the run that wrote it.
#[derive(Debug, Clone, PartialEq)]
pub struct StepMemory {
    /// Levels at the start of the last step.
    pub before: Vec<f64>,
    /// The last step's length, s.
    pub dt: f64,
    /// Volumes the outflow limiter scaled in the last step.
    pub limited: Vec<usize>,
    /// The longest next step the estimate allows, s (infinite before the first estimate).
    pub next: f64,
}

/// The root mean square of the local level errors of the step from `start` to `end` (length
/// `dt`), the step before it having started from `before` (length `dt_before`), over the volumes
/// that measure it; `None` when none does (spec 4.4).
///
/// Linear extrapolation from the two earlier levels predicts the new one with error
/// `η'' Δt (Δt + Δt_b) / 2`; a step of the θ = 1 scheme has local error `η'' Δt² / 2`. So each
/// volume's local error is its distance from the prediction times `Δt / (Δt + Δt_b)`.
/// `skip[i]` leaves volume `i` out: the outflow limiter scaled it in one of the two steps.
#[must_use]
pub fn step_error(
    volumes: &[VolumeFn],
    before: &[f64],
    start: &[f64],
    end: &[f64],
    dt_before: f64,
    dt: f64,
    skip: &[bool],
) -> Option<f64> {
    let weight = dt / (dt + dt_before);
    let (mut sum, mut n) = (0.0, 0_u32);
    for (i, v) in volumes.iter().enumerate() {
        if skip.get(i).copied().unwrap_or(false) {
            continue;
        }
        let levels = [before[i], start[i], end[i]];
        let bed = v.bottom();
        if levels.iter().any(|&e| e - bed < DRY_DEPTH) {
            continue;
        }
        let area = PRESSURIZED * v.full_area();
        if levels.iter().any(|&e| v.slope(e) < area) {
            continue;
        }
        let predicted = start[i] + dt * (start[i] - before[i]) / dt_before;
        let e = (end[i] - predicted) * weight;
        sum += e * e;
        n += 1;
    }
    (n > 0).then(|| (sum / f64::from(n)).sqrt())
}

/// The next step the estimate allows after a step of length `dt` with error `err`: the step
/// whose error, at second order in the step, would be `SAFETY` times the tolerance, within a
/// factor `MAX_SHRINK` to `MAX_GROWTH` of `dt`, and no shorter than the control's shortest step.
#[must_use]
pub fn next_step(control: &StepControl, dt: f64, err: Option<f64>) -> f64 {
    let factor = match err {
        Some(e) if e > 0.0 => {
            (SAFETY * (control.level_tol / e).sqrt()).clamp(MAX_SHRINK, MAX_GROWTH)
        }
        _ => MAX_GROWTH,
    };
    (dt * factor).max(control.min_step)
}

/// The longest step that lands on the next pump switch, or infinity (spec 4.4). A pump that is
/// off, with its inlet rising towards its startup depth, or on, with its inlet falling towards
/// its shutoff depth, at the rate of the last step, switches after the step that brings its
/// inlet there; the step is no shorter than `min_step`, so a switch is found within one such
/// step, as EPA SWMM finds it within one routing step.
#[must_use]
pub fn pump_event_step(
    net: &Network,
    switches: &[PumpSwitch],
    state: &State,
    memory: &StepMemory,
    min_step: f64,
) -> f64 {
    let mut cap = f64::INFINITY;
    for sw in switches {
        let on = match &net.structures[sw.structure].kind {
            StructureKind::Pump { setting, .. } | StructureKind::DepthPump { setting, .. } => {
                *setting > 0.0
            }
            _ => continue,
        };
        let i = sw.inlet;
        let depth = state.eta[i] - sw.invert;
        let rate = (state.eta[i] - memory.before[i]) / memory.dt;
        let hit = if !on && sw.on_depth > 0.0 && rate > 0.0 && depth < sw.on_depth {
            (sw.on_depth - depth) / rate
        } else if on && sw.off_depth > 0.0 && rate < 0.0 && depth > sw.off_depth {
            (depth - sw.off_depth) / -rate
        } else {
            continue;
        };
        cap = cap.min(hit.max(min_step));
    }
    cap
}

/// The control's memory as text, after a snapshot's state (see [`crate::write_state`]): the
/// last step, its starting levels and the limited volumes, as the hexadecimal bits of each
/// value.
#[must_use]
pub fn write_memory(memory: &StepMemory) -> String {
    use std::fmt::Write as _;
    let mut s = format!(
        "step_control {:016x} {:016x} {}\n",
        memory.dt.to_bits(),
        memory.next.to_bits(),
        memory.before.len()
    );
    for x in &memory.before {
        let _ = writeln!(s, "{:016x}", x.to_bits());
    }
    let _ = writeln!(s, "limited {}", memory.limited.len());
    for i in &memory.limited {
        let _ = writeln!(s, "{i}");
    }
    s
}

/// Reads the control's memory from a snapshot, if it holds one (a snapshot written without
/// the control has none).
///
/// # Errors
///
/// A message naming the first line that is not as [`write_memory`] writes it.
pub fn read_memory(text: &str) -> Result<Option<StepMemory>, String> {
    let mut lines = text.lines().skip_while(|l| !l.starts_with("step_control "));
    let Some(head) = lines.next() else {
        return Ok(None);
    };
    let bits = |l: &str| -> Result<f64, String> {
        u64::from_str_radix(l.trim(), 16)
            .map(f64::from_bits)
            .map_err(|e| format!("step_control value {l}: {e}"))
    };
    let parts: Vec<&str> = head.split_whitespace().collect();
    let [_, dt, next, n] = parts[..] else {
        return Err(format!(
            "expected `step_control <dt> <next> <count>`, found `{head}`"
        ));
    };
    let (dt, next) = (bits(dt)?, bits(next)?);
    let n: usize = n
        .parse()
        .map_err(|e| format!("step_control count {n}: {e}"))?;
    let before = (0..n)
        .map(|_| bits(lines.next().ok_or("state file ends early")?))
        .collect::<Result<Vec<_>, _>>()?;
    let head = lines.next().ok_or("state file ends early")?;
    let m: usize = head
        .strip_prefix("limited ")
        .and_then(|r| r.trim().parse().ok())
        .ok_or_else(|| format!("expected `limited <count>`, found `{head}`"))?;
    let limited = (0..m)
        .map(|_| {
            let l = lines.next().ok_or("state file ends early")?;
            l.trim()
                .parse()
                .map_err(|e| format!("limited volume {l}: {e}"))
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(Some(StepMemory {
        before,
        dt,
        limited,
        next,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use inundate_geom::Prismatic;

    fn tank(area: f64) -> VolumeFn {
        VolumeFn::Prismatic(Prismatic::new(0.0, area))
    }

    /// For a level that is quadratic in time, the estimate is the θ = 1 step's local error
    /// `η'' Δt² / 2`, whatever the two step lengths.
    #[test]
    fn the_estimate_is_the_local_error_of_a_quadratic() {
        let a = 0.3; // η'' / 2, m/s²
        let eta = |t: f64| 1.0 + 0.05 * t + a * t * t;
        let vols = [tank(10.0)];
        for (dt_b, dt) in [(2.0, 2.0), (1.0, 3.0), (5.0, 0.5)] {
            let (t0, t1, t2) = (0.0, dt_b, dt_b + dt);
            // The θ = 1 step's own result at t2 differs from the exact level by its local
            // error; the estimate reads the exact level here, so it returns that error.
            let e = step_error(
                &vols,
                &[eta(t0)],
                &[eta(t1)],
                &[eta(t2)],
                dt_b,
                dt,
                &[false],
            )
            .expect("measured");
            let want = a * dt * dt;
            assert!(
                (e - want).abs() < 1e-12 * want.max(1.0),
                "{dt_b} {dt}: {e} vs {want}"
            );
        }
    }

    /// A level that moves linearly in time has no local error.
    #[test]
    fn a_linear_level_has_no_error() {
        let vols = [tank(10.0)];
        let e = step_error(&vols, &[1.0], &[1.2], &[1.5], 2.0, 3.0, &[false]).expect("measured");
        assert!(e.abs() < 1e-15);
    }

    /// Volumes near their bed, pressurized volumes and limited volumes are not measured; the
    /// root mean square is over the rest.
    #[test]
    fn dry_pressurized_and_limited_volumes_are_left_out() {
        // A manhole shaft of 0.05 m² over a 1 m pipe 10 m long: above the crown its plan area
        // is 0.5 % of its full area, pressurized.
        let shaft = VolumeFn::Sum(
            vec![
                VolumeFn::Prismatic(Prismatic::new(0.0, 0.05)),
                VolumeFn::Circular(inundate_geom::Circular::new(0.0, 1.0, 10.0)),
            ]
            .into(),
        );
        let vols = [tank(10.0), tank(10.0), shaft, tank(10.0)];
        let before = [1.0, 0.0005, 1.5, 1.0];
        let start = [1.0, 0.0006, 1.6, 1.0];
        let end = [1.3, 0.9, 2.5, 2.0];
        let skip = [false, false, false, true];
        let e = step_error(&vols, &before, &start, &end, 1.0, 1.0, &skip).expect("measured");
        // Only the first volume counts: its prediction is 1.0, its error 0.3 × 1/2.
        assert!((e - 0.15).abs() < 1e-12, "{e}");
        assert_eq!(
            step_error(
                &vols[1..],
                &before[1..],
                &start[1..],
                &end[1..],
                1.0,
                1.0,
                &skip[1..]
            ),
            None
        );
    }

    /// The next step: the second-order step for the tolerance, within the growth and shrink
    /// limits, never under the shortest step.
    #[test]
    fn the_next_step_follows_the_estimate_within_limits() {
        let c = StepControl {
            level_tol: 1e-3,
            min_step: 1.0,
        };
        let want = 10.0 * SAFETY * (1e-3_f64 / 2e-3).sqrt();
        assert!((next_step(&c, 10.0, Some(2e-3)) - want).abs() < 1e-12);
        assert_eq!(next_step(&c, 10.0, Some(1e-9)), 20.0);
        assert_eq!(next_step(&c, 10.0, None), 20.0);
        assert_eq!(next_step(&c, 10.0, Some(1.0)), 2.0);
        assert_eq!(next_step(&c, 3.0, Some(1.0)), 1.0);
    }

    /// The memory round-trips through its text bit for bit, and a snapshot without it has none.
    #[test]
    fn the_memory_round_trips() {
        let m = StepMemory {
            before: vec![1.0, -0.0, 3.25e-9, f64::MAX],
            dt: 4.000_000_000_1,
            limited: vec![0, 7],
            next: f64::INFINITY,
        };
        let text = format!("inundate-state 1\nt 0\n{}", write_memory(&m));
        assert_eq!(read_memory(&text), Ok(Some(m)));
        assert_eq!(read_memory("inundate-state 1\nt 0\n"), Ok(None));
    }
}

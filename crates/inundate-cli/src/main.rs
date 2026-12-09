//! `inundate`: run a Benchmark1D2D drainage network and write results in its contract.
//!
//! ```text
//! inundate run <network.json | model.inp> [--duration S] [--dt-max S] [--courant C]
//!                             [--local-inertial] [--damped-advection] [--end-area-advection] [--wave-courant C] [--theta T]
//!                             [--max-segment M|none] [--swmm5] [--out results.csv]
//! inundate couple <coupling.json> [--dt-max S] [--courant C] [--local-inertial]
//!                             [--damped-advection] [--end-area-advection] [--wave-courant C] [--theta T] [--out results.csv]
//! ```
//!
//! `--max-segment` (default 150 m) splits longer conduits into equal segments (spec 3.1);
//! `--max-segment none` keeps one link per conduit, SWMM's layout. `--swmm5` is the SWMM 5
//! compatibility mode for parity runs of a `.inp` file (spec 8): one link per conduit and the
//! file's `NORMAL_FLOW_LIMITED`.
//!
//! `run` writes the final state of a `network.json`, or every report step of an EPA SWMM 5
//! `.inp` file (in the file's units); `couple` writes every output interval of a coupled
//! 1D–2D model, with exchange flows and volume accounts.

#![forbid(unsafe_code)]

use inundate_hydraulics::step::{ConduitAdvection, FaceAdvection, Momentum, StepOptions};
use inundate_io::coupled::{parse_coupling, simulate_coupled};
use inundate_io::inp::{parse_inp, simulate_inp};
use inundate_io::{DEFAULT_MAX_SEGMENT_M, parse_network_with, results_csv, simulate};
use std::process::ExitCode;

const USAGE: &str = "usage: inundate run <network.json | model.inp> [--duration S] \
[--dt-max S] [--courant C] [--local-inertial] [--damped-advection] [--end-area-advection] [--wave-courant C] [--theta T] [--max-segment M|none] [--swmm5] [--out results.csv]\n       inundate couple <coupling.json> \
[--dt-max S] [--courant C] [--local-inertial] [--damped-advection] [--end-area-advection] [--wave-courant C] [--theta T] [--out results.csv]";

struct Args {
    coupled: bool,
    network: String,
    duration: Option<f64>,
    dt_max: f64,
    courant: f64,
    local_inertial: bool,
    swmm5: bool,
    damped: bool,
    end_area: bool,
    wave_courant: Option<f64>,
    theta: f64,
    max_segment: Option<f64>,
    out: Option<String>,
}

fn parse_args(mut it: impl Iterator<Item = String>) -> Result<Args, String> {
    let coupled = match it.next().as_deref() {
        Some("run") => false,
        Some("couple") => true,
        _ => return Err(USAGE.into()),
    };
    let network = it.next().ok_or(USAGE)?;
    let mut a = Args {
        coupled,
        network,
        duration: None,
        dt_max: 10.0,
        courant: 0.9,
        local_inertial: false,
        swmm5: false,
        damped: false,
        end_area: false,
        wave_courant: None,
        theta: 1.0,
        max_segment: Some(DEFAULT_MAX_SEGMENT_M),
        out: None,
    };
    let num = |v: Option<String>, flag: &str| -> Result<f64, String> {
        v.ok_or(format!("{flag} needs a value"))?
            .parse::<f64>()
            .map_err(|e| format!("{flag}: {e}"))
    };
    while let Some(flag) = it.next() {
        match flag.as_str() {
            "--duration" => a.duration = Some(num(it.next(), "--duration")?),
            "--dt-max" => a.dt_max = num(it.next(), "--dt-max")?,
            "--courant" => a.courant = num(it.next(), "--courant")?,
            "--local-inertial" => a.local_inertial = true,
            "--damped-advection" => a.damped = true,
            // Stage 1a conduit advection, for comparison (spec 4.3).
            "--end-area-advection" => a.end_area = true,
            // The default since spec 4.3 adopted it; still accepted.
            "--stelling-duinmeijer" => a.damped = false,
            "--wave-courant" => a.wave_courant = Some(num(it.next(), "--wave-courant")?),
            "--swmm5" => a.swmm5 = true,
            "--theta" => a.theta = num(it.next(), "--theta")?,
            "--max-segment" => {
                let v = it.next();
                a.max_segment = if v.as_deref() == Some("none") {
                    None
                } else {
                    Some(num(v, "--max-segment")?)
                };
            }
            "--out" => a.out = Some(it.next().ok_or("--out needs a path")?),
            other => return Err(format!("unknown option {other}\n{USAGE}")),
        }
    }
    Ok(a)
}

fn conduit_advection(a: &Args) -> ConduitAdvection {
    if a.end_area {
        ConduitAdvection::EndAreas
    } else {
        ConduitAdvection::Upwind
    }
}

fn options(a: &Args) -> StepOptions {
    StepOptions {
        momentum: if a.local_inertial {
            Momentum::LocalInertial
        } else {
            Momentum::Full
        },
        face_advection: if a.damped {
            FaceAdvection::Damped
        } else {
            FaceAdvection::StellingDuinmeijer
        },
        conduit_advection: conduit_advection(a),
        wave_courant: a.wave_courant,
        theta: a.theta,
        ..StepOptions::default()
    }
}

fn couple(a: &Args) -> Result<(), String> {
    let text = std::fs::read_to_string(&a.network).map_err(|e| format!("{}: {e}", a.network))?;
    let mut cm = parse_coupling(&text).map_err(|e| e.to_string())?;
    if a.duration.is_some() {
        return Err("couple takes its duration from the file".into());
    }
    let mut state = cm.initial_state();
    let (csv, sum) = simulate_coupled(&mut cm, &mut state, a.dt_max, a.courant, &options(a))
        .map_err(|e| e.to_string())?;
    let (network, surface) = cm.stored(&state);
    eprintln!(
        "inundate: {} s in {} steps ({} Courant-limited); total |mass error| {:.3e} m³; \
in {:.6} m³, out {:.6} m³, stored {:.6} m³ (network {:.6}, surface {:.6})",
        cm.duration_s,
        sum.steps,
        sum.courant_limited,
        sum.mass_error,
        sum.inflow,
        sum.outflow,
        network + surface,
        network,
        surface
    );
    match &a.out {
        Some(p) => std::fs::write(p, csv).map_err(|e| format!("{p}: {e}"))?,
        None => print!("{csv}"),
    }
    Ok(())
}

fn run_inp(a: &Args) -> Result<(), String> {
    let text = std::fs::read_to_string(&a.network).map_err(|e| format!("{}: {e}", a.network))?;
    // The SWMM 5 compatibility mode keeps one link per conduit (spec 8).
    let max_segment = if a.swmm5 { None } else { a.max_segment };
    let mut im = parse_inp(&text, max_segment).map_err(|e| e.to_string())?;
    if a.swmm5 {
        im.options.normal_flow_limit = im.swmm_normal_flow;
        im.options.swmm_momentum = true;
    } else if im.swmm_normal_flow.is_some() {
        im.notes
            .push("option NORMAL_FLOW_LIMITED: applied only under --swmm5 (spec 8)".to_string());
    }
    for n in &im.notes {
        eprintln!("inundate: note: {n}");
    }
    if a.duration.is_some() {
        return Err("a .inp model takes its period from the file".into());
    }
    if a.local_inertial {
        im.options.momentum = Momentum::LocalInertial;
    }
    im.options.theta = a.theta;
    im.options.conduit_advection = conduit_advection(a);
    let mut state = im.model.initial_state();
    let dt_max = a.dt_max.min(im.routing_step_s);
    let (csv, sum) =
        simulate_inp(&mut im, &mut state, dt_max, a.courant).map_err(|e| e.to_string())?;
    eprintln!(
        "inundate: {} s in {} steps ({} Courant-limited); total |mass error| {:.3e} m³; \
inflow {:.6} m³, outflow (outfalls and flooding) {:.6} m³",
        im.duration_s, sum.steps, sum.courant_limited, sum.mass_error, sum.inflow, sum.outflow
    );
    match &a.out {
        Some(p) => std::fs::write(p, csv).map_err(|e| format!("{p}: {e}"))?,
        None => print!("{csv}"),
    }
    Ok(())
}

fn run(a: &Args) -> Result<(), String> {
    if a.coupled {
        if a.swmm5 {
            return Err("--swmm5 applies to a .inp model".into());
        }
        return couple(a);
    }
    if std::path::Path::new(&a.network)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("inp"))
    {
        return run_inp(a);
    }
    if a.swmm5 {
        return Err("--swmm5 applies to a .inp model".into());
    }
    let text = std::fs::read_to_string(&a.network).map_err(|e| format!("{}: {e}", a.network))?;
    let mut model = parse_network_with(&text, a.max_segment).map_err(|e| e.to_string())?;
    let duration = a
        .duration
        .or(model.duration_s)
        .ok_or("no duration in the file; pass --duration")?;
    let opts = options(a);
    let mut state = model.initial_state();
    let sum = simulate(&mut model, &mut state, duration, a.dt_max, a.courant, &opts)
        .map_err(|e| e.to_string())?;
    eprintln!(
        "inundate: {} s in {} steps ({} Courant-limited); total |mass error| {:.3e} m³; \
last-step level change {:.3e} m",
        sum.time, sum.steps, sum.courant_limited, sum.mass_error, sum.last_change
    );
    let csv = results_csv(&model, &state, sum.time);
    match &a.out {
        Some(p) => std::fs::write(p, csv).map_err(|e| format!("{p}: {e}"))?,
        None => print!("{csv}"),
    }
    Ok(())
}

fn main() -> ExitCode {
    match parse_args(std::env::args().skip(1)).and_then(|a| run(&a)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(v: &[&str]) -> Args {
        parse_args(v.iter().map(|s| (*s).to_string())).expect("arguments")
    }

    #[test]
    fn conduits_are_split_by_default() {
        assert_eq!(
            args(&["run", "m.inp"]).max_segment,
            Some(DEFAULT_MAX_SEGMENT_M)
        );
        assert_eq!(
            args(&["run", "m.inp", "--max-segment", "75"]).max_segment,
            Some(75.0)
        );
        assert_eq!(
            args(&["run", "m.inp", "--max-segment", "none"]).max_segment,
            None
        );
    }
}

//! `inundate`: run a Benchmark1D2D drainage network and write results in its contract.
//!
//! ```text
//! inundate run <network.json> [--duration S] [--dt-max S] [--courant C]
//!                             [--local-inertial] [--out results.csv]
//! inundate couple <coupling.json> [--dt-max S] [--courant C] [--local-inertial]
//!                             [--out results.csv]
//! ```
//!
//! `run` writes the final state; `couple` writes every output interval of a coupled 1D–2D
//! model, with exchange flows and volume accounts.

#![forbid(unsafe_code)]

use inundate_hydraulics::step::{Momentum, StepOptions};
use inundate_io::coupled::{parse_coupling, simulate_coupled};
use inundate_io::{parse_network, results_csv, simulate};
use std::process::ExitCode;

const USAGE: &str = "usage: inundate run <network.json> [--duration S] [--dt-max S] \
[--courant C] [--local-inertial] [--out results.csv]\n       inundate couple <coupling.json> \
[--dt-max S] [--courant C] [--local-inertial] [--out results.csv]";

struct Args {
    coupled: bool,
    network: String,
    duration: Option<f64>,
    dt_max: f64,
    courant: f64,
    local_inertial: bool,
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
            "--out" => a.out = Some(it.next().ok_or("--out needs a path")?),
            other => return Err(format!("unknown option {other}\n{USAGE}")),
        }
    }
    Ok(a)
}

fn options(a: &Args) -> StepOptions {
    StepOptions {
        momentum: if a.local_inertial {
            Momentum::LocalInertial
        } else {
            Momentum::Full
        },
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

fn run(a: &Args) -> Result<(), String> {
    if a.coupled {
        return couple(a);
    }
    let text = std::fs::read_to_string(&a.network).map_err(|e| format!("{}: {e}", a.network))?;
    let mut model = parse_network(&text).map_err(|e| e.to_string())?;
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

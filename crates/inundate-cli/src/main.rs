//! `inundate`: run a Benchmark1D2D drainage network and write results in its contract.
//!
//! ```text
//! inundate run <network.json | model.inp> [--duration S] [--dt-max S] [--courant C]
//!                             [--local-inertial] [--damped-advection] [--end-area-advection] [--partial-damping] [--mean-areas] [--entrance]
//!                             [--wave-courant C] [--theta T] [--threads N] [--max-segment M|none] [--swmm5] [--routing-step-cap] [--out results.csv]
//! inundate couple <coupling.json> [--dt-max S] [--courant C] [--local-inertial]
//!                             [--damped-advection] [--end-area-advection] [--mean-areas] [--entrance] [--wave-courant C] [--theta T] [--threads N]
//!                             [--implicit-surface | [--lts-levels M] [--surface-cfl A] [--island-area M2]] [--out results.csv]
//! inundate couple <coupling.json> --save-at T --save-state snapshot.txt [options]
//! inundate couple <coupling.json> --state snapshot.txt [--for S | --steps N] [--final-state final.txt] [--out results.csv] [options]
//! inundate run <model.inp> --save-at T --save-state snapshot.txt [options]
//! inundate bench <model.inp> --state snapshot.txt (--steps N | --for S) [--out final-state.txt] [--bottoms bottoms.txt] [options]
//! ```
//!
//! A `.inp` model's steps are set by step-error control (spec 4.4): the root mean square of the
//! volumes' estimated local level errors is held to `--level-tol` (default 0.3 mm; 0 turns it
//! off), with steps from the file's `ROUTING_STEP` (at most 10 s) up to `--dt-max` (default 30 s; 10 s with the
//! control off) and the Courant limit. `--routing-step-cap` caps them at `ROUTING_STEP` instead,
//! as EPA SWMM caps its own, and `--swmm5` always does. `--beyond-routing-step`, the opt-in before this
//! became the default, is still accepted and changes nothing.
//!
//! `--save-at T --save-state F` stops a `.inp` run at the first report time at or after `T`
//! seconds and writes the state there, exactly. `bench` loads such a state, takes `N` steps (or
//! `S` simulated seconds) from it as `run` would, and prints the wall-clock time per step: a step-cost benchmark that
//! takes seconds instead of a whole storm. Its `--out` writes the final state, so two builds
//! can be checked for identical results by comparing those files.
//!
//! `couple` takes the same `--save-at T --save-state F`, stopping at the first output time at
//! or after `T`. With `--state F` it resumes from a saved state, for `S` simulated seconds or
//! `N` steps if given, else to the end, and prints the wall time; `--final-state` writes the
//! state it stops at. A resumed run takes the same steps, bit for bit, as one that did not
//! stop. Every run prints the solver's work, and its breakdown by cause.
//!
//! `--max-segment` (default 150 m) splits longer conduits into equal segments (spec 3.1);
//! `--max-segment none` keeps one link per conduit, SWMM's layout. `--swmm5` is the SWMM 5
//! compatibility mode for parity runs of a `.inp` file (spec 8): one link per conduit and the
//! file's `NORMAL_FLOW_LIMITED` and `INERTIAL_DAMPING`. `--partial-damping` applies EPA SWMM's
//! partial inertial damping to conduits in the core engine, for comparison (spec 4.3).
//! `--mean-areas` takes every conduit's areas at the mean of its end depths, without the
//! upstream weighting of supercritical flow, for comparison (spec 3.1). `--entrance` turns on
//! the entrance energy, the velocity head that still water loses entering a conduit (spec 3.1;
//! off by default until it is implicit).
//!
//! `run` writes the final state of a `network.json`, or every report step of an EPA SWMM 5
//! `.inp` file (in the file's units); `couple` writes every output interval of a coupled
//! 1D–2D model, with exchange flows and volume accounts.

#![forbid(unsafe_code)]

use inundate_hydraulics::explicit::ExplicitOptions;
use inundate_hydraulics::newton::NewtonOptions;
use inundate_hydraulics::step::{ConduitAdvection, FaceAdvection, Momentum, State, StepOptions};
use inundate_io::coupled::{parse_coupling_in, simulate_coupled_span};
use inundate_io::inp::{InpModel, Span, parse_inp_in, simulate_inp, simulate_inp_span};
use inundate_io::step_control::{self, StepControl};
use inundate_io::{
    DEFAULT_MAX_SEGMENT_M, parse_network_with, read_state, results_csv, simulate, write_state,
};
use std::process::ExitCode;

/// Default longest step, s (spec 4.4), outside the step-error control.
const DT_MAX: f64 = 10.0;

const USAGE: &str = "usage: inundate run <network.json | model.inp> [--duration S] \
[--dt-max S] [--courant C] [--local-inertial] [--damped-advection] [--end-area-advection] [--partial-damping] [--mean-areas] [--entrance] [--wave-courant C] [--theta T] [--threads N] [--max-segment M|none] [--swmm5] [--routing-step-cap] [--level-tol M] [--out results.csv]\n       inundate couple <coupling.json> \
[--dt-max S] [--courant C] [--local-inertial] [--damped-advection] [--end-area-advection] [--max-face-depth] [--mean-areas] [--entrance] [--wave-courant C] [--theta T] [--threads N] [--implicit-surface | [--lts-levels M] [--surface-cfl A] [--island-area M2]] [--out results.csv]\n       inundate couple <coupling.json> --save-at T --save-state snapshot.txt [options]\n       inundate couple <coupling.json> --state snapshot.txt [--for S | --steps N] [--final-state final.txt] [--out results.csv] [options]\n       inundate run <model.inp> --save-at T --save-state snapshot.txt [options]\n       inundate bench <model.inp> --state snapshot.txt (--steps N | --for S) [--out final-state.txt] [--bottoms bottoms.txt] [options]";

struct Args {
    coupled: bool,
    bench: bool,
    save_at: Option<f64>,
    save_state: Option<String>,
    state: Option<String>,
    steps: Option<usize>,
    span_s: Option<f64>,
    network: String,
    duration: Option<f64>,
    /// `--dt-max`, if given: 10 s by default, 30 s for a `.inp` model under step-error control.
    dt_max: Option<f64>,
    /// `--level-tol`: the step-error control's tolerance for a `.inp` model, m (spec 4.4); 0
    /// turns the control off.
    level_tol: Option<f64>,
    /// A `.inp` model's steps may exceed its `ROUTING_STEP` (spec 4.4).
    routing_step_cap: bool,
    courant: f64,
    local_inertial: bool,
    /// `--max-face-depth`: 2D faces take their flow area at the higher of their two levels,
    /// not at the upwind cell's (spec 3.2).
    max_face_depth: bool,
    swmm5: bool,
    partial_damping: bool,
    mean_areas: bool,
    entrance: bool,
    damped: bool,
    end_area: bool,
    wave_courant: Option<f64>,
    theta: f64,
    /// Threads for the water-level solve's independent groups (spec 5.3): by default the
    /// machine's cores. The levels are the same for any number.
    threads: usize,
    max_segment: Option<f64>,
    out: Option<String>,
    bottoms: Option<String>,
    /// Where `couple` writes the state it stops at.
    final_state: Option<String>,
    /// `couple --implicit-surface`: solve the 2D surface implicitly with the network (spec 4.1)
    /// instead of the default explicit surface (spec 4.5).
    implicit_surface: bool,
    /// `--lts-levels`: its number of local time-step tiers.
    lts_levels: Option<u32>,
    /// `--surface-cfl`: its Courant number.
    surface_cfl: Option<f64>,
    /// `--island-area`: its implicit islands' least plan area around exchanges, m².
    island_area: Option<f64>,
}

fn parse_args(mut it: impl Iterator<Item = String>) -> Result<Args, String> {
    let (coupled, bench) = match it.next().as_deref() {
        Some("run") => (false, false),
        Some("couple") => (true, false),
        Some("bench") => (false, true),
        _ => return Err(USAGE.into()),
    };
    let network = it.next().ok_or(USAGE)?;
    let mut a = Args {
        coupled,
        bench,
        save_at: None,
        save_state: None,
        state: None,
        steps: None,
        span_s: None,
        network,
        duration: None,
        dt_max: None,
        level_tol: None,
        routing_step_cap: false,
        courant: 0.9,
        local_inertial: false,
        max_face_depth: false,
        swmm5: false,
        partial_damping: false,
        mean_areas: false,
        entrance: false,
        damped: false,
        end_area: false,
        wave_courant: None,
        theta: 1.0,
        threads: std::thread::available_parallelism().map_or(1, std::num::NonZero::get),
        max_segment: Some(DEFAULT_MAX_SEGMENT_M),
        out: None,
        bottoms: None,
        final_state: None,
        implicit_surface: false,
        lts_levels: None,
        surface_cfl: None,
        island_area: None,
    };
    let num = |v: Option<String>, flag: &str| -> Result<f64, String> {
        v.ok_or(format!("{flag} needs a value"))?
            .parse::<f64>()
            .map_err(|e| format!("{flag}: {e}"))
    };
    while let Some(flag) = it.next() {
        match flag.as_str() {
            "--duration" => a.duration = Some(num(it.next(), "--duration")?),
            "--dt-max" => a.dt_max = Some(num(it.next(), "--dt-max")?),
            "--level-tol" => a.level_tol = Some(num(it.next(), "--level-tol")?),
            "--beyond-routing-step" => {} // the default since spec 4.4's change; kept for scripts
            "--routing-step-cap" => a.routing_step_cap = true,
            "--courant" => a.courant = num(it.next(), "--courant")?,
            "--local-inertial" => a.local_inertial = true,
            "--max-face-depth" => a.max_face_depth = true,
            // The default since 16 Dec 2026; still accepted.
            "--upwind-face-depth" => a.max_face_depth = false,
            "--damped-advection" => a.damped = true,
            // Stage 1a conduit advection, for comparison (spec 4.3).
            "--end-area-advection" => a.end_area = true,
            // EPA SWMM's partial inertial damping of conduit advection, for comparison (spec 4.3).
            "--partial-damping" => a.partial_damping = true,
            "--mean-areas" => a.mean_areas = true,
            "--entrance" => a.entrance = true,
            // The default since spec 4.3 adopted it; still accepted.
            "--stelling-duinmeijer" => a.damped = false,
            "--wave-courant" => a.wave_courant = Some(num(it.next(), "--wave-courant")?),
            "--swmm5" => a.swmm5 = true,
            "--implicit-surface" => a.implicit_surface = true,
            // The default for `couple` since 15 Dec 2026 (spec 4.5); still accepted.
            "--explicit-surface" => a.implicit_surface = false,
            "--lts-levels" => {
                let v = num(it.next(), "--lts-levels")?;
                if !(v >= 1.0 && v.fract() == 0.0 && v <= 16.0) {
                    return Err("--lts-levels needs a whole number from 1 to 16".into());
                }
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                {
                    a.lts_levels = Some(v as u32);
                }
            }
            "--island-area" => {
                let v = num(it.next(), "--island-area")?;
                if !(v >= 0.0 && v.is_finite()) {
                    return Err("--island-area needs a number of square metres, 0 or more".into());
                }
                a.island_area = Some(v);
            }
            "--surface-cfl" => {
                let v = num(it.next(), "--surface-cfl")?;
                if !(v > 0.0 && v <= 1.0) {
                    return Err("--surface-cfl needs a number in (0, 1]".into());
                }
                a.surface_cfl = Some(v);
            }
            "--theta" => a.theta = num(it.next(), "--theta")?,
            "--threads" => {
                let v = num(it.next(), "--threads")?;
                if !(v >= 1.0 && v.fract() == 0.0 && v <= 1024.0) {
                    return Err("--threads needs a whole number from 1 to 1024".into());
                }
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                {
                    a.threads = v as usize;
                }
            }
            "--max-segment" => {
                let v = it.next();
                a.max_segment = if v.as_deref() == Some("none") {
                    None
                } else {
                    Some(num(v, "--max-segment")?)
                };
            }
            "--out" => a.out = Some(it.next().ok_or("--out needs a path")?),
            "--final-state" => {
                a.final_state = Some(it.next().ok_or("--final-state needs a path")?);
            }
            "--bottoms" => a.bottoms = Some(it.next().ok_or("--bottoms needs a path")?),
            "--save-at" => a.save_at = Some(num(it.next(), "--save-at")?),
            "--save-state" => a.save_state = Some(it.next().ok_or("--save-state needs a path")?),
            "--for" => a.span_s = Some(num(it.next(), "--for")?),
            "--state" => a.state = Some(it.next().ok_or("--state needs a path")?),
            "--steps" => {
                let v = num(it.next(), "--steps")?;
                if !(v >= 1.0 && v.fract() == 0.0) {
                    return Err("--steps needs a whole number of at least 1".into());
                }
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                {
                    a.steps = Some(v as usize);
                }
            }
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
        conduit_damping: a.partial_damping,
        upwind_area: !a.mean_areas,
        upwind_face_depth: !a.max_face_depth,
        entrance_energy: a.entrance,
        wave_courant: a.wave_courant,
        theta: a.theta,
        newton: NewtonOptions {
            threads: a.threads,
            ..NewtonOptions::default()
        },
        ..StepOptions::default()
    }
}

/// The coupled run's 2D surface: the explicit surface of spec 4.5 by default, or `None` (the
/// implicit surface of spec 4.1) with `--implicit-surface`.
fn surface(a: &Args) -> Result<Option<ExplicitOptions>, String> {
    if a.implicit_surface {
        if a.lts_levels.is_some() || a.surface_cfl.is_some() || a.island_area.is_some() {
            return Err(
                "--lts-levels, --surface-cfl and --island-area apply to the explicit \
surface, not with --implicit-surface"
                    .into(),
            );
        }
        return Ok(None);
    }
    let d = ExplicitOptions::default();
    Ok(Some(ExplicitOptions {
        levels: a.lts_levels.unwrap_or(d.levels),
        cfl: a.surface_cfl.unwrap_or(d.cfl),
        threads: a.threads,
        island_area: a.island_area.unwrap_or(d.island_area),
        advection: !a.local_inertial,
        upwind_depth: !a.max_face_depth,
        interpolate_between: d.interpolate_between,
    }))
}

fn couple(a: &Args) -> Result<(), String> {
    let text = std::fs::read_to_string(&a.network).map_err(|e| format!("{}: {e}", a.network))?;
    let base = std::path::Path::new(&a.network)
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));
    let mut cm = parse_coupling_in(&text, base).map_err(|e| e.to_string())?;
    cm.explicit_surface = surface(a)?;
    if a.duration.is_some() {
        return Err("couple takes its duration from the file".into());
    }
    if a.save_at.is_some() != a.save_state.is_some() {
        return Err("--save-at and --save-state go together".into());
    }
    if a.state.is_none() && (a.steps.is_some() || a.span_s.is_some()) {
        return Err("--steps and --for apply to a run from --state".into());
    }
    let mut state = cm.initial_state();
    let mut t0 = 0.0;
    if let Some(path) = &a.state {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let (t, s) = read_state(&text)?;
        if s.eta.len() != state.eta.len() || s.q.len() != state.q.len() {
            return Err(format!("{path}: the state does not fit this model"));
        }
        (t0, state) = (t, s);
    }
    let span = Span {
        start: t0,
        max_steps: a.steps,
        end: a.span_s.map(|s| t0 + s),
        save_at: a.save_at,
    };
    let clock = std::time::Instant::now();
    let (csv, sum, t) = simulate_coupled_span(
        &mut cm,
        &mut state,
        a.dt_max.unwrap_or(DT_MAX),
        a.courant,
        &options(a),
        &span,
    )
    .map_err(|e| e.to_string())?;
    let secs = clock.elapsed().as_secs_f64();
    let (network, surface) = cm.stored(&state);
    eprintln!(
        "inundate: t = {t0} s to {t} s in {} steps ({} Courant-limited), {secs:.3} s wall; \
total |mass error| {:.3e} m³; in {:.6} m³, out {:.6} m³, stored {:.6} m³ (network {:.6}, \
surface {:.6})",
        sum.steps,
        sum.courant_limited,
        sum.mass_error,
        sum.inflow,
        sum.outflow,
        network + surface,
        network,
        surface
    );
    if !a.implicit_surface {
        eprintln!(
            "inundate explicit surface: {} base steps, {} face updates ({} over their stable step)",
            sum.surface_work.0, sum.surface_work.1, sum.surface_work.2
        );
    }
    let w = sum.work;
    eprintln!(
        "inundate work: {} solves, {} outer, {} linear solves, {} cg iterations",
        w.solves, w.outer, w.linear_solves, w.cg_iterations
    );
    eprintln!("inundate work by cause: {}", w.breakdown());
    if let Some(path) = &a.save_state {
        std::fs::write(path, write_state(t, &state)).map_err(|e| format!("{path}: {e}"))?;
        eprintln!("inundate: state at t = {t} s written to {path}");
    }
    if let Some(path) = &a.final_state {
        std::fs::write(path, write_state(t, &state)).map_err(|e| format!("{path}: {e}"))?;
    }
    match &a.out {
        Some(p) => std::fs::write(p, csv).map_err(|e| format!("{p}: {e}"))?,
        None if a.save_state.is_some() || a.final_state.is_some() => {}
        None => print!("{csv}"),
    }
    Ok(())
}

fn run_inp(a: &Args) -> Result<(), String> {
    let text = std::fs::read_to_string(&a.network).map_err(|e| format!("{}: {e}", a.network))?;
    // The SWMM 5 compatibility mode keeps one link per conduit (spec 8).
    let max_segment = if a.swmm5 { None } else { a.max_segment };
    let dir = std::path::Path::new(&a.network).parent();
    let mut im = parse_inp_in(&text, max_segment, dir).map_err(|e| e.to_string())?;
    // LID units' detailed report files, written as EPA SWMM writes them (spec 8), relative to
    // the deck's folder.
    if let Some(r) = &im.runoff {
        for (name, body) in &r.record.lid_reports {
            let p = std::path::Path::new(name);
            let path = match dir {
                Some(d) if p.is_relative() => d.join(p),
                _ => p.to_path_buf(),
            };
            std::fs::write(&path, body).map_err(|e| format!("{}: {e}", path.display()))?;
            im.notes
                .push(format!("LID report file written: {}", path.display()));
        }
    }
    if a.swmm5 {
        // The compatibility mode is frozen (spec 8): it does not take EPA SWMM's local losses.
        if let Some(j) = im
            .model
            .net
            .conduits
            .iter()
            .position(|k| !k.losses.is_none())
        {
            return Err(format!(
                "conduit {}: [LOSSES] are applied by the core engine only, not by the frozen \
--swmm5 mode (spec 8)",
                im.model.link_ids[j]
            ));
        }
        if let Some(j) = im
            .model
            .net
            .conduits
            .iter()
            .position(|k| k.friction != inundate_hydraulics::step::Friction::Manning)
        {
            return Err(format!(
                "conduit {}: force mains are run by the core engine only, not by the frozen \
--swmm5 mode (spec 8)",
                im.model.link_ids[j]
            ));
        }
        im.options.normal_flow_limit = im.swmm_normal_flow;
        im.options.swmm_momentum = true;
        im.options.conduit_damping = im.swmm_damping;
        // EPA SWMM's own terms: areas at the mean of the end depths (spec 3.1, 8).
        im.options.upwind_area = false;
    } else {
        if im.swmm_normal_flow.is_some() {
            im.notes.push(
                "option NORMAL_FLOW_LIMITED: applied only under --swmm5 (spec 8)".to_string(),
            );
        }
        if im.swmm_damping && !a.partial_damping {
            im.notes.push(
                "option INERTIAL_DAMPING PARTIAL (EPA SWMM's default): applied only under \
--swmm5; conduits keep full advection (spec 4.3)"
                    .to_string(),
            );
        }
        im.options.conduit_damping = a.partial_damping;
        im.options.upwind_area = !a.mean_areas;
        im.options.entrance_energy = a.entrance;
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
    im.options.newton.threads = a.threads;
    im.options.conduit_advection = conduit_advection(a);
    // `--dt-max` and the Courant limit set a `.inp` model's step; its ROUTING_STEP caps it only
    // when asked, and always in the SWMM 5 compatibility mode, which runs EPA SWMM's own
    // routing step (spec 4.4, 8).
    // In Inundate's own mode the step-error control sets the step within those bounds, no
    // shorter than the file's ROUTING_STEP or 10 s, whichever is less (spec 4.4).
    let level_tol = a.level_tol.unwrap_or(step_control::LEVEL_TOL);
    let controlled = !(a.routing_step_cap || a.swmm5) && level_tol > 0.0;
    let dt_max = if a.routing_step_cap || a.swmm5 {
        a.dt_max.unwrap_or(DT_MAX).min(im.routing_step_s)
    } else if controlled {
        a.dt_max.unwrap_or(step_control::CONTROLLED_DT_MAX)
    } else {
        a.dt_max.unwrap_or(DT_MAX)
    };
    if controlled {
        im.step_control = Some(StepControl {
            level_tol,
            min_step: im.routing_step_s.min(DT_MAX).min(dt_max),
        });
    }
    if a.bench {
        return bench_inp(a, &mut im, dt_max);
    }
    let mut state = im.model.initial_state();
    if a.save_at.is_some() != a.save_state.is_some() {
        return Err("--save-at and --save-state go together".into());
    }
    if let (Some(at), Some(path)) = (a.save_at, &a.save_state) {
        let span = Span {
            save_at: Some(at),
            ..Span::default()
        };
        let (_, sum, t) = simulate_inp_span(&mut im, &mut state, dt_max, a.courant, &span)
            .map_err(|e| e.to_string())?;
        std::fs::write(path, inp_snapshot(&im, t, &state)).map_err(|e| format!("{path}: {e}"))?;
        eprintln!(
            "inundate: state at t = {t} s ({} steps) written to {path}",
            sum.steps
        );
        return Ok(());
    }
    let (csv, sum) =
        simulate_inp(&mut im, &mut state, dt_max, a.courant).map_err(|e| e.to_string())?;
    eprintln!(
        "inundate: {} s in {} steps ({} Courant-limited); total |mass error| {:.3e} m³; \
inflow {:.6} m³, outflow (outfalls and flooding) {:.6} m³",
        im.duration_s, sum.steps, sum.courant_limited, sum.mass_error, sum.inflow, sum.outflow
    );
    if im.step_control.is_some() {
        eprintln!(
            "inundate: step-error control: {} steps shortened by the error estimate, {} to land \
on a pump switch",
            sum.error_limited, sum.event_limited
        );
    }
    let w = sum.work;
    eprintln!(
        "inundate work: {} solves, {} outer, {} linear solves, {} cg iterations",
        w.solves, w.outer, w.linear_solves, w.cg_iterations
    );
    eprintln!("inundate work by cause: {}", w.breakdown());
    match &a.out {
        Some(p) => std::fs::write(p, csv).map_err(|e| format!("{p}: {e}"))?,
        None => print!("{csv}"),
    }
    Ok(())
}

/// `bench`: `N` steps from a saved state, timed.
fn bench_inp(a: &Args, im: &mut InpModel, dt_max: f64) -> Result<(), String> {
    let path = a.state.as_ref().ok_or("bench needs --state")?;
    if a.steps.is_none() && a.span_s.is_none() {
        return Err("bench needs --steps N or --for S".into());
    }
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let (t0, mut state) = read_state(&text)?;
    if im.step_control.is_some() {
        im.step_memory = step_control::read_memory(&text).map_err(|e| format!("{path}: {e}"))?;
    }
    let fresh = im.model.initial_state();
    if state.eta.len() != fresh.eta.len() || state.q.len() != fresh.q.len() {
        return Err(format!("{path}: the state does not fit this model"));
    }
    let span = Span {
        start: t0,
        max_steps: a.steps,
        end: a.span_s.map(|s| t0 + s),
        save_at: None,
    };
    // Each volume's lowest level, one per line: an empty volume's level is any level at or below
    // it, so comparisons of states use depths above these (scripts/fastloop).
    if let Some(p) = &a.bottoms {
        let txt: String = im
            .model
            .net
            .volumes
            .iter()
            .map(|v| format!("{:?}\n", v.bottom()))
            .collect();
        std::fs::write(p, txt).map_err(|e| format!("{p}: {e}"))?;
    }
    let clock = std::time::Instant::now();
    let (_, sum, t) =
        simulate_inp_span(im, &mut state, dt_max, a.courant, &span).map_err(|e| e.to_string())?;
    let secs = clock.elapsed().as_secs_f64();
    #[allow(clippy::cast_precision_loss)]
    let per_step = secs / sum.steps.max(1) as f64;
    eprintln!(
        "inundate bench: {} steps from t = {t0} s to {t} s in {secs:.3} s ({:.3} ms per step, \
{:.2} simulated s per s); total |mass error| {:.3e} m³",
        sum.steps,
        per_step * 1e3,
        (t - t0) / secs,
        sum.mass_error
    );
    // Deterministic work counts: a change's effect on cost, free of timing noise.
    let w = sum.work;
    eprintln!(
        "inundate bench work: {} solves, {} outer, {} linear solves, {} cg iterations",
        w.solves, w.outer, w.linear_solves, w.cg_iterations
    );
    eprintln!("inundate bench work by cause: {}", w.breakdown());
    if let Some(p) = &a.out {
        std::fs::write(p, inp_snapshot(im, t, &state)).map_err(|e| format!("{p}: {e}"))?;
    }
    Ok(())
}

/// A `.inp` run's snapshot: its state and, under step-error control, the control's memory, so
/// that a run resumed from it takes the same steps.
fn inp_snapshot(im: &InpModel, t: f64, state: &State) -> String {
    let mut s = write_state(t, state);
    if let Some(m) = &im.step_memory {
        s.push_str(&step_control::write_memory(m));
    }
    s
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
    if a.bench || a.save_state.is_some() {
        return Err("bench and --save-state apply to a .inp model".into());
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
    let sum = simulate(
        &mut model,
        &mut state,
        duration,
        a.dt_max.unwrap_or(DT_MAX),
        a.courant,
        &opts,
    )
    .map_err(|e| e.to_string())?;
    eprintln!(
        "inundate: {} s in {} steps ({} Courant-limited); total |mass error| {:.3e} m³; \
last-step level change {:.3e} m",
        sum.time, sum.steps, sum.courant_limited, sum.mass_error, sum.last_change
    );
    let csv = results_csv(&model, &state, sum.time, &opts);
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
    #[test]
    fn couple_runs_the_explicit_surface_by_default() {
        let e = surface(&args(&["couple", "c.json", "--threads", "3"]))
            .expect("surface")
            .expect("explicit by default");
        let d = ExplicitOptions::default();
        assert_eq!(
            (e.levels, e.cfl, e.island_area, e.threads),
            (d.levels, d.cfl, d.island_area, 3)
        );
        assert!(e.advection);
        // The old switch is still accepted and changes nothing.
        let old = surface(&args(&[
            "couple",
            "c.json",
            "--explicit-surface",
            "--lts-levels",
            "2",
        ]))
        .expect("surface")
        .expect("explicit");
        assert_eq!(old.levels, 2);
        assert!(
            !surface(&args(&["couple", "c.json", "--local-inertial"]))
                .expect("surface")
                .expect("explicit")
                .advection
        );
        assert!(
            surface(&args(&["couple", "c.json", "--implicit-surface"]))
                .expect("surface")
                .is_none()
        );
        assert!(
            surface(&args(&[
                "couple",
                "c.json",
                "--implicit-surface",
                "--surface-cfl",
                "0.5"
            ]))
            .is_err()
        );
    }
}

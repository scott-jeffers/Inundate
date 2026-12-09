# `θ` below 1 as a supported option (spec 4.1)

**`θ` from 0.7 to 1 is now accepted without the research flag. 1 stays the default.** `θ = 0.7` passes the gate (13/13) and damps waves about half as much as 1 does. At `θ = 0.55` and 0.6, the subcritical bump (A1F-040) goes unstable, so the range is 0.7 to 1, not the 0.55 to 1 first planned. EXTRAN's worst peak depth gets worse as `θ` falls.

- **Inundate:** branch `theta-option`, at the commit that last changed this file, on `main` at `c2cfa80` (Stelling–Duinmeijer faces are the default). Release build.
- **Benchmark1D2D:** `f6151cf`, its own scorer, through `INUNDATE_FLAGS="--theta T" scripts/score_benchmark1d2d.sh`. The flags now reach every run.
- **Time study:** `crates/inundate-mesh/examples/theta_time_refinement.rs`, on Thacker's planar bowl (A2A-001's case), dx = 0.05 m (44 × 44 cells), full momentum, frictionless. The period is 4.486 s. "Refused" means a step's advective Courant number exceeded 1 (spec 4.4), because the runs use fixed steps.
- **Test:** `theta_is_admitted_from_0_7_to_1` (`crates/inundate-hydraulics/tests/step.rs`). It replaces `theta_below_one_is_rejected`, which encoded the earlier rule.

## Gate

| Case | `θ = 1` | `θ = 0.7` | `θ = 0.55` |
| :--- | :--- | :--- | :--- |
| Expected passes | 13/13 | 13/13 | **12/13** |
| A1F-040 bump: L1 depth, order | 0.52 mm, 0.98 ✅ | 0.52 mm, 0.98 ✅ | **1.56 m, −1.67 ❌** |
| A2A-001 Thacker: finest L1, order | 5.26e-6 m, 0.91 | 5.32e-6 m, 0.92 | 5.36e-6 m, 0.92 |
| A2A-010: L1, order | 0.149 mm, 1.014 | 0.148 mm, 1.017 | 0.147 mm, 1.021 |
| A12-011: yard level, volume | 3.24 mm, −1.35 % | 3.23 mm, −1.34 % | 3.23 mm, −1.34 % |
| A12-012: volume, surface empty | −1.1e-3 %, 4.0e-4 m³ | −1.3e-3 %, 5.8e-4 m³ | −1.3e-3 %, 6.0e-4 m³ |
| A2C-EA4 stored volume | ✅ | ✅ (5.3e-11 %) | ✅ (−4.7e-11 %) |
| B-EXTRAN-001 (not gated): worst peak, volume | +24.6 %, −5.4 % | +33.6 %, −5.3 % | +46.3 %, −12.9 % |

A1F-040's final depth over the bump (300 s; 2.0 m deep at most) peaks at 3.90 m at `θ = 0.55` and 2.67 m at 0.6. At 0.7, 0.8 and 0.9 it matches `θ = 1` to 1e-9 m. At `θ = 1` every 2D output is bitwise identical to `main`.

## Damping: Thacker's bowl after ten periods

The motion is periodic, so after ten periods the exact state is the initial one. L1 depth error over the wet cells:

| Steps per period (wave Courant) | `θ = 1` | 0.85 | 0.7 | 0.6 | 0.55 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 400 (0.22) | 1.78e-3 | 1.41e-3 | **9.72e-4** | 6.47e-4 | 4.72e-4 |
| 100 (0.89) | 3.60e-3 | 3.18e-3 | **2.43e-3** | 1.62e-3 | 1.08e-3 |
| 25 (3.55) | 4.11e-3 | 4.11e-3 | refused | refused | refused |

## Order in time: one period

| `θ` | N = 50 | 100 | 200 | 400 | 800 | order (400 → 800) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | 1.32e-3 | 7.15e-4 | 3.62e-4 | 1.73e-4 | 7.50e-5 | 1.20 |
| 0.7 | 6.10e-4 | 3.15e-4 | 1.54e-4 | 7.21e-5 | 3.11e-5 | 1.21 |
| 0.55 | 2.36e-4 | 1.28e-4 | 6.18e-5 | 2.70e-5 | 1.16e-5 | 1.22 |

These are errors against the same `θ`'s run with N = 3200, m. Lower `θ` halves the time error constant at 0.7 and gives about a sixth of it at 0.55, but the order stays 1. The flow areas, friction and advection are taken at time `n`. The same holds under local inertial (run with `--local-inertial`).

## What it means

- `θ < 1` is worth having for wave propagation over many periods, where `θ = 1`'s damping dominates the error.
- It is not a free gain. It lets oscillations live longer, which destabilized A1F-040 at 0.6 and below and moved EXTRAN further from EPA SWMM.
- The default stays 1.

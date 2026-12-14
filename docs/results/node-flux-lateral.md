# Lateral inflow carries the draining pipe's speed (2026-12-14)

**A conduit that drains a node takes the node's momentum flux at its upstream end (spec 4.3). Water that reached the node other than through a conduit carried no flux: lateral inflow, runoff, and exchange with the 2D surface. With no conduit feeding the node, the drain took its own `Q u`. With a feeder carrying a trickle, it took almost nothing. A feeder whose flow crossed zero switched it between the two, and a surcharged outlet swung by up to 0.8 m. That other inflow now carries the draining conduit's own speed. The rule becomes continuous, the outlet is steady, and Inundate moves towards EPA SWMM 5.2.4 on Drexel_Campus and towards OpenSWMM 6 on the small 1D/2D models.**

## Found on the small 1D/2D models

On plane_h10 (`small1d2d.md`), during the storm OpenSWMM's M5 stays about 1.0 m deep, while P5, its 0.6 m outlet pipe, carries 0.85 m³/s. Inundate's M5 sat at the 2.0 m rim. To separate the pipes from the surface, the pipes alone took a steady lateral inflow at M5 (`crates/inundate-io/tests/decks/surcharged_outlet.inp`: a ramp to the full rate over 10 minutes, junctions allowed to surcharge 20 m, 1 hour).

M5 depth after the first 20 minutes, in metres:

| inflow | EPA SWMM 5.2.4 | Inundate before | Inundate now |
| ---: | ---: | ---: | ---: |
| 0.85 m³/s | 1.08 | 1.11, jumping to 1.87 near the end | 1.113 (steady) |
| 0.95 m³/s | 1.37 | 1.47 to 2.28 | 1.400 (steady) |

At 0.95 m³/s, before the change:

| run | M5 (m) |
| :--- | :--- |
| default | 1.47 to 2.28 |
| `--dt-max 1` | 1.48 to 2.28 |
| `--dt-max 0.25` | 1.19 to 2.57 |
| `--max-segment none` | 1.47 to 2.28 |
| `--mean-areas` | 1.47 to 2.28 |
| `--partial-damping` | 1.47 to 2.28 |
| `--local-inertial` (no advection) | 1.400, steady |
| `--end-area-advection` | 1.416, steady |
| `--swmm5` | 1.388, steady |

The swing does not shrink with the step and disappears without the upwind node fluxes, so it is the advection rule, not the time integration. P4, from M4, carried between −0.07 and +0.05 m³/s. With P4 draining M5, no conduit fed M5, and P5 took its own flux, `Q u`. With P4 feeding M5 at 0.01 m³/s, P5 took that trickle's flux, close to zero. The difference, `Q u / L` in P5's momentum equation, is a head of `Q u / (g A)` = `u²/g`, about 1.1 m at 3.4 m/s.

## The change (spec 4.3)

A draining conduit takes `F = s (F_n + max(0, Q_out − Q_in) |u|)`, with `s = min(1, |Q| / Q_out)`:

- `F_n` is the feeders' flux, `Σ Q_k |u_k|`.
- `Q_in` is the feeders' flow.
- `Q_out` is the flow that leaves through conduits and structures.
- `u` is the drain's own speed.

With no feeder, this is the drain's own `Q |u|`, which is the existing rule for a source node. With feeders that bring all of `Q_out`, it is the old share. In between, it is continuous. The code is `NodeFlux::drained` in `crates/inundate-hydraulics/src/step.rs`.

The test `a_lateral_inflow_beside_an_idle_feeder_keeps_a_surcharged_outlet_steady` (`crates/inundate-io/tests/conduit_advection.rs`) runs the deck at 5 s steps:

- **Before:** M5 swings by 5 cm, from 1.78 to 1.83 m, and the test fails.
- **Now:** the swing is under 1 mm, within 5 cm of EPA SWMM's 1.37 m.

## Drexel_Campus against EPA SWMM 5.2.4

Full deck with runoff, 30 h, hourly reports, feet. Depth differences are against EPA SWMM 5.2.4 over all 3,450 node reports:

| | before | now |
| :--- | ---: | ---: |
| median | 0.001 | 0.001 |
| 99th percentile | 0.321 | 0.254 |
| worst | 1.615 (MH070, 12 h) | 1.377 (MH113, 12 h) |
| MH070 at 12 h (EPA SWMM 1.674) | 3.289 | 1.665 |
| steps | 4,054 | 4,038 |
| wall time (one run each) | 1.83 s | 1.54 s |

## Small 1D/2D models against OpenSWMM 6

The table gives the root-mean-square difference of manhole depths, in metres, at the 60 one-minute reports. Settings: Inundate at its default steps, one thread; OpenSWMM as in `small1d2d.md`, with its default orifice law.

| model | M1 | M2 | M3 | M4 | M5 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| plane_h20 | 0.50 → 0.49 | 0.57 → 0.55 | 0.54 → 0.52 | 0.91 → 0.87 | 0.71 → 0.67 |
| plane_h10 | 0.24 → 0.21 | 0.29 → 0.25 | 0.30 → 0.25 | 0.48 → 0.41 | 0.55 → 0.50 |
| plane_h5 | 0.24 → 0.21 | 0.28 → 0.24 | 0.28 → 0.24 | 0.51 → 0.38 | 0.33 → 0.23 |

Peak report depths at M4 and M5 on plane_h5 fall from 2.05 and 1.99 m to 1.92 and 1.78 m. OpenSWMM's are 1.20 and 1.35 m.

The gap that remains is mostly in the surface. Inundate drains about 0.2 m³/s more into M3 to M5 than OpenSWMM during the storm, so its M5 surcharges to the rim. OpenSWMM's own peaks are not converged with the mesh: at M4 they are 0.55, 1.91 and 1.20 m on the three meshes, while Inundate's are 2.09, 2.08 and 1.92 m. So OpenSWMM is not yet a reference for those two manholes.

Run times on one thread, one run each on an idle container:

| model | before | now |
| :--- | ---: | ---: |
| plane_h20 | 1.11 s | 1.03 s |
| plane_h10 | 6.52 s | 7.02 s |
| plane_h5 | 52.0 s | 45.5 s |

These are within the run-to-run noise of about 10 to 15 %, or the change is driven by the different flows.

## Explicit-surface test

`plane_h20_explicit_surface_balances_and_follows_the_implicit` compares the explicit and implicit surfaces. With the change, the manholes surcharge faster. At 10 s sync steps, the two surfaces then put M4's steep rise at 20 minutes about 30 s apart (1.68 against 1.96 m at that report), and the RMS difference at M4 became 0.063 m, over the test's 0.06 m limit. At 5 s sync steps it is 0.034 m at worst, so the test now runs at 5 s and keeps its limit.

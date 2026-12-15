# Surface cells limited only where the solve needs it (2026-12-15)

Spec 4.2, "Surface cells are limited only where the solve needs it". Branch `lazy-limiter` against main `8b7497d`. Small 1D/2D models only (`scripts/small1d2d/`): plane_h20, plane_h10, plane_h5 and plane_h5's deck at 1.3 m cells ("h2", 45,602 cells), converted as in `docs/results/explicit-surface.md` (accuracy check). Tables from `scripts/small1d2d/accuracy.py`.

## What was wrong

On the 1.3 m grid both surfaces at their default steps put the M4 and M5 peaks at 1.48 to 1.50 m and 1.45 to 1.47 m. The implicit surface at 0.5 s steps put them at 0.97 and 1.09 m, and the explicit surface at 1, 0.5 and 0.25 s gave M4 peaks of 1.480, 0.972 and 0.972 m: a jump, not a convergence (`docs/results/explicit-surface.md`, Update 12).

Restarting both from one state at t = 1,090 s and tracing each step: the runs are identical while the steps are 0.625 s, and part at the first step of 0.714 s. In that step M3's intake rose from 0.1176 to 0.1280 m³/s and M3 rose 7.5 mm instead of 2 mm. M3's gully cell (1.75 m², 1.7 mm deep) passed 0.10 m³/s from upstream: 0.043 m³/s on over its downstream face and 0.118 m³/s into the gully. The explicit-outflow limiter (spec 4.2) scaled that cell's outflows by 0.85 to 0.89 in every step of 0.714 s and in none of 0.625 s. The faces' explicit parts leave out gravity: the explicit inflow was 0.064 m³/s against 0.103 m³/s solved, the explicit outflow over the downstream face (against the slope, where the flow coasts over the drained cell) 0.079 against 0.043 solved. So the explicit outflows exceeded the explicit inflows by 0.016 m³/s, and a step longer than about the cell's 0.0029 m³ over that (0.68 s with the terms' growth with the step) tripped the limiter, though the solve kept the cell wet. Limited, the downstream face lost a fifth of its flow, which went into the gully instead. M3 filled to its rim sooner, took less, more street water reached M4, and the surcharged pipes downstream backed up into P3 and held M3 full: the outcome flipped.

## The change

A surface cell (a pixel volume) is first solved without the limiter, and limited (and the step solved again) only if the solve leaves it below its bed by more than the level tolerance, or the unlimited solve fails. If the step still fails, it is solved from the start with every volume limited, as before. Network volumes are limited as before: in the random structure-network test (`random_structure_networks_whose_groups_go_flat_converge`) the lazy check applied to all volumes led, 13 cases in, to a state the eager limiter could not then solve.

## Results

**The 1.3 m grid against the implicit surface at 0.5 s steps with this change** (its M4 and M5 peaks are 0.970 and 1.090 m, as with the eager limiter; 585 s on 4 threads):

| run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) |
| :--- | ---: | ---: | ---: |
| implicit, default steps, main | 0.529 | 0.230 / 0.741 | 0.0007 / 0.054 |
| explicit, default steps, main | 0.509 | 0.220 / 0.716 | 0.0006 / 0.053 |
| implicit, default steps | 0.001 | 0.024 / 0.176 | 0.0001 / 0.012 |
| explicit, default steps | 0.002 | 0.024 / 0.176 | 0.0001 / 0.013 |
| explicit, 1 s | 0.008 | 0.006 / 0.029 | 0.0001 / 0.007 |
| explicit, 0.5 s | 0.001 | 0.002 / 0.010 | 0.0001 / 0.003 |

The step now converges: 0.024, 0.006 and 0.002 m worst manhole RMS at the default steps, 1 s and 0.5 s. The explicit run took 3 limiter re-solves in 2,827 steps.

**The coarser grids, against the implicit surface at 0.5 s with the same limiter as the run:** plane_h20 and plane_h10 are unchanged within a few mm (worst manhole RMS 0.049 / 0.050 m and 0.029 / 0.025 m, implicit / explicit). On plane_h5 the peak difference falls from 0.024 m (main, both surfaces) to 0.000 and 0.001 m.

**Benchmark1D2D gate:** 13/13 for both surfaces (`SKIP_SLOW=1`, local). Scorecards against main, case by case: the 1D cases and the 2D-only cases are unchanged; A12-010 and A12-012 move by under 1e-8 m and 0.05 % of volume. A12-011's final level moves from −0.0012 to +0.0080 m with the explicit surface (tolerance 0.01 m) and stays at +0.0032 m with the implicit surface. That difference is not the limiter's: at 7,200 s the explicit surface's 30 m yard still rocks, its cells ranging from 0.037 to 0.070 m on main and from 0.043 to 0.066 m with this change around a mean of 0.0532 m, where the implicit surface's are flat at 0.0532 m. The probes read the slosh's phase. Damping that slosh is a separate question.

**Tests:** all 254 workspace tests pass; the implicit surface's own outputs change only where a surface cell was limited.

**Speed** (1 thread, best of 3, same session, idle 4-CPU VM): plane_h10 explicit 0.53 → 0.44 s, implicit 3.47 → 3.52 s; plane_h5 explicit 3.09 → 3.26 s. Within this VM's noise (±15 %).

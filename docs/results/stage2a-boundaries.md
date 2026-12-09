# 2D edges and A2A-010 (MacDonald 2D)

Surface models now take inflow and held-level edges (spec 3.2, 4.3). Benchmark1D2D's A2A-010 tests them: steady flow with friction over a shaped bed in a 1 km × 100 m channel, fed at 0.2 m²/s and held at the outlet, on four grids.

- **Inundate:** the `stage2a-surface-boundaries` branch, at the commit that last changed this file; release build, default settings (full momentum, `θ = 1`), steps of at most 10 s.
- **Benchmark1D2D:** commit `e52d59cf283d`, its own scorer with `--refinement`.
- **Inputs:** `scripts/a2a010_inputs.py`, from the case's own bed (`references.macdonald_2d.bed_elevation`, every metre), `g = 9.81` as the case uses, outlet depth 0.748 m as the case specified then (see the update below).

| Grid | L1 depth error | Observed order |
| :--- | :--- | :--- |
| 50 m | 1.03 mm | |
| 25 m | 0.44 mm | 1.23 |
| 12.5 m | 0.17 mm | 1.38 |
| 6.25 m | 0.16 mm | 0.11 |

| Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- |
| depth L1 on the finest grid (10 mm) | 0.16 mm | yes |
| stored volume (0.5 %) | −0.015 % | yes |
| convergence order over four grids (≥ 0.8) | 0.745 (the CLI's line); the scorecard's judgement: 0.95, 90 % interval 0.36–1.54, "inconclusive" | **not verified** |

**Why the order stalls on the finest grid.** The case holds the outlet at 0.748 m, but its exact solution there is `h(L) = (4/g)^{1/3} (1 + e^{−4}/2) = 0.74832 m`. The 0.32 mm difference is visible at the outlet on every grid (−0.32 mm at the last cells of the 6.25 m grid, steady from 1 to 4 hours of simulation) and is the floor the error reaches. A diagnostic run with the outlet at the exact 0.74832 m (not a submission) gave L1 0.15 mm and order **1.02**, the same as the case's demo solver; it has since been recorded as a scored run (the update below). Reported as scott-jeffers/benchmark1d2d#21; Inundate's inputs keep the case's 0.748 m.

**What the edges needed.** The first run treated the outlet face's far side as a wall in the advection term and let inflow enter with no momentum: L1 6.6 mm on the finest grid, no convergence (order −0.06), and 7.7 mm too deep at the outlet, which is `u²/g`. Spec 4.3 now continues outflow with its own flux beyond a held level and brings inflow in with its momentum.

Run times (single runs, for orientation only): 0.01 s, 0.04 s, 0.24 s and 1.5 s for the four grids.

## Update, 2026-12-09: outlet at the exact depth

Benchmark1D2D now states the outlet depth as the exact 0.748324 m (benchmark1d2d#22, closing #21), and `scripts/a2a010_inputs.py` takes it from the case's own `references.macdonald_2d.depth_profile(L)`. Inundate `4f2696e` plus this change, Benchmark1D2D `2d919b6` (#22's head; its scorer is master's), `SKIP_SLOW=1 scripts/score_benchmark1d2d.sh`:

| Grid | L1 depth error | Pairwise order |
| :--- | :--- | :--- |
| 50 m | 1.215 mm | |
| 25 m | 0.611 mm | 0.99 |
| 12.5 m | 0.303 mm | 1.01 |
| 6.25 m | 0.148 mm | 1.04 |

| Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- |
| depth L1 on the finest grid (10 mm) | 0.148 mm | yes |
| stored volume (0.5 %) | 0.016 % | yes |
| convergence order over four grids (≥ 0.8) | 1.02 (the CLI's line); the scorecard's judgement: 1.01, 90 % interval 0.99–1.03 | **verified** |

A2A-010 is now in the gate's expected passes (`scripts/check_scorecards.py`); the run above ends 12/12. The table and paragraph above are kept as the record of the rounded-depth run.

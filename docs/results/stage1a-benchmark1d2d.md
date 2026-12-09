# Benchmark1D2D results (Stage 1a, part of 1b, first of 2a)

These are scored by Benchmark1D2D's own scorer, not by Inundate's tests. Reproduce with `scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d`.

- **Inundate:** the `stage1a-core` branch, at the commit that last changed this file.
  - Default settings: full momentum, `θ = 1` for conduits, the linearly implicit trapezoidal scheme for structures.
  - Steps of at most 10 s, at advective Courant number 0.9 or less.
  - Initial conditions and durations: each case's own.
- **Benchmark1D2D:** commit `e52d59cf283d`.
- **Machine:** Linux x86-64 cloud container, release build, Rust 1.97.

| Case | Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- | :--- |
| A1D-001 normal depth | worst depth (1 cm) | 1.37e-11 m | yes |
|  | pipe flow L2 (0.5 %) | 8.0e-10 % | yes |
| A1D-002 surcharged grade line | worst depth (1 cm) | 2.05e-10 m | yes |
|  | pipe flow L2 (0.5 %) | 9.2e-9 % | yes |
| A1D-003 storage drain, power-law outlet | storage depth at 300 s (5 mm) | 1.64e-4 m (0.16 mm) | yes |
|  | outlet flow (5 L/s) | 1.65e-4 m³/s (0.17 L/s) | yes |
| A1D-004 pump on its curve | wet-well depth (1 cm) | 8.8e-10 m | yes |
|  | pump flow (1 L/s) | 1.5e-11 m³/s | yes |
| A1D-005 backwater through manholes | worst depth (2 cm) | 3.01e-4 m (0.30 mm) | yes |
|  | pipe flow L2 (0.5 %) | 3.2e-9 % | yes |

Notes:
- **A1D-001, A1D-002 and A1D-004 are steady states** in which Inundate's discrete equations reduce to the exact laws. Their errors reflect the reference's own tolerance and round-off, so they say little about general accuracy.
- **A1D-003 and A1D-005 are the informative cases:**
  - **A1D-003** is a transient. Its error is the time integration's, and it falls by a factor of 4 for each halving of the step (spec 6.1).
  - **A1D-005** is gradually varied flow. Spec 3.1 and 4.3 record how the link-area and advection choices took it from 24.35 mm to 0.30 mm.
- **Lagged outfall levels:** normal-depth and free outfalls reached by a conduit take their level from the previous step's flow, which is exact at steady state.
- **EPA SWMM:** the A1D-001 case README reports EPA SWMM 5.2.4 as 0.27 mm off on this case, because of its 51-entry geometry tables. That figure is the case's, not a run made here.

## A2A-001 Thacker's parabolic bowl (2D)

Run with `cargo run --release -p inundate-mesh --example a2a001_thacker -- <out_dir>`, then score with Benchmark1D2D's scorer, using all four grids as the refinement set:

```bash
benchmark1d2d score A2A-001 --results <out>/A2A-001_dx0.0125.csv \
  --refinement <out>/A2A-001_dx0.1.csv <out>/A2A-001_dx0.05.csv <out>/A2A-001_dx0.025.csv <out>/A2A-001_dx0.0125.csv
```

Settings:
- The bed is the case's analytic paraboloid on 4 × 4 subgrid pixels per cell.
- Full momentum (2D advection along face normals), no friction, `θ = 1`.
- Steps of `dx / 10` s or less, at advective Courant number 0.9 or less.

| Grid (m) | Cells | L1 depth error at 1 s | Volume change |
| :--- | :--- | :--- | :--- |
| 0.1 | 484 | 3.83e-5 m | 2e-15 |
| 0.05 | 1,936 | 1.94e-5 m | 3e-15 |
| 0.025 | 7,744 | 1.07e-5 m | 5e-15 |
| 0.0125 | 30,976 | 5.91e-6 m | 1e-15 |

Scorer: **passed**.
- **Depth:** L1 5.9e-6 m; the gate is 0.02 m.
- **Mass:** the global mass error, estimated by the scorer from cell-centre depths, is 0.00087 %; the gate is 0.1 %.
- **Convergence:** observed order 0.86; the minimum is 0.8 and the expected order is 1.

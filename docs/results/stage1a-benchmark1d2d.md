# Benchmark1D2D drainage cases (Stage 1a and the first part of Stage 1b)

These are scored by Benchmark1D2D's own scorer, not by Inundate's tests. Reproduce with `scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d`.

- **Inundate:** the `stage1a-core` branch, at the commit that last changed this file.
  - Default settings: full momentum, `θ = 1` for conduits, the linearly implicit trapezoidal scheme for structures.
  - Steps of at most 10 s, at advective Courant number 0.9 or less.
  - Initial conditions and durations: each case's own.
- **Benchmark1D2D:** commit `e52d59cf283d`.
- **Machine:** Linux x86-64 cloud container, release build, Rust 1.97.

| Case | Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- | :--- |
| A1D-001 normal depth | worst depth (1 cm) | 1.36e-10 m | yes |
|  | pipe flow L2 (0.5 %) | 8.3e-9 % | yes |
| A1D-002 surcharged grade line | worst depth (1 cm) | 8.03e-10 m | yes |
|  | pipe flow L2 (0.5 %) | 3.6e-8 % | yes |
| A1D-003 storage drain, power-law outlet | storage depth at 300 s (5 mm) | 1.64e-4 m (0.16 mm) | yes |
|  | outlet flow (5 L/s) | 1.65e-4 m³/s (0.17 L/s) | yes |
| A1D-004 pump on its curve | wet-well depth (1 cm) | 8.8e-10 m | yes |
|  | pump flow (1 L/s) | 1.5e-11 m³/s | yes |
| A1D-005 backwater through manholes | worst depth (2 cm) | 3.01e-4 m (0.30 mm) | yes |
|  | pipe flow L2 (0.5 %) | 4.9e-10 % | yes |

Notes:
- **A1D-001, A1D-002 and A1D-004 are steady states** in which Inundate's discrete equations reduce to the exact laws. Their errors reflect the reference's own tolerance and round-off, so they say little about general accuracy.
- **A1D-003 and A1D-005 are the informative cases:**
  - **A1D-003** is a transient. Its error is the time integration's, and it falls by a factor of 4 for each halving of the step (spec 6.1).
  - **A1D-005** is gradually varied flow. Spec 3.1 and 4.3 record how the link-area and advection choices took it from 24.35 mm to 0.30 mm.
- **Lagged outfall levels:** normal-depth and free outfalls reached by a conduit take their level from the previous step's flow, which is exact at steady state.
- **EPA SWMM:** the A1D-001 case README reports EPA SWMM 5.2.4 as 0.27 mm off on this case, because of its 51-entry geometry tables. That figure is the case's, not a run made here.

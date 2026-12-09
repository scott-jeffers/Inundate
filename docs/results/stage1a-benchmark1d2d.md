# Stage 1a: Benchmark1D2D drainage cases

Scored by Benchmark1D2D's own scorer, not by Inundate's tests. Reproduce with
`scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d`.

- **Inundate:** the `stage1a-core` branch, the commit that adds this file. Default settings: full momentum, `θ = 1`, steps of at most 10 s at advective Courant number 0.9 or less, dry start, each case's own duration.
- **Benchmark1D2D:** commit `e52d59cf283d`.
- **Machine:** a Linux x86-64 cloud container, release build, Rust 1.97.

| Case | Criterion (gate) | Inundate | Passed |
| :--- | :--- | :--- | :--- |
| A1D-001 normal depth | worst depth `Linf` (≤ 1 cm) | 1.36e-10 m | yes |
|  | pipe flow `L2` (≤ 0.5 %) | 8.3e-9 % | yes |
| A1D-002 surcharged grade line | worst depth `Linf` (≤ 1 cm) | 8.03e-10 m | yes |
|  | pipe flow `L2` (≤ 0.5 %) | 3.6e-8 % | yes |
| A1D-005 backwater | worst depth `Linf` (≤ 2 cm) | 3.01e-4 m (0.30 mm) | yes |
|  | pipe flow `L2` (≤ 0.5 %) | 3.2e-9 % | yes |

Notes:
- A1D-001 and A1D-002 are uniform and fully surcharged flow, where Inundate's discrete equations reduce to Manning exactly. Their errors are the reference's own bisection tolerance and round-off, not a measure of general accuracy.
- A1D-005 is gradually varied flow, so it is the informative one. Spec 3.1 and 4.3 record how the link-area and advection choices took it from 24.35 mm to 0.30 mm.
- A1D-003 (storage drain) and A1D-004 (pump) need storage units, outlets and pumps, which are Stage 1b. The reader refuses them.
- Outfall levels for normal-depth and free outfalls are set from the previous step's flow, which is exact at steady state (`inundate-io`, `update_outfalls`).
- The A1D-001 case README reports EPA SWMM 5.2.4 as 0.27 mm off on this case, because of its 51-entry geometry tables. That figure is the case's, not a run made here.

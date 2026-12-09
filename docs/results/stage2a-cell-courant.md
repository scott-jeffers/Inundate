# Per-cell advective Courant limit for 2D faces (spec 4.4)

The time-step limit of 2D faces is now per cell: `Δt Σ_out |u_f| / L_f ≤ C`, summed over each cell's outflowing faces where advection is active. Before this change each face was limited on its own, `|u| Δt / L ≤ C`. `step` refuses a step whose summed number exceeds 1.

- **Inundate:** the `advection-cell-courant` branch, at the commit that last changed this file; release build, default settings (damped face advection, `θ = 1`).
- **Benchmark1D2D:** commit `f6151cf` (with the scorer fix of benchmark1d2d#20), its own scorer; `scripts/score_benchmark1d2d.sh` ends with the gate passing 12 of 12 expected cases. EA4 was run on `d5ac4a7`, whose EA4 inputs and scoring are the same.
- **Regression tests:** `crates/inundate-mesh/tests/courant.rs`, a cell spreading through four faces. Both tests fail on `main` at `4f2696e` and pass here.

## Why

The `experiment/sd-velocity-form` branch (`experiment-sd-velocity-form.md`) found that A12-010's near-field oscillation under undamped advection is a time-step stability limit. With the per-face limit at 0.9, the street depth at P1 swung between 72.6 and 84.6 mm. At 0.8 or below it was steady. Below the manhole, `|u| + |v|` reaches 1.2 times the larger component, so the per-face limit allowed a summed number of about 1.08. The per-cell limit at 0.9 makes that run steady.

## Results with the default (damped) scheme

A 1D strip has one outflowing face per cell, so the A1F and A2A-010 cases are bitwise unchanged. Thacker's steps are capped at `dx / 10`, below this limit, so A2A-001 is unchanged too. What moves:

| Case | Criterion (gate) | `main` | Here |
| :--- | :--- | :--- | :--- |
| A12-010 | exchange flow at steady state (1 %) | 6.0e-9 % | 2.4e-3 % |
|  | street depth at P1, P2 (3 mm) | 8.4e-8 m | 1.46e-5 m |
|  | continuity (0.5 %) | 1.3e-12 % | 1.7e-10 % |
|  | steps (Courant-limited) | 1,854 (1,848) | 3,687 (3,681) |
| A12-011 | yard level at 7,200 s (10 mm) | +3.1 mm | +3.1 mm |
|  | steps | 882 | 882 |
| A12-012 | discharged volume (2 %) | −7.5e-4 % | −7.5e-4 % |
|  | steps (Courant-limited) | 1,278 (317) | 1,601 (647) |
| A2C-EA4 | stored volume (0.1 %) | 4.2e-11 % (4,498 steps) | 7.2e-11 % (8,073 steps; mass error sum 8.6e-6 m³) |

Every other expected case passes unchanged: A1D-001…005, A2A-001 (order 0.858), A2A-010 (order 1.024, with the exact outlet of `main`), A1F-001 (1.034) and A1F-043. The known failures are unchanged: A1F-040 (order 0.258), A1F-010 (volume front −129 m) and B-EXTRAN-001.

A12-010's street depth moves by 0.015 mm (0.5 % of its gate), and its exchange flow by 0.0024 % (0.24 % of its gate). With shorter steps, the damped scheme's partial damping (a function of the Froude number, which changes from step to step) settles the manhole cell at 156.6 ± 0.1 mm instead of 158.4 mm. P1 and P2 hold 77.7 mm throughout.

**Cost.** Where the flow spreads in two directions, the summed limit binds before the per-face one. A12-010 took twice as many steps, and A12-012 25 % more.

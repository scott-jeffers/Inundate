# 1D free-surface cases as one-cell strips

Surface models may now be one cell wide (a strip with walls along its sides), which runs Benchmark1D2D's 1D free-surface cases with the 2D faces. Results are written in the 1D contract (`t, x, h, u, Q, z`, with `Q` per metre of width). `scripts/a1f_inputs.py` builds each case from its own reference module (beds) and `params.json` (boundaries), with `g = 9.81` as the cases use.

- **Inundate:** the `stage2a-strips` branch, at the commit that last changed this file; release build, default settings (full momentum, `θ = 1`), steps of at most 10 s.
- **Benchmark1D2D:** commit `e52d59cf283d`, its own scorer with `--refinement` over the case's grids.

| Case | Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- | :--- |
| A1F-001 MacDonald M1 backwater (40, 20, 10, 5 m) | depth L1 (10 mm) | 0.12 mm | yes |
|  | stored volume (0.1 %) | 0.013 % | yes |
|  | convergence order (≥ 0.8) | 1.03 | yes |
| A1F-043 lake at rest, emerged bump (0.2, 0.1, 0.05 m) | velocity Linf (1 mm/s) | 0 | yes |
|  | depth L1 (0.5 mm) | 6.0e-8 m | yes |
|  | depth Linf (1 mm) | 1.3e-6 m | yes |
| A1F-040 subcritical flow over a bump (0.2, 0.1, 0.05 m) | depth L1 (5 mm) | 1.4 mm | yes |
|  | discharge L1 (0.044 m²/s) | 2.8e-9 m²/s | yes |
|  | convergence order (≥ 0.8) | 0.26 | **no** |
| A1F-010 Ritter dam break on a dry bed (10 to 1.25 m) | volume front (9.8 m) | −129 m | **no** |
|  | wet front position (2.5 m) | +244 m | **no** |
|  | mass (0.1 %) | −9.0e-6 % | yes |
|  | convergence order (≥ 0.8) | −0.03 | **no** |

A1F-001 uses the exact outlet depth its `params.json` gives (0.748324 m), and converges at order 1.03; compare A2A-010, whose rounded 0.748 m caps the order (`stage2a-boundaries.md`).

## What the failures show

**A1F-040: partial inertial damping is a model error on 2D faces.** The depth error sits at the bump's crest (1.7 cm there on every grid), so it does not converge. Faces take SWMM's partial damping, `σ = 2 (1 − Fr)` for `1/2 < Fr < 1` (spec 4.3); the crest's Froude number is about 0.58, so 16 % of the advection is dropped. Measured with full advection below Froude 1 (a diagnostic build, not committed):

> **Unrecorded (issue #18).** The three results below come from a build that is not in the repository, so they cannot be re-derived as spec 10.1 requires. Treat them as leads, not evidence, until the diagnostic is committed (for example as an option) and re-run. The A12-010 result may also be affected by the free-exchange overshoot of issue #11, which was present in that build.
- A1F-040 passes: L1 0.48 mm, order **0.98**;
- Thacker (A2A-001) improves: L1 5.49e-6 m, order 0.90 (from 0.86);
- but A12-010 then fails: the sheet flow below the surcharging manhole (Froude about 0.74, and near 1 by the manhole) no longer settles. The street depth cycles with a 90 s period, and P2 ends 3.7 mm off normal depth (gate 3 mm).

So the damping is hiding an instability of the explicit advection near Froude 1, and the fix is the advection scheme itself (the Stelling–Duinmeijer target of spec 4.3), not a choice of `σ`.

**A1F-010: the dry-bed front is 240 m behind.** At 60 s the wet front is at about 1,115–1,135 m on every grid; the exact front is at 1,376 m, and the depth at 1,100 m is twice the exact value. Advection is switched off at Froude 1 and above, which near a dry-bed front is everywhere, so the front advances as a local-inertial wave. A time-step limit on wetting fronts (a diagnostic build letting the front move at `2 √(g h)`, not committed and so unrecorded, issue #18) changed it by under 20 m: the step is probably not the cause. This also needs the momentum-conservative scheme for rapidly varied flow.

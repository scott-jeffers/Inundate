# Stelling–Duinmeijer face advection, as an option (spec 4.3)

`--stelling-duinmeijer` (or `face_advection = StellingDuinmeijer`) selects S–D for 2D faces: the velocity is the momentum unknown, with two depths, and advection is active at every Froude number on faces deeper than 1e-8 m. **With it, the gate passes all twelve expected cases, and A1F-040 passes too.** The default stays the damped scheme until the open items below are done. The default's results are bitwise unchanged.

- **Inundate:** the `advection-sd-velocity` branch, at the commit that last changed this file, stacked on the per-cell Courant limit (`stage2a-cell-courant.md`). Release build, Courant 0.9, `θ = 1`.
- **Benchmark1D2D:** `f6151cf`, its own scorer, through `scripts/score_benchmark1d2d.sh` with `SKIP_SLOW=1`. Every `inundate` call gets `--stelling-duinmeijer`, and the Thacker example gets the same argument.
- **Tests:** `crates/inundate-mesh/tests/stelling_duinmeijer.rs`. A lake at rest over a subgrid island keeps |Q| and its level change below 1e-12 over 50 steps. A dam break conserves mass and keeps every level at or above the bed.
- **Branch history:** this replaces the opt-in variants of `experiment/stelling-duinmeijer` and `experiment/sd-velocity-form`.

| Case (gate) | Damped (default) | S–D |
| :--- | :--- | :--- |
| A1F-040 bump: L1 depth (5 mm), order (≥ 0.8) | 1.4 mm, 0.26 ❌ | 0.52 mm, **0.98** ✅ |
| A2A-001 Thacker: L1, order (≥ 0.8) | 5.9e-6 m, 0.86 ✅ | 6.0e-6 m, **0.85** ✅ |
| A12-010: exchange (1 %), street depth (3 mm) | 2.4e-3 %, 1.5e-5 m ✅ | 4.0e-9 %, 2.5e-8 m ✅ |
| A12-011: yard level (10 mm), volume (2 %) | +3.1 mm, −1.30 % ✅ | +3.2 mm, −1.32 % ✅ |
| A12-012: volume (2 %), surface empty (1.8 m³) | −7.5e-4 %, 7.0e-5 m³ ✅ | −1.2e-3 %, 4.2e-4 m³ ✅ |
| A2A-010 MacDonald 2D: L1, order | 0.148 mm, 1.024 ✅ | 0.149 mm, 1.024 ✅ |
| A1F-001 MacDonald: order | 1.034 ✅ | 1.034 ✅ |
| A1F-043 lake at rest | ✅ | ✅ (identical) |
| A1D-001…005 (no 2D faces) | ✅ | ✅ (identical) |
| A1F-010 volume front (9.8 m) | −129 m ❌ | −52 m ❌ |

Steps (Courant-limited), S–D against damped: A12-010 takes 5,085 against 3,687 and A12-012 2,076 against 1,601. Fast, thin films now carry advection and so enter the time-step limit.

## The film depth

The first version switched advection off on faces shallower than 1 mm, and Thacker's order stalled at 0.63. Its errors on the four grids were 3.7e-5, 2.1e-5, 1.3e-5 and 8.8e-6 m, a ratio of only 1.5 on the finest pair. A fixed threshold is a grid-independent error at a moving shoreline: the finer the grid, the larger the share of shoreline cells under it. The same S–D scheme with other thresholds:

| Film depth, m | Thacker order | Finest L1, m |
| :--- | :--- | :--- |
| 1e-2 | 0.36 | 2.1e-5 |
| 1e-3 | 0.63 | 8.8e-6 |
| 1e-4 | 0.80 | 6.3e-6 |
| 1e-6 | 0.84 | 6.0e-6 |
| 1e-8 (adopted; Zijlema 2019) | 0.85 | 6.0e-6 |

An upwind face depth on its own (taking the upstream cell's level for the face area, instead of the higher of the two) moved the order only from 0.63 to 0.67, so it is not adopted.

## Open before S–D can be the default

1. **The dry-bed tip (A1F-010).** The tip stops about 100 m short (front-position error +96 m). In a run on the 1.25 m grid at Courant 0.5 (`experiment-sd-velocity-form.md` on its branch), the rarefaction body satisfied Ritter's invariant `u + 2c = 2c₀` to 0.2 % at x = 1,100 and 1,200 m, but sat about 14 % ahead of the exact profile. The volume-front error, −52 to −72 m across the four grids, does not fall with refinement. The film threshold does not change it.
2. **Cross terms** (`∂(q v)/∂y` on x-faces), for genuinely 2D flow.
3. **EA4 under S–D**, with its mass and run time recorded.

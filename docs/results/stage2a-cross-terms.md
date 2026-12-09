# Cross terms for Stelling–Duinmeijer faces (spec 4.3)

**Under `--stelling-duinmeijer`, faces now carry the transverse advection of their velocity, `∂(q_y u)/∂y` on an x-face. A radial dam break becomes 4 to 6 times more isotropic, and its anisotropy now falls with the grid. Thacker's order rises from 0.85 to 0.93, and the gate passes under S–D, including EA4.** The default (damped) scheme is unchanged, bitwise: the cross terms belong to S–D only.

- **Inundate:** the `sd-cross-terms` branch, at the commit that last changed this file, stacked on `sd-wetting-front`. Release build, Courant 0.9, `θ = 1`.
- **Benchmark1D2D:** `f6151cf`, its own scorer, through `INUNDATE_FLAGS=--stelling-duinmeijer scripts/score_benchmark1d2d.sh`.
- **Tests:** `crates/inundate-mesh/tests/stelling_duinmeijer.rs`.
  - *The term itself.* On a flat bed, `u = a y` carried by a uniform `v` changes at `−v a` at the centre, to 0.1 %, for `v` of either sign. With the cross terms removed this test fails (rate 0).
  - *Wiring.* A radial dam break keeps the grid's three symmetries (x, y, diagonal) to 1e-9 m after 40 steps.
  - *Construction.* A debug assertion in `build` checks that every corner face bounds the face's cells.

## Isotropy: a radial dam break

`crates/inundate-mesh/examples/radial_dambreak.rs` sets up a 100 m square, flat, frictionless and wet bed with a 1 m column of radius 20 m over 0.1 m, and runs it for 4 s with wave Courant 0.5. The exact solution is radially symmetric, so the depth along a grid axis and along the diagonal at the same radius (0 to 40 m, every 0.25 m, bilinear) should agree. The table gives their mean difference, m; the maximum, in brackets, sits at the shock, where it is a fraction of a cell's displacement of a 0.4 m jump.

| Cells (dx) | Damped (default) | S–D without cross terms | S–D with cross terms |
| :--- | :--- | :--- | :--- |
| 50 (2 m) | 3.57e-2 (0.21) | 2.02e-2 (0.13) | **5.58e-3** (0.050) |
| 100 (1 m) | 3.59e-2 (0.28) | 1.77e-2 (0.22) | **5.22e-3** (0.055) |
| 200 (0.5 m) | 3.56e-2 (0.37) | 2.38e-2 (0.27) | **3.62e-3** (0.082) |

Without cross terms, momentum moving diagonally is carried only along the axes, and the error does not fall with the grid. With them it falls.

## Scorecard under S–D, before and after

| Case (gate) | S–D without cross terms | S–D with cross terms |
| :--- | :--- | :--- |
| A2A-001 Thacker: finest L1, order (≥ 0.8) | 6.0e-6 m, 0.85 ✅ | **5.3e-6 m, 0.93** ✅ |
| A12-010: exchange (1 %), street depth (3 mm) | 2.0e-10 %, 3.8e-8 m ✅ | 1.2e-9 %, 3.9e-8 m ✅ |
| A12-011: yard level (10 mm), volume (2 %) | +3.17 mm, −1.32 % ✅ | +3.24 mm, −1.35 % ✅ |
| A12-012: volume (2 %), surface empty (1.8 m³) | −1.15e-3 %, 4.46e-4 m³ ✅ | −1.16e-3 %, 4.48e-4 m³ ✅ |
| A2A-010, A1F-001, A1F-040, A1F-043, A1F-010, A1D-001…005 | ✅ | ✅ identical (no transverse flow) |
| A2C-EA4 stored volume (0.1 %) | 7.4e-11 % ✅ (7,927 steps) | 1.0e-10 % ✅ (8,254 steps) |

The A1F strips are one cell wide, so they have no transverse faces. A2A-010's flow is one-dimensional. Their results are bitwise identical. The 2D cases move by well under their limits.

## What follows

With the cross terms in, S–D's open items in spec 4.3 are closed. A1F-010 stays accurate with an inconclusive convergence verdict (`stage2a-wetting-front.md`); the cross terms do not touch it. Making it the default changes every 2D result, so it gets its own pull request, with the full scorecard under both schemes.

# Stelling–Duinmeijer is the default for 2D faces (spec 4.3)

**With S–D (and its cross terms) as the default, the gate passes 13 of 13 expected cases, EA4 included. A1F-040 joins the expected passes.** The former damped scheme stays available as `--damped-advection` (`FaceAdvection::Damped`), and under it every output is bitwise identical to the previous default. Conduits are unchanged: they keep the damped form of spec 4.3, option 1 (Stage 1a).

- **Inundate:** the `sd-default` branch, at the commit that last changed this file, stacked on `sd-cross-terms`. Release build, Courant 0.9, `θ = 1`.
- **Benchmark1D2D:** `f6151cf`, its own scorer, through `scripts/score_benchmark1d2d.sh`, which runs the default (S–D). A second run sets `INUNDATE_FLAGS=--damped-advection` with `SKIP_SLOW=1`.
- **Bitwise checks:** the S–D outputs equal those of `--stelling-duinmeijer` on `sd-cross-terms`, and the `--damped-advection` outputs equal those of the default there.
- **Gate:** A1F-040 moves from `KNOWN_FAILING` to `EXPECTED_PASS`. A1F-010 stays a known failure, now with `stage2a-wetting-front.md` as its explanation: it is accurate, but its convergence verdict is inconclusive.

Convergence orders below are the scorecard's judgement (a regression with a confidence interval), which the gate uses. The scorer's printed order can differ.

| Case (gate) | Damped (former default) | S–D (default) |
| :--- | :--- | :--- |
| A1F-040 bump: L1 depth (5 mm), order (≥ 0.8) | 1.44 mm, 0.26 ❌ | **0.52 mm, 0.98** ✅ |
| A2A-001 Thacker: finest L1, order (≥ 0.8) | 5.9e-6 m, 0.90 ✅ | 5.3e-6 m, 0.91 ✅ |
| A12-010: exchange (1 %), street depth (3 mm) | 1.8e-3 %, 1.4e-5 m ✅ | 1.2e-9 %, 3.9e-8 m ✅ |
| A12-011: yard level (10 mm), volume (2 %) | +3.12 mm, −1.30 % ✅ | +3.24 mm, −1.35 % ✅ |
| A12-012: volume (2 %), surface empty (1.8 m³) | −7.5e-4 %, 7.2e-5 m³ ✅ | −1.2e-3 %, 4.5e-4 m³ ✅ |
| A2A-010 MacDonald 2D: L1, order | 0.148 mm, 1.014 ✅ | 0.149 mm, 1.014 ✅ |
| A1F-001 MacDonald: L1, order | 0.116 mm, 1.023 ✅ | 0.118 mm, 1.023 ✅ |
| A1F-043 lake at rest | ✅ | ✅ (identical) |
| A1D-001…005 (no 2D faces) | ✅ | ✅ (identical) |
| A2C-EA4 stored volume (0.1 %) | 7.2e-11 % ✅ (8,073 steps) | 1.0e-10 % ✅ (8,254 steps) |
| A1F-010 volume front (9.8 m), order (≥ 0.8) | −115 m, 0.02 ❌ | −2.4 m ✅, 0.79 (inconclusive) |

The damped EA4 figure comes from the full run of the former default on `sd-wetting-front`.

## Why it was adopted

- The owner decided on 2026-12-09, from the recommendation "Inundate: 2D advection scheme recommendation".
- S–D removes the damped scheme's model error in subcritical accelerating flow (A1F-040).
- It carries momentum through Froude 1, and across the flow (`stage2a-cross-terms.md`).
- A12-010's oscillation, which had held it back, came from the per-face Courant limit (`stage2a-cell-courant.md`).

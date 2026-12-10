# Where Inundate's time goes on Bellinge, and what was tried (2026-12-10)

**On a real pipe network, Inundate now takes about half as many steps as EPA SWMM, but each step costs about 25 times as much. The cost of a step, not the number of steps, is the gap. Inside a step, the pressure re-solve doubles the work, and the Newton iteration to 10⁻¹² accounts for much of the rest. Neither can be cut without a decision on the method (spec 4.2, 5.2).** Four other ideas were measured and are recorded here, two of them as negative results.

- **Inundate:** `main` at `22af68c` (PRs 59–63), plus PR 64 (`290cb44`) for the storm runs. Release build.
- **EPA SWMM:** 5.2.4 through `swmm-toolkit` 0.17.0, on the same Inundate-compatible decks (`scripts/bellinge/`).
- **Data:** DTU Bellinge (CC BY 4.0, doi:10.11583/DTU.c.5029124). Events E3 (2020-08-26) and E6 (2021-07-31), 30 hours each.
- **Machine:** a 4-CPU cloud container. Storm timings ran alongside other work and are upper bounds. The fast-loop figures are the solver's own work counts, which are exact.

## Whole storms

| Event | Inundate | EPA SWMM | Steps, Inundate | Steps, SWMM (mean step) |
| :--- | ---: | ---: | ---: | ---: |
| E6, 2021-07-31 | 509 s | 43 s | 30,534 | about 62,000 (1.74 s) |
| E3, 2020-08-26 | 666 s | 63 s | 31,407 | about 77,000 (1.41 s) |

The SWMM step counts are 108,000 s over the mean step in its report. SWMM's own report for E3 shows 32 % of its steps not converging. Inundate's summed step mass error was 1.2e-7 m³ (E6) and 3.6e-7 m³ (E3).

**Against the sensors** (`scripts/bellinge/score.py`, warm-up 4 h, water levels):

| Event | Engine | Median NSE | Median RMSE, m | Median peak error, m |
| :--- | :--- | ---: | ---: | ---: |
| E3 (11 level series) | SWMM, DTU deck | 0.666 | 0.283 | 0.193 |
| | SWMM, compatible deck | 0.743 | 0.235 | 0.193 |
| | Inundate | 0.787 | 0.242 | 0.183 |
| E6 (12 level series) | SWMM, DTU deck | −1.933 | 0.378 | 0.668 |
| | SWMM, compatible deck | −2.086 | 0.290 | 0.614 |
| | Inundate | −1.946 | 0.298 | 0.616 |

The two engines score alike on both events. On E6, both are poor against the sensors in the same way, which points at the inputs (rain or runoff) for that cloudburst rather than at either engine's hydraulics. Better hydraulics alone will not move those scores.

## Inside a step (fast loop, storm peak)

A callgrind profile of 20 s from the peak snapshot (23 steps, PR 64 build):

- The nested Newton solve is about 75 % of a step.
  - Within it, conjugate gradients are about 30 %.
  - Evaluating the volume functions is about 27 %. A circular conduit's area takes a `sin` and an `asin`.
  - The rest is its own loops.
- Each step solves the water levels **4 times**: two pressure passes (spec 4.2), each with a pass A and a pass B for the free structures (spec 6.1). Every step at the peak made exactly one pressure re-solve. About 30 conduits a step change their pressure area by more than the 3 × 10⁻³ tolerance.
- Each solve takes about 14 linear solves: about 3.4 outer iterations of about 4 Newton steps each.

## What was tried

| Idea | Result | Status |
| :--- | :--- | :--- |
| Pass B and one-way re-solves start Newton from the solve before them | CG work −22 % dry, −17 % rising, 0 % peak; results move by under 1e-10 m | PR 64 |
| Sparse direct Cholesky (faer, AMD ordering, symbolic analysis kept) in place of CG | Same Newton work, same time within noise (rising: 18.6 to 19.1 ms a step direct, 19.0 to 20.3 with CG; peak: 22.8 to 23.6 direct, 23.0 to 23.2 with CG). With about 1,000 unknowns and 7 to 8 CG iterations a solve, CG is already cheap. | Not proposed. Revisit for larger networks. The code passed a 300-system test against dense Cholesky. |
| Drop advection in conduits whose Courant limit is under a floor (2 s or 5 s), so short pipes stop setting the step | Peak: 68 → 27 steps, but 0.88x the work (more Newton work per longer step), and depths 0.37 m from the fine-step run (p99; 0.02 m before) | Rejected |
| Newton tolerance 10⁻⁹ instead of 10⁻¹² (level and relative) | Linear solves −32 % dry, −14 % rising, −24 % peak; depths move by under 3e-9 m; summed step mass errors over the spans grow from 5e-11–6e-10 m³ to 1e-8–1.3e-7 m³ | Your decision (spec 5.2) |
| No pressure re-solve: pressure area at time-`n` levels only | Work 2.2x less dry, 5.0x rising, 2.3x peak, against main. Depths vs the fine-step run: 2.9, 4.1 and 19.7 mm p99 (2.5, 4.2, 19.5 with the re-solve). Fails `a_pressurization_front_conserves_momentum`, the test that motivated the re-solve. | Your decision (spec 4.2) |
| Pressure area at levels extrapolated from the previous step, no re-solve | The pressurization-front test stops with an infeasible volume: extrapolation overshoots at a front | Rejected as tried |

## Options for the next step

1. **The pressure re-solve (largest lever, about 2x).** On Bellinge it barely changes depths, but it is what makes a pressurization front conserve momentum (`docs/results/stage1b-pressurization-front.md`). Ways to keep the front and drop most of the cost:
   - Re-solve only where it matters: judge a conduit by the change it makes to its own flow, `ΔĀ g θ Δt Δη / L` against its flow, rather than by its area change alone.
   - Move the pressure area into the nonlinear solve. The tangent of the conservative pressure term would join `T`; this needs a spec section and a proof that the system stays monotone.
2. **Pass A/B (2x on networks with free structures).** Spec 6.1 already names the improvement: move every structure law into the nonlinear solve. That removes pass B and the close-and-re-solve rule.
3. **The Newton tolerance (about 15 to 30 %).** 10⁻⁹ m is still far below any measurement. The step mass errors grow by about a factor of 100 to 1,000, to 10⁻⁸ to 10⁻⁷ m³ over the fast-loop spans. A whole storm has not been measured. A spec change if adopted.
4. **Volume-function cost (up to about 20 % of a step).** Cache each conduit half's area and width by depth within a Newton solve, or use an exact rational parametrisation of the circular segment. The results must stay identical, or within round-off.

None of these is a shortcut on accuracy, except option 3, which trades round-off-level mass error for speed. Each would go through the fast loop, the gate and a storm run before adoption.

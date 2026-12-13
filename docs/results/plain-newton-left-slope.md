# Plain Newton: the left slope at a draining volume at its bed

**At a volume at or below its bed that holds less than its outflow takes, plain Newton (spec 5.2.1, step 2a) now takes the left derivative of `V`, zero, rather than the plan area. On Drexel the first plain-Newton step of almost every step was spent on such volumes. Linear solves fell by 39 % on Drexel and by 34 to 39 % on two Bellinge storms, and Drexel's instruction count fell by 14 %. Depth errors and sensor scores are unchanged.**

Measured on main after PR 117. "Before" is main; "after" is this change. Both runs of each pair ran at the same time on a 4-CPU cloud container, so wall times compare only within a pair.

## What was wasted

A trace of the plain-Newton phase on Drexel (`drexel5m.inp`, the default 10 s steps) showed the same pattern on almost every step. The largest residuals came from manholes at their beds holding about 10⁻⁴ m³, against about 0.34 m³ of outflow through their steep outlet conduits. These are the manholes that each step empties (`drexel-empty-manholes.md`). Two things followed:

- The first Newton step used the plan area as their slope, so it lowered them only part of the way. The largest residual ratio fell from 3.2 × 10¹⁰ to 2.8 × 10¹⁰.
- From below the bed the slope is zero, and the next step was exact for them.

The step sequence was 3.2e10, 2.8e10, 4.7e7, 7.1e3, 1.4e-3: four linear solves where three would do.

## The change

A connected volume at or below its bed with a positive residual (`V + Tη − b > 0`) takes slope zero in plain Newton, if its row of `T` has a positive diagonal. Every other volume keeps the right derivative. The nested iteration is untouched; its convergence argument needs the right derivative (spec 5.2.1, slope at a kink). Plain Newton is accepted only by the same final test as before, so the solution's tolerance and mass balance are the nested iteration's.

## Results

| Model | Linear solves, before → after | Wall, before → after |
|---|---|---|
| Drexel, 30 h, 10 s steps | 47,469 → 28,848 (−39 %) | median of 5: 2.84 → 2.67 s; instructions (callgrind) 21.21 G → 18.29 G (−13.8 %) |
| Bellinge E3 (2020-08-26) | 3,098,825 → 2,055,973 (−34 %) | 249 → 232 s |
| Bellinge E6 (2021-07-31) | 2,346,301 → 1,419,607 (−39 %) | 278 → 253 s |
| Exton_2D, 2 h coupled | 4,526,450 → 4,111,326 (−9 %) | 392 → 387 s |

Wall time falls by much less than linear solves do, because a linear solve is only part of a Newton iteration's cost: each iteration also evaluates every volume function and flux. On Bellinge almost all the work is plain Newton (2.02 of E3's 2.06 million linear solves). The run summary's "outer" count, 1.40 million on E3, sums one per group per solve: it counts groups (about 15 a solve), not nested iterations.

## Accuracy

- **Drexel, depth error against the 0.1 s reference** (`fntight01`): mean 0.0003 ft, p99 0.0055 ft, max 0.558 ft (42,900 s, MH085), the same before and after.
  - Before and after differ by at most 0.005 ft (p99 0.0002 ft), all at MH013 and MH103 in the last six hours.
  - There both runs oscillate by a few thousandths of a foot from one report to the next, about 0.008 ft below the smooth 0.1 s reference. The change moves the phase of that oscillation and not its size.
  - The oscillation is an existing defect of 10 s steps at these shallow manholes, to be studied separately.
- **Drexel mass error:** the summed |mass error| rose from 5.5 × 10⁻⁹ to 9.6 × 10⁻⁸ m³, against 10,332 m³ of inflow. Each step still passes the same per-volume test.
- **Bellinge E3 sensors:** the median NSE is 0.69245 before and after. The largest change in any sensor's NSE is 0.0033 (G71F68Y_flow, −0.1761 → −0.1729). Peak errors are unchanged, apart from G80F13P_PS (−1.5159 → −1.5145 m).
- **Exton at 6,900 s, against OpenSWMM 2D:** stored volumes differ by 1 m³ and the wet area by 4 m² of 241,850 m².
- **Quick gate:** 13/13. The metrics that changed did so in the 11th significant digit or beyond. For example, one L1 depth error went from 5.2578279055571e-06 to 5.2578279055894e-06 m.

## Robustness

The random structure-network test was swept over seeds 1 to 40. Its failures are the same 13 steps on the same 13 seeds as on main after PR 117 (issue #116), so the change adds none. Seed 52, the one the test runs, passes. Before PR 117 it failed with this change, on a flat dry group.

Written by Claude (AI agent) for Scott Jeffers.

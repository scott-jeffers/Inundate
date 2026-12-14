# The first pass takes its pressure areas at predicted levels

**A step's first solve now takes its conduits' pressure areas (spec 4.2) at predicted levels, not at the time-`n` levels, on networks without 2D faces. On Bellinge almost every step needed a pressure re-solve. Now about one step in four does, and full storms run 21 to 28 % faster. Depths stay within the same tolerance and sensor scores are unchanged. Drexel is unchanged in cost. Coupled runs keep the old start, because on Exton the prediction cost time (issue #122).**

Measured on main at `cd46caa` (PR 121). Runs in a pair ran at the same time on a 4-CPU cloud container, so wall times compare only within a pair.

## Why

The pressure area `Ā` depends on the step's own levels, so a step is solved, then solved again with `Ā` at the levels found, until no conduit's `Ā` moves by more than `3 × 10⁻³` of its full area. Each re-solve repeats the whole step, including pass B of its free structures. On Bellinge E3, 22,049 of 23,659 steps needed at least one. The cause is the start: the first solve took `Ā` at time `n`, which a filling or draining pipe has already left.

## The change

The first solve takes `Ā` at `θ η* + (1 − θ) η^n`. `η*` is one explicit Euler step of each volume: its time-`n` net inflow over its plan area at time `n`. The net inflow is its source plus the time-`n` flows of its links. A volume with no plan area keeps its level. The stopping test and the re-solves are unchanged, so the step meets the same tolerance from a better start. A network with 2D faces keeps the time-`n` levels (below).

## Cost

| Run | Pressure re-solves | Pass B re-solves | Network solves | Linear solves | Wall |
|---|---|---|---|---|---|
| Bellinge E3, 30 h | 22,049 → 6,111 | 45,756 → 29,804 | 91,621 → 59,684 (−35 %) | 2.06 M → 1.46 M (−29 %) | 276 → 218 s (−21 %) |
| Bellinge E6, 30 h | 16,806 → 2,588 | 37,087 → 22,861 | 74,279 → 45,786 (−38 %) | 1.42 M → 0.99 M (−30 %) | 239 → 172 s (−28 %) |
| B-EXTRAN-001 (gate) | 645 → 46 | – | | | |
| Drexel, 30 h | 358 → 395 | – | 11,167 → 11,204 | 28,848 → 29,156 | 2.49–2.62 s → 2.56–2.61 s (3 runs each) |

The four Bellinge runs ran together. On Drexel, few steps needed a pressure re-solve before.

## Accuracy

- **Bellinge, against a tight fixed point.** Bench runs of 1,200 s from the E6 snapshots were compared with runs whose tolerance was 10⁻⁶ of full area. These runs allowed up to 30 re-solves; the change keeps the limit at 8.

  | Snapshot | Before: max / p99 / mean (m) | After: max / p99 / mean (m) |
  |---|---|---|
  | Peak (t = 22,200 s) | 3.0e-3 / 8.0e-5 / 1.2e-5 | 2.9e-4 / 7.7e-5 / 4.3e-6 |
  | Dry (t = 10,800 s) | 1.4e-3 / 4.2e-4 / 2.4e-5 | 1.5e-3 / 6.2e-4 / 2.8e-5 |

- **Bellinge sensors.** On E3 the median NSE went from 0.77035 to 0.77028. The largest change in any one sensor's NSE was 0.003 (G80F13P_PS). The largest change in a peak error was 0.003 m. E6 is the same within 0.03 in NSE, on sensors whose NSE is in the thousands negative, and 0.004 m in peak error.
- **Drexel**, against its 0.1 s run: p99 went from 0.0055 to 0.0051 ft and the max is unchanged at 0.558 ft. Against a run with a tolerance of 10⁻⁶ of full area: p99 0.0007 → 0.0005 ft, max 0.391 → 0.371 ft.
- **Quick gate:** 13/13. Only the 1D cases moved, by amounts at the fixed point's tolerance. For example, A1D pipe flow L2 went from 1.1449e-8 to 1.1572e-8, and normal depth from 6.66e-11 to 6.96e-11.
- **Random structure networks, seeds 1–40:** the same 13 failures as main (issue #116). These networks have no conduits, so the change does not reach them.

## Not on coupled runs

On Exton_2D (2 h) the prediction added pressure re-solves and wall time. Each variant ran as a pair with main:

| Variant | Pressure re-solves (main 4,394) | Wall vs main |
|---|---|---|
| Prediction everywhere | 4,644 | +7 % |
| Volumes on exchanges or faces keep time-n levels | 4,738 | +6 % |
| Prediction clamped to the range of neighbouring time-n levels | 4,796 | +15 % |
| Every structure- or face-attached volume keeps time-n levels | 4,394 | about the same |

Every variant that kept the gain on Bellinge lost on Exton. So a network with 2D faces keeps the time-`n` levels, and Exton's output is unchanged byte for byte (`cmp` of the 2 h run). Issue #122 asks why.

Written by Claude (AI agent) for Scott Jeffers.

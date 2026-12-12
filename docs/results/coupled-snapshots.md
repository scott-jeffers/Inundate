# Coupled snapshots and solver work by cause

**Change.** `inundate couple` can save its state at an output time and resume from it (`--save-at T --save-state F`; `--state F --for S | --steps N`, `--final-state G`), and every run prints its solver work split by cause. Tooling only: no result changes.

**Identity.**

- The test `a_run_resumed_from_a_saved_state_takes_the_same_steps` runs the one-manhole yard model three ways: whole, to a save at 300 s, and on from that state after a round trip through the state file. The resumed run ends with the same levels, flows and face areas, bit for bit. Its rows after 300 s match too (all but the volume accounts, which count from the resume). Its steps and work add up to the whole run's.
- The quick gate (`SKIP_SLOW=1 scripts/score_benchmark1d2d.sh`) passes 13/13. Every result file is byte-identical to main's (d9400f3). The logs differ only in the added lines.

**Counts are complete.** Every solve after a step's first has exactly one counted cause. The random structure-network test checks `solves = 1 + re-solves` on each of its 20,000 steps. Over the test, reversals, regime changes and pass B all occur.

## Exton_2D: where the work goes

Exton_2D as converted in `docs/results/exton2d-short-run.md`: 21,306 cells and 236 manholes, at default settings. Runs were made on one core of the cloud machine, with nothing else running during the window.

| span | steps | solves | solves per step | linear solves | CG iterations | wall |
|---|---|---|---|---|---|---|
| 0 to 4,200 s (to the snapshot) | 1,841 | 21,821 | 11.9 | 114,360 | 955,472 | 834 s |
| 4,200 to 4,800 s (from the snapshot) | 462 | 13,328 | 28.8 | 67,806 | 966,713 | 571 s |

Re-solves by cause:

| span | pressure | reversal | regime | pass B | culvert |
|---|---|---|---|---|---|
| 0 to 4,200 s | 2,628 | 0 | 246 | 10,768 | 6,338 |
| 4,200 to 4,800 s | 1,383 | 0 | 268 | 6,588 | 4,627 |

The plain-Newton phase did 97,157 of the 114,360 linear solves before the snapshot, with 816,231 of the 955,472 CG iterations. In the window it did 61,750 of the 67,806 linear solves, with 891,464 of the 966,713 CG iterations. In the window, 9 linear solves stopped short of their CG tolerance.

What this says, from the counts alone:

- **Re-solves dominate the flood.** In the window each step solves 28.8 times. Pass B of free structures accounts for 14.3 of those per step, and culvert inlet-control switches for 10.0.
- **Most CG work is in plain Newton** (92 % in the window), so a cheaper re-solve start, or fewer re-solves, attacks the bulk of it.

The window costs 9.5 minutes on one core, against 14 minutes to reach it from the start.

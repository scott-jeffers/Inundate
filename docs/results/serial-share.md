# The serial share of a threaded step: isolated volumes

> **Correction (2026-12-14).** The OpenSWMM time here, 553.6 s, was measured while Inundate ran on the same 4-CPU machine. OpenSWMM's 4 OpenMP threads (the deck's `THREADS 4`) slow down badly when any core is busy. Run alone, it takes 11 to 14 s for the same 2 hours. Inundate is about 20 times slower, not 2 times faster. See `openswmm-timing.md`.

After PR 90, the 2-hour Exton_2D storm ran in about 698 s on 4 threads. A callgrind run with one profile per thread (6 steps from t = 4,200 s, 4 threads) showed the worker threads doing only 1.6 × 10⁹ of the step's 5 × 10⁹ instructions. The rest ran on the main thread.

Timers around the parts of a step, in a scratch build (80 steps from the snapshot, 4 threads), placed most of the main thread's share in `newton::solve` before the group solves, in two pieces:

1. **Isolated volumes.** On a surface wet by rain whose cells do not yet conduct, most of the 23,303 volumes have no conducting link. Each is solved alone by bisection to the last representable step, about 50 volume evaluations, and all of them ran on one thread.
2. **An unused matrix.** The whole system's matrix was still assembled before the solve split into groups, which do not use it.

## Changes

- The isolated volumes' scalar solves are shared among the solve's threads, from 512 isolated volumes, in fixed contiguous blocks. Each is independent, and the results are applied in order, so the levels and any error, the first infeasible volume in index order, are the same bit for bit at any thread count.
- The whole system's matrix and tolerances are built only when one group spans all the connected volumes, the only case that uses them.

## Results

| measure | before (main after PR 91) | after |
|---|---|---|
| `newton::solve` time over 80 steps, 1 thread (scratch timers) | 4.48 s | 3.31 s |
| `newton::solve` time over 80 steps, 4 threads (scratch timers) | 3.48 s | 2.38 s |
| full 2-hour Exton_2D storm, 4 threads, wall | 699.5 s | 510.8 s |

The 2-hour results file is byte-identical to main's. For scale, OpenSWMM 6 took 553.6 s on 4 threads for the same storm on this machine (`docs/results/exton2d-short-run.md`). Wall time here varies by up to 25 % between runs.

**Identity.**
- The 80-step final states at 1 and 4 threads are byte-identical to main's.
- The quick gate passes 13/13, with every result file byte-identical.
- `isolated_volumes_solve_the_same_whatever_the_threads` checks 1,500 isolated cells at 1, 2, 4 and 7 threads, and the infeasible-volume error at 1 and 4.

## What is serial now

With the same timers after this change (80 steps, 4 threads, 8.4 s in all):
- the setup of each solve in `solve_links` (link coefficients, explicit limiter), about 1.3 s;
- building the water-level system (`b`, edges, anchors, added outflow terms), about 1.5 s;
- the group solves, about 2.4 s;
- the time-n face loop in `step_once`, about 0.7 s.

The first two run over every link and volume, dry ones included, on one thread.

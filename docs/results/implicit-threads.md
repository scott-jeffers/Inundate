# Threads on the implicit surface: the big solve's conjugate gradients shared (2026-12-15)

**With 4 threads the implicit surface (`inundate couple` without `--explicit-surface`) is now faster than with 1, instead of slower: plane_h10 3.94 s against 4.53 s, plane_h5 30.8 s against 34.9 s, and plane_h20 no longer pays 18 % for its threads. On one thread the same runs take 17.5 % fewer instructions than on main. Results are the same bit for bit at any thread count. The ratio to OpenSWMM 6 on 4 threads falls from 6.3-14.5x to 5.2-11.5x: most of the run (the Newton iteration around the linear solves) is still on one thread, while OpenSWMM halves its time.**

## Why 4 threads were slower

On main (`18b93eb`) the baseline (`timing-baseline.md`) had the implicit surface at 3.6-6.9x OpenSWMM's time on 1 thread and 4.9-15.3x on 4. Two things made up that gap:

- **OpenSWMM gains, Inundate did not.** OpenSWMM's time falls by about half from 1 to 4 threads (h5 4.96 to 2.67 s here). On the coupled models the manholes join the network and the whole wet surface into one group, so main's only parallel step, sharing a solve's separate groups among threads (spec 5.2.1, step 4), had one group to share. Inundate's own time was the same or a little worse at 4 threads.
- **Thread start-up.** Each solve with at least 256 connected volumes and more than one group started scoped threads for its groups, about 90 µs for three on this machine (measured), every solve. On plane_h20 (722 cells) that made 4 threads 18 % slower than 1 (0.80 against 0.68 s). With the group sharing switched off, 4 threads ran in the time of 1 on h20, and surface-only h10 and h5 were no slower (1.94 against 1.91 s, 11.2-12.1 against 11.7 s).

Where the time goes on one thread (callgrind, plane_h10, main): the Newton solve 77.5 %, of which conjugate gradients 56 % (matrix product 26 %, inner products and vector updates 16 %, multigrid setup 4.8 %, V-cycles 4 %); every linear solve that reaches conjugate gradients is the whole wet surface (2,294 solves of about 3,000 rows on h10, 3,614 of about 11,250 on h5).

## What changed

- **Large systems are solved over their coupled rows, in blocks** (`inundate-linalg/src/blocked.rs`, spec 5.1). From 2,048 coupled rows (`PARALLEL_CG_ROWS`) conjugate gradients works on the coupled rows renumbered `0..na` (no gather through the full index each product, fewer bounds checks), and sums every inner product in fixed blocks of 256 rows, the block sums in block order. The threads share whole blocks, so the sums, and every iterate, do not depend on the number of threads. Rows below 2,048 keep main's row-by-row sums.
- **Threads within a solve.** With `--threads N` the blocks are shared among up to N threads (at least two blocks each), which run the matrix product, vector updates and Jacobi step for their rows and meet at a spin barrier (about 0.6 µs) three times an iteration. The multigrid V-cycle (sequential Gauss–Seidel) and its setup stay on one thread.
- **Kept threads** (`inundate-linalg/src/pool.rs`). Workers are started once and spin for 20 ms after a job before they park. On plane_h5 at 4 threads the Jacobi phases took 4.5 s with a 1 ms spin, 3.95 s with 5 ms, 3.05 s with 20 ms and 3.30 s with 100 ms (one run each); waking a parked worker costs tens of microseconds per phase.
- **Group sharing from 2,048 volumes** (`PARALLEL_MIN_ROWS`, was 256), and only when no group reaches 2,048: a group that large shares its own linear solves instead, and the groups are solved one after another.

## Results

**Same at any thread count.** plane_h20, h10 and h5 coupled results files are byte-identical at 1 and 4 threads. The test `threads_do_not_change_a_large_solve` checks a 3,150-row surface (with isolated rows and explicit zero links) at 1, 2, 3, 4 and 7 threads, through a kept and a rebuilt multigrid; `separate_groups_solve_alone_whatever_the_threads` now uses 40 groups so that it still passes the group threshold.

**Against main.** Byte-identical where no system reaches 2,048 coupled rows: plane_h20 implicit, the explicit surface on h20, h10 and h5, and Drexel_Campus. Where one does, the blocked sums change round-off, and conjugate gradients stop at a slightly different iterate: plane_h10 differs by at most 1e-12 m in levels and 1e-9 m/s in velocities; plane_h5 by 2.4e-6 m in cell depths, 1.2e-7 m at nodes, 1.5e-7 m³/s in link flows, and up to 7 mm/s in a cell velocity (shallow cells). Linear solves and CG iterations: h10 5,042/46,818 → 5,041/46,792; h5 7,527/83,911 → 7,526/83,890. The Benchmark1D2D gate scores 13/13, with every metric equal to main's but one, A2A-001's depth_L1, which differs in the 11th significant digit (5.257827908462577e-06 against 5.2578279083980105e-06).

**Instructions** (callgrind, plane_h10 coupled, 1 thread): 58.24e9 on main, 48.02e9 here (−17.5 %).

**Wall time** (4-CPU cloud container, Intel Xeon @ 2.10 GHz; each best of 3 with main and this branch alternating; the container was noisier than in `timing-baseline.md`, main's h5 ranged 38-47 s):

| model | threads | main s | this s | this / main |
| :--- | ---: | ---: | ---: | ---: |
| plane_h20 | 1 | 0.70 | 0.69 | 1.00 |
| plane_h20 | 4 | 0.82 | 0.67 | 0.82 |
| plane_h10 | 1 | 4.80 | 4.53 | 0.94 |
| plane_h10 | 4 | 4.97 | 3.94 | 0.79 |
| plane_h5 | 1 | 38.07 | 34.88 | 0.92 |
| plane_h5 | 4 | 38.71 | 30.78 | 0.80 |

**Against OpenSWMM 6** (same session, `scripts/small1d2d/bench.py --quick --repeat 3`; OpenSWMM 0.20/0.13, 0.85/0.45, 4.96/2.67 s at 1/4 threads on h20/h10/h5): on 4 threads the implicit surface is 5.2x, 8.8x and 11.5x OpenSWMM's time (main 6.3x, 11.0x, 14.5x); on 1 thread 3.5x, 5.3x and 7.0x.

## What is left

On 4 threads h5 still spends about 21 s of 31 outside conjugate gradients, on one thread: the Newton iteration's assembly and residuals (volume functions, fluxes, the matrix's pattern and values), the multigrid setup (3.1-3.5 s on h5) and the V-cycles (about 1 s). Sharing those among threads is the next step for the implicit surface; the explicit surface (`--explicit-surface`) is already level with OpenSWMM at 1 and 4 threads (`timing-baseline.md`).

## How it was run

`cargo build --release -p inundate-cli`; models converted by `scripts/small1d2d/bench.py crates/inundate-io/tests/decks/small1d2d WORK --inundate BIN --quick`, then `inundate couple coupling.json --threads T --out coupled.csv` in each model's `inundate` folder, timed around the process. Callgrind: `CARGO_PROFILE_RELEASE_DEBUG=line-tables-only cargo build --release --target-dir /tmp/tdbg`, `valgrind --tool=callgrind`. Gate: `SKIP_SLOW=1 scripts/score_benchmark1d2d.sh` at benchmark1d2d `ee4ac22`.

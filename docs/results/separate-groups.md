# Each group of connected volumes solved on its own, and across threads

> **Correction (2026-12-14).** The OpenSWMM time here, 553.6 s, was measured while Inundate ran on the same 4-CPU machine. OpenSWMM's 4 OpenMP threads (the deck's `THREADS 4`) slow down badly when any core is busy. Run alone, it takes 11 to 14 s for the same 2 hours. Inundate is about 20 times slower, not 2 times faster. See `openswmm-timing.md`.

Spec 5.2.1, step 4. The water-level system is block diagonal over the groups of volumes joined by conducting links. On Exton_2D, a typical solve 0 to 10 steps after the t = 4,200 s snapshot has about 2,265 connected volumes in about 140 groups. The largest group holds 560 to 600 of them, and the next few 50 to 90 each.

Until now one Newton iteration ran over all the groups together, so every group iterated until the slowest had passed its test. Now `newton::solve` solves each group alone, to the same per-volume test, and merges the levels back in group order.

The groups can be shared among threads (`--threads N`; the command line's default is the machine's cores, and the library's `NewtonOptions::threads` default is 1). Sharing starts at 256 connected volumes, below which starting threads would cost more than the work. The groups go largest first, each to the least-loaded thread, which is a fixed assignment. The result does not depend on which thread solved which group, so the levels are the same bit for bit at any thread count.

## Results

**Instructions.** Callgrind, 6 Exton_2D steps from the t = 4,200 s snapshot, one thread:

| build | instructions in `step` | in `pcg` |
|---|---|---|
| main after PR 89 | 6.26 × 10⁹ | 1.41 × 10⁹ |
| groups solved alone | 5.43 × 10⁹ | 0.51 × 10⁹ |

**Wall time, 80 steps from the snapshot.** Three rounds, alternating the builds. Each run includes about 1 s of reading the model.

| build | round 1 | round 2 | round 3 |
|---|---|---|---|
| main after PR 89 | 20.4 s | 19.4 s | 19.9 s |
| groups, 1 thread | 12.5 s | 14.1 s | 14.4 s |
| groups, 2 threads | 15.9 s | 11.4 s | 9.1 s |
| groups, 4 threads | 12.0 s | 11.5 s | 9.4 s |

On one thread the wall time falls further than the instruction count, from about 19.9 s to 13.7 s. Each group's vectors and matrix are small enough to stay in cache. Threads gain less than their number: the largest group is about a quarter of the work, and the rest of the step (link updates, passes, output) stays on one thread.

**The full 2-hour Exton_2D storm on 4 threads.**
- Wall time 698 s, against 1,106 s for main after PR 89 on one thread and 1,272 s after PR 87.
- 3,296 steps, the same as main.
- Depths at 7,200 s, against main after PR 89: largest difference 0.18 mm (at `BASIN_30_OUT`), 99th percentile 1.3 × 10⁻⁷ m, 99.9th percentile 5.5 × 10⁻⁶ m. No element differs by 1 mm or more.
- For scale: OpenSWMM 6 takes 553.6 s of wall time on 4 threads for the same storm (`docs/results/exton2d-short-run.md`).
- Mass error 4.6 × 10⁻⁵ m³, against 2.2 × 10⁻⁶ m³ on main, with 4.0 × 10⁵ m³ of inflow. Every volume still passes the same per-volume test. Before, a small group that had converged kept iterating while the largest group converged, and that drove its residual further below the test. Those extra iterations are the work this change saves.

**Thread independence.**
- 80 steps from the snapshot give byte-identical final states and results files at 1, 2 and 4 threads.
- The test `separate_groups_solve_alone_whatever_the_threads` solves 6 systems of 8 random networks each. Every network's levels equal those it gets when solved alone, bit for bit, at 1, 2, 3, 4 and 7 threads, and the solver's work counts are the same at every thread count.

**Quick gate.** 13/13 expected passes. Five observed values move, all far inside their limits:

| case | criterion | main | groups | limit |
|---|---|---|---|---|
| A12-011 | water_balance | −1.21 × 10⁻¹⁰ | −2.0 × 10⁻¹¹ | 0.5 |
| A12-012 | discharged_volume | −0.001163 | −0.001166 | 2.0 |
| A12-012 | surface_empty | 0.0004405 | 0.0004297 | 1.8 |
| A12-012 | water_balance | 1.26 × 10⁻⁹ | 1.80 × 10⁻⁹ | 0.5 |
| A1D-001 | pipe_flow | 3.28 × 10⁻⁹ | 3.36 × 10⁻⁹ | 0.5 |

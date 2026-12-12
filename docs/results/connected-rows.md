# The Newton iteration over connected volumes only

Spec 5.2.1, step 4. A volume with no conducting link in the step is solved on its own as a scalar equation. Before this change, the nested iteration still carried every such volume, so every vector, matrix row and loop spanned the whole system. The final test also evaluated the volume function of every isolated volume, in every outer iteration. On Exton_2D about one row in ten is connected (2,266 of 23,303 rows in a typical linear solve, 20 steps from the t = 4,200 s snapshot).

Now `newton::solve` gathers the connected volumes, their conducting faces and their anchors, in their original order, and runs the iteration on that system. Then it scatters the levels back. An isolated volume's level still makes the round trip through the datum, `(η − datum) + datum`, as it did before, so it is unchanged bit for bit too.

## What changes, and what does not

- **Levels: unchanged bit for bit.** The connected volumes keep their order, so every sum (flux, matrix product, dot product, norm) is taken in the same order as before. The zero terms that isolated rows and dry faces contributed are left out.
- **Reported residual: can differ.** `NewtonStats::max_residual` and `max_residual_ratio` no longer include isolated volumes, which are held to their own scalar solve's tolerance. Nothing downstream reads these two fields.
- **Early stop on an all-convex system.** That check now looks only at the connected volumes. It only decides when a failing iteration reports `NotConverged`, never what levels a converged solve returns.

The test `isolated_volumes_leave_the_connected_solution_bit_for_bit` adds isolated cells to 100 random networks, some joined by dry faces (`w = 0`). It checks that the connected levels and the solver's work counts are unchanged, bit for bit. On main it fails only on the reported residual ratio: there the levels were already identical, but the ratio included the isolated cells.

## Results

Callgrind instruction counts for 6 Exton_2D steps from the snapshot at t = 4,200 s:

| build | instructions in `step` |
|---|---|
| main after PR 87 | 9.54 × 10⁹ |
| main after PR 88 | 8.08 × 10⁹ |
| this change | 6.25 × 10⁹ |

That is 22.6 % fewer than PR 88 and 34.4 % fewer than PR 87. `pcg` fell from 2.32 × 10⁹ to 1.41 × 10⁹ instructions, and `memset` from 0.62 × 10⁹ to 0.15 × 10⁹.

**Identity.**
- After 80 steps from the snapshot, the final state and the results CSV are byte-identical to main's.
- The quick gate passes 13/13, with no observed value changed and every result file byte-identical.
- The full 2-hour Exton_2D storm writes a results file byte-identical to main's after PR 87: 3,296 steps and the same work counts. It took 1,106 s of wall time, against 1,272 s for main after PR 87. Wall time on this machine varies by up to 25 % between runs, so the instruction counts above are the measure.

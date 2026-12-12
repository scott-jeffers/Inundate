# Less overhead around the water-level solve

Five changes of implementation only. Each gives results identical bit for bit.

1. **Storage volumes from their knot table.** A storage unit with a tabulated area curve found its volume by summing the curve's trapezoids from the bottom up, and it allocated the list of knots for every call. The unit already keeps the volume at each knot, summed in the same order, so it now adds only the piece that holds the level. The test `storage_volume_from_its_knots_matches_the_curve` checks this bit for bit, at, between, below and above the knots.
2. **Shared pixel and hinge tables.** A cell with an outflow term added inside the Newton (a clipped outflow to a fixed head, or a culvert's or depth pump's hinges) is solved with the sum of its own volume and that term. That sum cloned the cell's pixel table on every solve. The tables of `Pixels` and `Hinges` are now shared on clone (`Arc<[f64]>`), so a clone copies no table.
3. **One pass for the diagonal and the coupled rows.** `pcg` scanned the matrix twice before iterating: once for the diagonal, once for the rows with an off-diagonal entry. `SymmetricCsr::diagonal_and_coupled_rows` does both in one pass. The test `diagonal_and_coupled_rows_match_a_row_scan` checks it against the two scans, including a stored zero on a dry face.
4. **Hinge tables sized once.** `Hinges::new` grew its five cumulative tables one value at a time; they are now allocated at their final size.
5. **Only conducting faces in Newton's flux.** Newton's residual summed `w (η_a − η_b)` over every face, dry ones (`w = 0`) included, in every iteration. A dry face adds a zero flux and a zero to the tolerance's scale, and on Exton_2D most faces are dry, so the sum now runs over the faces with `w > 0` only.

## Results

Callgrind instruction counts for 6 Exton_2D steps from the snapshot at t = 4,200 s:

| build | instructions in `step` |
|---|---|
| main after PR 87 | 9.54 × 10⁹ |
| with changes 1 to 4 | 8.77 × 10⁹ |
| with changes 1 to 5 | 8.08 × 10⁹ |

That is 15.3 % fewer instructions in `step`. `memcpy` fell from 0.79 × 10⁹ to 0.59 × 10⁹ instructions over the whole run.

**Identity.**
- After 20 and after 80 steps from the snapshot, the final state and the results CSV are byte-identical to main's.
- The quick gate passes 13/13, with every result file byte-identical.

## Where the step goes now

Of the 23,303 rows in Exton_2D's water-level system, about 2,266 are coupled to a neighbour in any linear solve (20 steps from the snapshot). A linear solve takes about 11 CG iterations on those rows, and multigrid never starts. Newton already solves a row with no conducting link on its own (spec 5.2.1, step 4) and skips it in its iteration. What remains sized by the whole system is:
- zeroing new vectors the size of the whole system (`calloc` 0.47 × 10⁹ instructions, from Newton and from `pcg`);
- `pcg`'s final residual over all rows.

Keeping these to the coupled rows, by reusing buffers and iterating over the coupled rows only, is the next change of implementation.

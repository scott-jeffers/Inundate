# Less rebuilding inside a step

Two changes of implementation only. Each gives results identical bit for bit.

1. **Culvert and depth-pump hinge tables.** Each culvert's inlet rating, and each depth pump's curve, becomes a table of hinges for its inlet's volume function. These tables depend only on the step length. They were rebuilt in every water-level solve of a step, for every culvert, whatever its regime. Now the step's first pass builds them, and its later pressure passes reuse them.
2. **Newton's matrix.** Each linear solve's matrix is `T` plus a diagonal. `T` was copied for every linear solve. Now one copy is kept for the whole solve, and only its diagonal is reset before each linear solve.

## Results

Callgrind instruction counts for 6 Exton_2D steps from the snapshot at t = 4,200 s:

| build | instructions in `step` |
|---|---|
| main after PR 86 | 10.40 × 10⁹ |
| with change 1 | 9.82 × 10⁹ |
| with changes 1 and 2 | 9.54 × 10⁹ |

That is 8.3 % fewer instructions in `step`.

**Identity.**
- After 80 steps from the snapshot, the final state file is byte-identical to main's.
- The quick gate passes 13/13, with every result file byte-identical.
- `diagonal_set_in_place_matches_a_fresh_copy` checks the in-place diagonal against `with_added_diagonal`, bit for bit.

## What is left

`newton::solve` is now 69 % of a step's instructions:
- the conjugate gradient, 27 % of the step;
- evaluating the volume functions (`VolumeFn::vpq`, `volume`) and their slopes, most of the rest.

# Matrix patterns kept per group, and culvert hinges built on demand

Two changes of implementation only. Each gives results identical bit for bit.

1. **Matrix patterns by hash.** `CsrBuilder` sorts a matrix's entry positions once, and later builds with the same positions reuse that order. It used to keep the last 4 patterns. Since each group of connected volumes is solved on its own (spec 5.2.1, step 4), a solve on Exton_2D has about 140 groups, each with its own pattern, so almost every build sorted again. The builder now keeps up to 2,048 patterns, found by a multiplicative hash of the positions and then compared in full. When the limit is reached it drops them all and finds them again as they recur. In 6 steps from the snapshot it built 197 patterns, and every other build reused one.
2. **Culvert and depth-pump hinges on demand.** Each culvert's inlet rating, a table of about 1,800 points, became hinges for every culvert at the start of every step. Now each is built the first time a pass needs it: a culvert under inlet control, or a pump that runs. Later passes of the step still reuse it. Caching across steps does not pay: on Exton_2D the step is Courant-limited in 3,110 of 3,296 steps, so its length changes almost every step.

## Results

Callgrind instruction counts for 6 Exton_2D steps from the snapshot at t = 4,200 s, one thread:

| build | instructions in `step` | in `CsrBuilder::build` |
|---|---|---|
| main after PR 90 | 5.43 × 10⁹ | 0.78 × 10⁹ |
| with change 1 | 4.95 × 10⁹ | 0.29 × 10⁹ |
| with changes 1 and 2 | 4.87 × 10⁹ | 0.29 × 10⁹ |

That is 10.4 % fewer instructions in `step`. Most culverts are under inlet control in this window, so change 2 saves only 0.08 × 10⁹.

**Identity.**
- After 6 and after 80 steps from the snapshot, the results CSV and final state are byte-identical to main's.
- The quick gate passes 13/13, with no observed value changed and every result file byte-identical.
- `builder_matches_from_entries` still checks the builder against `from_entries` bit for bit, including a pattern that returns after others.

**The full 2-hour Exton_2D storm** (default threads, 4 on this machine) writes a results file byte-identical to main's after PR 90, in 699.5 s of wall time, against 698.4 s. Both changes save work inside the group solves, which already run on 4 threads, so the run's wall time does not move. The saving shows on one thread, and in total CPU time. What bounds the wall time now is the part of the step that runs on one thread: building the system and updating links in `solve_links`, outside `newton::solve`.

# Plain Newton starts dry volumes at their bed (spec 5.2.1, step 2a)

**Change.** The plain Newton phase now starts each connected volume at `max(start, bed)`. Before, a volume left below its bed by the previous solve started there. Below the bed `V`'s slope is zero, so the first Newton step learned nothing about the storage that arriving water fills. The step was clamped at the bed, and only the second step used the plan area.

**Why.** Each Bellinge step runs four solves: two structure passes (spec 6.1) times two pressure passes (spec 4.2). A debug trace of the warm-started solves on the dry snapshot showed that the second Newton step always had the same worst volume: a volume that had started 1.2 cm below its bed and was still there, with an unchanged residual of 0.0395 m³. Each warm solve took 4 linear solves, one of them spent reaching the bed.

**Result.** Bellinge fast-loop snapshots (`inundate bench`), main 82f6f93 against this change:

| snapshot | span | linear solves | CG iterations |
|---|---|---|---|
| dry | 60 s | 355 → 341 (−4 %) | 2,788 → 2,708 |
| rising | 20 s | 232 → 220 (−5 %) | 1,956 → 1,899 |
| peak | 15 s | 417 → 355 (−15 %) | 2,947 → 2,525 |

In the fast loop (`scripts/fastloop/fastloop.sh`, against main e77d413) the work ratios are 1.19x, 2.19x and 3.14x, against 1.15x, 2.13x and 2.98x for main 82f6f93. That is 4 %, 3 % and 5 % less CG work over the fast loop's longer spans. Final depths agree with main to within 1.1 × 10⁻¹³ m (maximum over nodes, `compare_state.py`). This is a starting guess, not a change to the system or to the final test. All workspace tests pass, and the gate passes 13/13.

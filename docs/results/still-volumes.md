# Still volumes and quiet faces left out of each solve

## What was measured

After PR 93, scratch counters in the water-level solve on Exton_2D (80 steps from the t = 4,200 s snapshot) showed, in a typical solve:

| | all | live |
|---|---|---|
| volumes | 23,303 | about 2,300 connected, plus about 55 isolated volumes holding water |
| links (edges passed to the solve) | 44,659 | about 2,260 conducting |

About 21,000 volumes were still: no conducting link, `b_i = 0`, and a level at or below the bed. Yet every solve, and there are about ten per step, looped over all volumes and all links. That covered the setup of each link's coefficients, the explicit-outflow limiter, the right-hand side and edges, the new flows, and the solver's own checks, grouping and scalar solves.

A callgrind profile of 6 steps (1 thread, counting only inside `step`) gave 4.25 × 10⁹ instructions, 1.7 × 10⁹ of them in `solve_links` outside the solver.

## What changed

- **Still volumes.** `newton::solve_with_beds` runs the same input checks as `solve`, then drops every still volume and calls `solve` on the rest. Each volume's bed is read from a table built once per step, so a still volume's geometry is not touched. The volumes left keep their order, and their conducting links and anchors keep theirs. The groups, their numbering and each group's system are therefore unchanged, and so are the levels, statistics and errors, bit for bit. An infeasible volume is reported by its index in the whole system.
- **Quiet faces.** In `solve_links`, a face whose time-`n` flow, explicit term and conductance are all `+0.0` (by bit pattern) is skipped by the per-link loops. Every face has a tangent regime, so such a face adds exact zeros to the limiter, the right-hand side and the flows, plus a dead edge that the solve ignores. The loops that only concern conduits and structures (regime changes, closed links, transfers, Exact-regime outflow terms) now run over those alone.
- The Newton start, which kept a volume's time-`n` level unless the previous solve left water above its bed, reads the same bed table.

SPEC 5.2.1 step 4 records this.

## Checks

- `still_volumes_leave_the_solve_bit_for_bit` compares `solve_with_beds` with `solve` on 12 random systems at 1 and 4 threads: levels by bit pattern, statistics and errors. The systems cover no network, one network among still cells (the reduced system is then a single group), several networks, wet isolated cells, dead links touching still cells, anchors, beds below the true bed, and an infeasible cell.
- The 80-step final states at 1 and 4 threads, and the results file, are byte-identical to main's.
- The full 2-hour results file is byte-identical to main's. The mass error is the same, 4.553 × 10⁻⁵ m³, and so are the solve counts.
- The verification gate gives the same value for every criterion: 13/13 expected passes, with the known failures B-EXTRAN-001 and A1F-010.
- Workspace tests, clippy and fmt pass.

## Timing

| | main after PR 93 | this change |
|---|---|---|
| instructions inside `step`, 6 steps, 1 thread (callgrind) | 4.25 × 10⁹ | 2.99 × 10⁹ |
| 80 steps from the snapshot, 4 threads, 5 alternating runs each: mean (min) | 6.72 s (6.07 s) | 5.37 s (4.69 s) |
| full 2-hour Exton_2D storm, 4 threads, wall | 403.5 s | 373.8 s |

The 2-hour gain is smaller than the 80-step window's: the window is mid-storm, where the solver's share is larger. Wall time on this machine varies by up to 25 % between runs; the instruction count does not.

The still-volume part alone saved about 5 % of instructions and no wall time measurable through that noise. It is kept because the quiet-face loops and the solver together make up the measured gain, and because it removes the solver's work on dry cells, which grows with the grid, not with the wet area.

## Next

The time-`n` face loop in `step_once` still visits every face once per step. The per-solve copies of the link coefficients (`big_g`, `c`, `q_old`, `θ`, ends) are still full length.

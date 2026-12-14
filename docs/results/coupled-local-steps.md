# Local Newton steps in coupled runs (spec 5.1, 5.2.1 step 2a)

**On a Bellinge 1D/2D storm window, Inundate's coupled run now takes 74 s instead of 171 s, with the same solves and re-solves and levels within 2.2 × 10⁻⁹ m. Inside each water-level solve, plain Newton now moves only the volumes still away from the solution and their neighbours, a few thousand of 28,000, and the multigrid preconditioner is kept between the solve's linear solves.**

## Why

A trace of the plain Newton phase on the Bellinge 1D/2D coupled model (28,053 volumes in one group) showed that after a solve's first step, and from the start of every re-solve (pressure, pass B, regime), only 140 to 750 volumes fail their tolerance and about 1,100 to 1,600 exceed a residual ratio of 10⁻³. The rest of the surface already satisfies its equations. Yet each Newton step solved, and each residual pass evaluated, all 28,053 rows. A callgrind profile of 5 steps put 69 % of the instructions in the linear solver: 17.5 % in building a multigrid hierarchy for every linear solve, 21 % in the Jacobi iterations before it, and 12 % in the V-cycles.

## The change

- **Local steps** (spec 5.2.1, step 2a). In a system of at least 4,096 volumes, a step moves only the rows with a residual ratio above 10⁻³ and their direct neighbours, when they are at most a quarter of the system, by solving the Newton matrix's principal submatrix on them. Only the rows that moved and their neighbours have their flux and residual recomputed, term by term in the whole-system order, so the other rows' residuals are exact. A local step that fails to lower the largest ratio is followed by a whole-system step. The final test is unchanged.
- **Kept multigrid** (spec 5.1). The hierarchy is built once per water-level solve and reused by its later linear solves on the same coupled rows, after their 30 Jacobi iterations. Nothing is kept between solves.
- **Work report.** `inundate` prints how many plain Newton linear solves were local.

## Bellinge 1D/2D storm window

OpenSWMM 6's Bellinge example converted by `scripts/openswmm2d.py ... mesh ... --runoff inundate` (`bellinge-1d2d.md`), resumed from its state at 9,000 s (2.5 h, the storm's rise) for 300 s. One run each on an idle 4-CPU container, one at a time.

| build | wall | steps | solves | linear solves (local) | CG iterations |
| :--- | ---: | ---: | ---: | ---: | ---: |
| main (`960a60d`) | 170.5 s | 128 | 808 | 7,006 (0) | 92,041 |
| kept multigrid only | 153.2 s | 128 | 808 | 7,006 (0) | 92,249 |
| local steps and kept multigrid | 74.2 s | 128 | 808 | 10,263 | 5,777 |

- The solves and re-solves are the same: 152 pressure, 176 regime and 352 pass B. No solve fell back to the nested iteration.
- Levels against main over every node and cell at every output: largest difference 2.2 × 10⁻⁹ m, 99th percentile 1.0 × 10⁻¹² m. Flows: largest 1.4 × 10⁻¹⁰ m³/s.
- Mass error 4.0 × 10⁻⁷ m³ against main's 4.3 × 10⁻⁷ m³.
- A first version that held all other rows fixed and ended the phase when a local step stalled sent many solves to the nested iteration and was slower (286 s). Going on with a whole-system step fixed that. Two rings of neighbours made the active set 8,000 to 9,500 rows, above the quarter, so one ring is used.

## Unchanged

- Systems under 4,096 volumes take the same steps as before. The Bellinge pipes-only run (`network.inp`, 6 h, 1,020 nodes) writes a byte-identical results file.
- `cargo test` for `inundate-hydraulics`, `inundate-linalg` and `inundate-io` passes; the new test `local_steps_reach_the_nested_solution_on_a_large_system` compares local steps with the nested iteration on an 80 × 60 grid.

## Not measured

The full 6-hour Bellinge run and Exton_2D's 2 hours were started and stopped before they finished, at the owner's request to stop long runs. Only the storm window above is measured.

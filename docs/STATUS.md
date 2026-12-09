# Status and handoff (2026-12-09)

Where the engine stands, what is open, and what needs the owner. Numbers come from `docs/results/`; re-derive them with `scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d`.

## Pull requests (merge in order; each is stacked on the previous)

| PR | Branch | Contents |
| :--- | :--- | :--- |
| #1 | `stage0-design-spec` | Design spec |
| #2 | `stage1a-core` | Volume functions, nested Newton, time step, structures, first 2D model |
| #3 | `stage2b-coupling` | 1D–2D coupling in one solve; A12-010/011/012 |
| #4 | `stage1b-swmm-inp` | EPA SWMM `.inp` input, sections, flooding, conduit splitting; EXTRAN measured |
| #5 | `stage2a-surface-boundaries` | 2D inflow and held-level edges; A2A-010 |
| #6 | `stage2a-strips` | 1D cases as one-cell strips; A1F cases |
| #7 | `stage2a-edge-hydrographs` | Hydrograph inflow over part of an edge; EA Test 4 |

Experiments, not for merge: `experiment/normal-flow-limit`, `experiment/stelling-duinmeijer`.

## Benchmark1D2D (its own scorer)

| Result | Cases |
| :--- | :--- |
| Pass | A1D-001…005, A2A-001, A2A-010, A12-010, A12-011, A12-012, A1F-001, A1F-043, A2C-EA4 |
| Accurate, not verified (convergence) | A1F-040 (fails; face damping) |
| Fail | B-EXTRAN-001 (parity with SWMM 5.2.4), A1F-010 (dry-bed dam break) |
| Not run | A12-001 (needs the rig model), EA tests 1, 2 and 5 (terrain to fetch), field cases |

benchmark1d2d#20 (merged) fixed a scorer bug that hid exchange flows (A12-010 needs it). benchmark1d2d#22 states A2A-010's outlet depth exactly (0.748324 m, issue #21); with it A2A-010 converges at order 1.01 and is in the gate.

The gate is `scripts/check_scorecards.py`, run at the end of `scripts/score_benchmark1d2d.sh`: every expected case must be marked **verified** on its scorecard (accurate, and convergent where the case tests convergence). Note that the scorer prints one convergence order on the command line and records a regression estimate with a confidence interval on the scorecard; the scorecard's verdict is the one the gate uses.

## Open technical questions, in priority order

1. **2D advection.** The damped face scheme leaves an O(1) error in subcritical accelerating flow (A1F-040). Every consistent undamped form tried makes the near-critical sheet below a surcharging manhole oscillate (A12-010), and the dry-bed front lags (A1F-010). See `results/stage2a-1d-cases.md` and `results/experiment-stelling-duinmeijer.md`.
2. **SWMM parity.** One link per long, steep conduit with mean-depth areas oscillates and admits a second state; splitting fixes it but cannot match SWMM's numerical diffusion. Decide what parity means for Inundate (`results/stage1b-extran.md`).
3. **θ < 1** remains behind `experimental_theta`.

## Owner actions

- Install `ci/github-workflow-ci.yml` (the app cannot write workflow files).
- Review and merge #1 → #6.
- Decide the three questions above.

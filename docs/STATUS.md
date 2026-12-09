# Status and handoff (2026-12-09)

Where the engine stands, what is open, and what needs the owner. Numbers come from `docs/results/`; re-derive them with `scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d`.

## Pull requests

The staged pull requests #1 to #9 are merged, and CI (`.github/workflows/ci.yml`) is installed: every pull request runs the unit tests on Linux, Windows and macOS and the Benchmark1D2D gate below.

The independent review of 2026-12-09 filed issues #10 to #19. Open pull requests and issues on GitHub are the current list; this file does not track them.

Experiments, not for merge: `experiment/normal-flow-limit`, `experiment/stelling-duinmeijer`.

## Benchmark1D2D (its own scorer)

| Result | Cases |
| :--- | :--- |
| Pass | A1D-001…005, A2A-001, A2A-010, A12-010, A12-011, A12-012, A1F-001, A1F-040, A1F-043, A2C-EA4 |
| Accurate, not verified (convergence) | A1F-010 (dry-bed dam break: order 0.79, interval 0.72 to 0.86 against 0.8) |
| Fail | B-EXTRAN-001 (parity with SWMM 5.2.4) |
| Not run | A12-001 (needs the rig model), EA tests 1, 2 and 5 (terrain to fetch), field cases |

benchmark1d2d#20 (merged) fixed a scorer bug that hid exchange flows (A12-010 needs it). benchmark1d2d#22 states A2A-010's outlet depth exactly (0.748324 m, issue #21); with it A2A-010 converges at order 1.01 and is in the gate.

The gate is `scripts/check_scorecards.py`, run at the end of `scripts/score_benchmark1d2d.sh`: every expected case must be marked **verified** on its scorecard (accurate, and convergent where the case tests convergence). Note that the scorer prints one convergence order on the command line and records a regression estimate with a confidence interval on the scorecard; the scorecard's verdict is the one the gate uses.

## Open technical questions, in priority order

1. **2D advection (decided 2026-12-09).** Stelling–Duinmeijer, with the cross terms, is the default for 2D faces (`results/stage2a-sd-default.md`); `--damped-advection` keeps the former scheme. A12-010's oscillation was the per-face Courant limit (`results/stage2a-cell-courant.md`). Open: A1F-010's convergence verdict.
2. **SWMM parity (decided 2026-12-09).** Conduits are split at 150 m by default (`results/stage1b-extran.md`). Next: a swmm5 compatibility mode with SWMM's one link per conduit and its rules.
3. **θ < 1 (decided 2026-12-09).** To become a supported option (0.55 to 1, default 1), with time-refinement evidence; until then behind `experimental_theta`.

## Owner actions

- None open from the three questions above; see the open pull requests.

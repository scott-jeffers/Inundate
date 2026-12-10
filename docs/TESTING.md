# How changes are tested

This is the order in which a change to the engine is tested. Each tier is fast enough to run on every idea that reaches it. A change goes to the next tier only after it passes the one before. The aim is minutes from idea to verdict. Nobody waits on long model runs to find out whether an idea works.

| Tier | What | Time (4 CPUs) | Runs on |
| :--- | :--- | ---: | :--- |
| 0 | Measure first: a profile or the solver's work counts | varies | each line of attack |
| 1 | Fast loop (`scripts/fastloop/`) | about 40 s | every idea |
| 2 | Unit tests, clippy, fmt | about 30 s | every idea that passes tier 1 |
| 3 | Quick gate: `SKIP_SLOW=1 scripts/score_benchmark1d2d.sh` | about 50 s | every commit |
| 4 | Pull request: CI on three systems, Lean proofs, quick gate; EA Test 4 locally | about 16 min, in the background | every pull request |
| 5 | Whole storms scored against measured data (`scripts/bellinge/`) | hours | milestones only |

Times were measured on 2026-12-10 on a 4-CPU machine: unit tests 29 s, quick gate 50 s (111 s when it ran serially), EA Test 4 965 s.

## Tier 0: measure before changing anything

Start from where the time goes, not from a guess.

- `valgrind --tool=callgrind` on a short `inundate bench` span gives the share of each function.
- `inundate bench` prints the solver's work for the span: water-level solves, outer Newton iterations, linear solves and conjugate-gradient iterations. These counts are exact and repeatable.

Write the hypothesis down, for example "each solve restarts the outer iteration from the bed, so outer iterations per solve are 6.6 mid-storm". Then the loop can confirm or refute it.

## Tier 1: the fast loop

`scripts/fastloop/fastloop.sh BIN LABEL [flags]` runs short spans from saved states of a real network (Bellinge, a dry, a rising and a surcharged moment), and reports speed, solver work, identity with main and accuracy. See `scripts/fastloop/README.md`. Decide with these rules:

- **Wall-clock speed is noisy.** The same build has scored between 0.68x and 1.22x against itself on a cloud machine, whose CPU speed varies from minute to minute. The **work** column is exact. Judge a change that targets iteration counts by work. Judge any other change by speed only when it holds over `REPEAT=5` and again in a second run, and say in the pull request that it is a timing result.
- **A change meant to leave results alone** must show `identical: yes` on every case.
- **A change that moves results only at solver tolerance** (a different iteration path to the same tolerance) must show `vs main p99` (a water-depth difference) below about 10⁻⁹ m. The pull request must say so.
- **A change to the method** (step size, scheme, tolerance) must show how far it moves results (`vs main p99`), and whether it moves them towards the converged run (`vs tight p99` falls) or away from it. It then needs tier 5 before it becomes a default.
- **Any `FAIL` rejects the change.** The build could not run a span that main runs.

Rebuild the references (`FASTLOOP_REF=1`) whenever main's results change, so that `identical` and `speedup` compare against main as it stands. `ref/LABEL` names the build the references came from, and `log.csv` keeps every run.

## Tiers 2 and 3: unit tests and the quick gate

`cargo test --workspace --release`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo fmt --all --check`, then `SKIP_SLOW=1 scripts/score_benchmark1d2d.sh <benchmark1d2d> <out>`. The gate runs the Benchmark1D2D cases in parallel (`JOBS`, default the number of CPUs). It fails unless every expected pass passes. For a change that moves results, compare the scorecards with main's case by case, and list every number that changed in the pull request.

## Tier 4: the pull request

CI runs the unit tests on Linux, macOS and Windows, the Lean proofs, and the quick gate. EA Test 4 (80,000 cells, 16 minutes on its own) runs only without `SKIP_SLOW`. Run it locally in the background for any change to the 2D path or the solvers, and report its scorecard in the pull request. A change to the method updates `docs/design/SPEC.md` in the same pull request.

## Tier 5: real storms

A milestone, not a test of each idea: whole events from the Bellinge network run in both Inundate and EPA SWMM, scored against measured levels and flows (`scripts/bellinge/README.md`). Run it when a tier-1 method change is to become a default, and when a set of changes adds up to a release.

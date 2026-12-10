# A conduit film sets no Courant limit (spec 4.4)

**A conduit whose mean depth is under `SD_FILM_DEPTH` (1e-8 m) no longer limits the time step, and the Courant check no longer refuses a step because of it. The Bellinge run that stopped at t = 94,068 s now has nothing to stop it at that conduit.** Every Benchmark1D2D output is byte-identical to `main`.

- **Inundate:** branch `conduit-velocity-floor`, at the commit that last changed this file, on `main` at `84c672c`. Release build, default settings.
- **Benchmark1D2D:** `0f10e14`, its own scorer, through `scripts/score_benchmark1d2d.sh` with `SKIP_SLOW=1`. The gate passes 13/13, with the known failures B-EXTRAN-001 and A1F-010.
- **Found by** the Bellinge real-network shakedown (DTU dataset, CC BY 4.0), on its event of 2020-08-26.

## The defect

On `main`, the default engine stopped the 30-hour event at t = 94,068 s. The step fell to 2.8e-9 s, and then the check refused it: "advective Courant number 5.386 exceeds 1". The conduit was G72F637_G72K634_l1, a CIRCULAR 0.2 m pipe, 34.8 m long, falling 1.19 m to a free drop. Its upstream end held a film 3.2e-13 m deep carrying 2.6e-9 m³/s, and its downstream node was below its outlet. `stable_dt` and the check in `step` both took the conduit's speed as `Q/A` at the mean depth: 7e10 m/s.

That speed meant nothing. Conduit advection is already off below `SD_FILM_DEPTH` (spec 4.3, upwind form), so there was no explicit advection to keep stable. Only the time-step control still counted the conduit. 2D faces had never counted films.

## The fix

- `stable_dt` and the Courant check in `step` count a conduit only where its mean depth reaches `SD_FILM_DEPTH`: where it advects.
- The Stage 1a form (`EndAreas`) now also carries no advection below that depth. Before, only the upwind form had the rule. This keeps the two forms the same where the check no longer looks.
- Friction is unchanged. Its `|u|` is still unbounded on a film, but friction is implicit: a large `|u|` only damps the film's flow.

## Evidence

**Test** (`crates/inundate-hydraulics/tests/step.rs`, `a_conduit_film_does_not_limit_the_time_step`). It builds the Bellinge conduit and its two nodes with the film and flow above, for both advection forms. `stable_dt` must set no limit. Sixty 1 s steps must all run, none of them shortened. The volume must hold to the solver's tolerance (1e-12 m³ here), and the flow must stay finite and no larger than at the start. On `main` the test fails at `stable_dt`.

**Gate.** Every CSV written by the benchmark script is byte-identical to `main` at `84c672c`, and so are the scores. No benchmark case has a conduit film that set its time step. The unit tests, clippy and `cargo fmt` pass.

# B-RTC-001: pump-station rules against EPA SWMM 5.2.4 (17 Dec 2026)

Benchmark1D2D B-RTC-001 has 90 nodes and two pump stations switched by IF/THEN rules on wet-well depth. It is scored against EPA SWMM 5.2.4 with tight parity bands:
- every node's peak depth within 2 %;
- every link's volume within 2 %;
- every flow peak within 120 s.

It has been in the CI pin since the pin moved to `8f21859` (PR 196). The gate now runs it as a **known failure**: `scripts/check_scorecards.py` lists it in `KNOWN_FAILING`, so it is scored on every run but cannot fail the gate. The case's own README records that the official EPA SWMM 5.2.4 binaries fail it too. Against the reference build they show −3.7 % peak depth at `Out_U435`, and a flow peak at `Ref_U435` moved by 92,400 s because two near-equal pump-cycle peaks swap order.

Earlier work: `inp-losses.md`, `inp-ponding-dummy.md`.

## Fixed here: the pipe below the pump station alternated

`U435`'s pumps deliver into `Out_U435`, a junction with no plan area of its own. From there `fictive_conduit` (0.3 m, 10 m long) falls 8.7 m into node `1`, a sump whose DUMMY link carries everything on. On main, the report steps alternated:
- an empty `Out_U435` with the pipe at 0.144 m³/s, twice the pumped 0.072;
- a 0.32 m `Out_U435` with the pipe carrying nothing.

EPA SWMM stands steady at 0.19 m and 0.072 m³/s.

A small deck reproduces it (`crates/inundate-io/tests/decks/overfall_into_junction.inp`): the same junction, pipe and sump, with 0.072 m³/s in. It alternates the same way on main. It is steady with `--dt-max 7`, and also when the sump is an outfall instead. The step-error control (spec 4.4) allows steps up to 30 s, and it was the Courant limit that failed to bind. A step that drained the junction left the pipe on a film, and a film sets no Courant limit. The next step, 10 s or more, then drained the refilled junction past empty.

**Change (spec 4.4, `StepOptions::reachable_courant`, default on).** In `stable_dt`, a conduit that carries no flow, or carries it on a film, now still bounds the step:
- by its flow over its area at critical depth, where it has a flow;
- where water stands at either end above its invert, by `C L / √(g A_c/T_c)` at two thirds of that depth, the speed of that water entering at critical depth.

| | main | this change | EPA SWMM |
|---|---|---|---|
| Repro deck, `Out_U435` / pipe at report steps | 0 ↔ 0.322 m / 0.144 ↔ 0 m³/s | 0.11 m / 0.072 m³/s | |
| Repro deck, steps (Courant-limited) | 426 (199) | 526 (498) | |
| B-RTC-001 `fictive_conduit` volume | 5,296 m³ | 4,484 m³ | 4,636 m³ |
| B-RTC-001 `fictive_conduit` starts (flow from zero) | 269 | 104 | 1 |
| B-RTC-001 steps | 24,711 | 24,925 | |

The remaining 104 starts follow the 101 pump starts, because the pipe empties whenever the pumps stop. Before, the alternation added half again as much volume to the 30 s reports, because the 2× flow landed on report times. Drexel, Bellinge g71 and f74 and `overfall_chatter.inp` are byte-identical, because the new limit never binds there. A flow left on a drained pipe sets this limit only if its critical depth is at least 1 mm, so the Bellinge film test (2.6e-9 m³/s, critical depth 0.04 mm) still sets none. On the local gate (explicit surface, pin 8f21859) every scorecard is identical to main except A12-010, whose level errors move by under 1e-7 m (4.7e-8 to -2.8e-9 m and 1.0e-8 to -3.9e-8 m); its mass balance stays at 5e-11 m³ of 900 m³.

New test: `an_overfall_into_a_junction_is_steady_under_step_control` (`conduit_advection.rs`). It fails on main, with `Out_U435` at 0.32 m at 1,200 s.

## What still fails

The scorer's worst elements are unchanged:

| Criterion | Worst element | Value | Elements outside the band |
|---|---|---|---|
| peak depth | `Out_U435` | −75.4 % | 33 of 90 |
| link volume | 7523 | −22.3 % | 58 of 96 |
| peak timing | `fictive_conduit` | −100,500 s | |

- **`Out_U435`'s peak of 0.739 m in EPA SWMM** is a single 30 s report at a pump start (41,430 s). The reports either side read 0.058 m and 0.225 m, and the steady level is 0.19 m. Inundate peaks at 0.182 m. A spike of that kind is part of the reference itself, so it cannot be matched by a steadier scheme.
- **Upstream of the pump stations in the storm** (about 26,900 s, both wet wells full at 5.0 m and 5.1 m), several sewer nodes peak lower than in EPA SWMM: `R014418` 1.91 m against 2.90 m, `R014422` 1.96 against 2.85, `R009887` 2.14 against 2.57. The wet wells peak at the same depths and times, so the difference is in how the surcharged sewers behind them fill. That is the next thing to look at.
- **Pumps.** Pumped volumes are within 0 to 10 %. `U435_Psan_3` runs once in EPA SWMM (3.4 m³) and never in Inundate, and the first `U435` pump starts 300 s earlier in Inundate.

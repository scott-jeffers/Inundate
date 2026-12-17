# A free overfall from a small manhole: relaxing reversing pressure areas (17 Dec 2026)

## The fault

`crates/inundate-io/tests/decks/overfall_chatter.inp`: 0.15 m³/s enters manhole J0, which has no plan area of its own, and leaves through C0, a 10 m, 0.4 m pipe at 8 % that falls freely into a deep pit. At 1 s steps J0 stands at 0.143 m (EPA SWMM 5.2.4: 0.138 m). On main (`927cac9`) at fixed 5 s steps it alternated, step after step, between empty with C0 carrying 0.30 m³/s and 0.145 m with C0 carrying nothing. Under step-error control the run alternated at 3 to 5 s steps.

Each step reached the re-solve cap (8). Within a step, the passes of the pressure-area fixed point (spec 4.2) alternated: with the area of a wet pipe, the solve drained J0 far below its bed (levels 3 to 5 m under a 9.5 m bed); at those levels the pressure area is zero, so the next pass let J0 fill with no outflow; and so on. The step kept whichever pass the cap fell on. This is the same fault as the "dry-link chatter" found with DUMMY links (`inp-ponding-dummy.md`). The time-`n` dry test, the lagged friction and the depth of an emptied node's conduit were each tried first and were not the cause (below).

## The change (spec 4.2)

A conduit whose pressure area the passes move one way and then back is under-relaxed for the rest of the step: the next pass takes the mean of the area the last pass was solved with and the area at its levels. EPA SWMM 5 relaxes every iteration this way (`dynwave.c`, `OMEGA` = 0.5). Conduits whose areas the passes approach steadily are not relaxed, so their fixed point and their results do not change. The stopping test is unchanged.

## Results (this VM, 4 CPUs; times best of 3, same session)

Repro, J0 over the last 4 report times:

| Steps | main | relaxed |
| :--- | :--- | :--- |
| 1 s (controlled) | 0.143 m | 0.143 m |
| 3 s (controlled) | 0 / 0.146 m | 0.141 to 0.145 m |
| 4 s (controlled) | 0 / 0.186 m | 0.141 to 0.144 m |
| 5 s (controlled) | 0 / 0.153 / 0.039 m | 0.145 m |
| 5 s (fixed) | 0 (C0 0.30 m³/s) and 0.145 m (C0 0) in turn | 0.141 / 0.145 m, C0 within 3 % of the inflow |

Other decks:

| Deck | Pressure re-solves | Wall | Results |
| :--- | :--- | :--- | :--- |
| Drexel_Campus | 116 → 116 | 0.85 s → 0.85 s | byte-identical |
| Bellinge g71f060_2h | 71 → 71 | 0.16 s → 0.16 s | byte-identical |
| Bellinge f74f360_1h | 373 → 215 | 1.10 s → 1.11 s | see below |

On f74f360_1h, against a run at a quarter of the Courant number with 1 s steps at most:
- node depths p99 0.0152 → 0.0132 m;
- mean 0.00104 → 0.00076 m;
- largest error 0.674 → 0.157 m.

The largest error on main was the wet well G70F11P between 780 and 1,140 s. Main read 0.43 / 0.63 / 1.01 m where the reference has 0.68 / 0.18 / 0.67 m, and the relaxed run 0.67 / 0.22 / 0.73 m.

Benchmark1D2D gate (explicit surface, `SKIP_SLOW=1`): 21/21. The only scorecard that changed is A12-010's exchange flow error, 4.9e-8 → 4.7e-8 %.

## What was tried and not kept

On the same repro:
- Keeping an emptied node's conduit wet at its overfall depth softened the alternation but did not end it.
- Taking that conduit's depth at the pass's levels, under-relaxed, made the emptied step converge. The step after it still alternated.
- Taking friction at the step's own flow (a fixed point on `|Q|`) did not help either.

With the area relaxation in place, neither of the last two changed the result, so neither was kept.

## B-RTC-001 (benchmark head, not gated)

Its worst elements sit at the same kind of pipe (`fictive_conduit`, 10 m, falling 8.7 m from `Out_U435` into node `1`). It still fails its parity limits.

| Criterion | main | relaxed |
| :--- | :--- | :--- |
| Worst peak depth | node `1`, +71.6 % | `Out_U435`, −75.4 % |
| Worst link volume | 7523, −22.3 % | 7523, −22.3 % |
| Worst peak time | `fictive_conduit`, −101,340 s | `fictive_conduit`, −100,500 s |
| Pressure re-solves | 46,049 | 42,311 |

Why `Out_U435` now peaks low was not looked into.

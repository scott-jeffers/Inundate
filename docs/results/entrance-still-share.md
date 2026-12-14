# A continuous entrance for still water beside a feeder: tried, not adopted (2026-12-14)

**The entrance option (`--entrance`, spec 3.1) gives no entrance at any node that a conduit feeds. On a node where still water joins a feeder carrying a trickle, that switch turns off the still water's velocity-head loss. A continuous rule fixed this on a test deck. It was not adopted, because it put an entrance on every node that takes runoff and made the option 7.6 times slower on Drexel_Campus. Its drop is decided outside the implicit solve, so the step-error control shortened almost every step. It waits for the implicit entrance (spec 3.1, decision 7). The option stays off by default, so the default engine is unaffected.**

## The switch

Deck: `crates/inundate-io/tests/decks/surcharged_outlet.inp`. The lateral inflow enters M5, leaves by a full 0.6 m pipe, and the pipe from M4 carries next to nothing. The table gives M5 after 20 minutes, in metres.

| inflow | no entrance | `--entrance` (main) | expected with the velocity head |
| ---: | ---: | ---: | ---: |
| 0.85 m³/s | 1.113 | 1.113 to 1.120 | 1.574 |
| 0.95 m³/s | 1.400 | 1.971 to 1.975 | 1.975 |

At 0.85 m³/s the pipe from M4 fed M5 a trickle, so M5 had no entrance at all. At 0.95 m³/s it drained M5, so M5 had one.

## The rule tried

The still share of the water leaving a node is `φ = max(0, Q_out − Q_in) / Q_out` (1 where no conduit feeds it). The rule:

- an entrance wherever `φ > 0`;
- at the node energy `h + (1 − φ) u² / 2g`, with `u` the conduit's own speed, so the drop fades to none as `φ` goes to zero;
- the upstream momentum flux is always the node flux of spec 4.3.

With it, M5 stands at 1.574 m at 0.85 m³/s and at 1.975 m at 0.95 m³/s, both steady. The existing tests still pass: uniform chains have `φ = 0` at steady state.

## Why not adopted

Drexel_Campus, full deck with runoff, 30 h, `--entrance`:

| | main | continuous rule |
| :--- | ---: | ---: |
| steps | 6,444 | 20,237 |
| steps shortened by the error estimate | 4,742 | 20,168 |
| linear solves | 75,439 | 614,564 |
| wall time | 4.8 s | 36.9 s |
| depth difference from EPA SWMM 5.2.4, median / 99th percentile (ft) | 0.002 / 0.301 | 0.014 / 0.488 |

Runoff enters every Drexel manhole, so `φ > 0` almost everywhere, and every outlet pipe gets an entrance. Its drop follows `φ`, which changes from step to step with the flows at time `n`. The drop is fixed outside the implicit solve, so the error estimate shortens nearly every step.

EPA SWMM has no entrance loss, so moving away from it is expected with the option on. Being 7.6 times slower is not acceptable for an option meant to become the default.

The `φ` here also counts a falling level as still water. Counting only lateral inflow and surface exchange would need the step's sources in the node fluxes and in the reported depths. That would still put an entrance on every manhole that takes runoff.

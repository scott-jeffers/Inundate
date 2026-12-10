# A feeding conduit keeps its own momentum flux (spec 4.3)

## The defect

PR 69 (`node-flux-share.md`) gave each conduit at a node the share of `F = Q̄ |u|` that its flow was of its side's flow. Two parts of that rule were wrong.

- **A feeder left the node at the mixed speed.** `|u|` was the flow-weighted speed of all feeders, so a fast feeder joining a slow one was charged less momentum flux at its outlet than it carried. Its advection `σ Δt (F_to − F_from) / L` then accelerated it.
- **Water leaving over structures was ignored.** `Q̄` counted only conduits. At a storage drained mostly over weirs, `Q̄` was far below the inflow, which cut every feeder's flux further.

Found at storage G80F66Y on Bellinge E3 (2020-08-26), where the sensor showed a smooth rise and Inundate oscillated (`beyond-routing-step.md`).

- **The layout.** G80F66Y is a 4.95 m² storage. A slow 0.8 m pipe feeds it. Two 5 m transverse weirs drain it to G80F66X. A 4.13 m, 0.2 m pipe joins it to manhole G80F310, which an outlet drains at 0.01 m³/s.
- **What happened.** From 10.9 h, the short pipe ran back into G80F66Y at up to 0.25 m³/s (7.7 m/s).
  - At the G80F66Y end it was charged 0.56 m⁴/s² against its own 1.86 m⁴/s² (10.98 h, 1 s step).
  - It accelerated against an adverse head of up to 2.0 m.
  - G80F310 emptied from 2.3 m to 0.02 m in 15 s and refilled, again and again for about 20 minutes.
- **EPA SWMM** is smooth at both nodes.

## The change

- **A conduit that feeds its node passes its own `Q |u|` there.**
- **A conduit that drains a node fed by conduits takes `F_n |Q| / Q_out`.** Here `F_n = Σ Q_k |u_k|` over the feeders, and `Q_out` is the flow leaving through conduits and structures, flooding overflows included.
- **Single-valued chains.** A node with one feeder, one drain and no structure still has a single flux, `Q_in |u|`.

## Tests

- **Workspace tests:** all pass, including `a_pressurization_front_conserves_momentum` and the dead-end test of PR 69.
- **Two rejected intermediate rules:**
  - Each drain at its own flow times the mixed speed failed the pressurization front (Q 1.68 against 2.33). The flux at a one-in one-out node must be single-valued.
  - Feeders own, but the drain share counting conduits only, failed `reads_every_closed_and_tabulated_shape`. Its mass error was 1.76e-6 m³ against 1e-6, on a deck whose junctions flood, so the share has to count the flooding overflow.
- **Gate** (`SKIP_SLOW=1 scripts/score_benchmark1d2d.sh`): 13/13. A12-011's state error moved from −1.147e-3 to −1.154e-3, and A12-012's from 3.92e-4 to 4.13e-4, both within tolerance. The known failure B-EXTRAN-001 went from 5.331 % to 5.332 % in volume.

## G80F66Y and G80F310, E3, from the state at 10.6 h

Depth range of G80F310 in successive 4-minute windows from 10.87 h, 1 s step:

| build | range, m |
|---|---|
| main f5b2a0f | 1.84–2.19, 0.00–2.32, 0.21–2.37, 1.54–2.22, 1.47–2.21, 1.73–2.12, 1.84–1.97 |
| this change | 1.87–1.94, 1.94–1.97, 1.95–1.97, 1.94–1.95, 1.92–1.94, 1.89–1.93, 1.88–1.89 |

Whole-storm runs, G80F66Y between 10.6 h and 11.4 h (standard deviation of its one-minute changes; sensor 0.007 m, EPA SWMM 0.005 m):

| build | 1 s | 4 s |
|---|---|---|
| main f5b2a0f | 0.049 m | 0.020 m |
| this change | 0.008 m | 0.006 m |

The 1 s run on main had a 2.06 m spike there that scored as a better peak against the sensor (−0.14 m). Without the oscillation the peak error is −0.28 m at both steps. The sensor rises smoothly to 2.2 m by 12.5 h, where both engines sit near 1.82 m, so that gap is not from routing.

## Bellinge, whole storms (E3, E6, E7, default 4 s cap)

**Sensors** (`scripts/bellinge/score.py`, levels):

| event | median NSE, main | median NSE, this change | NSE better / worse |
|---|---|---|---|
| E3 | 0.775 | 0.776 | 8 / 3 |
| E6 | −2.019 | −1.957 | 12 / 0 |
| E7 | −0.854 | −0.855 | 9 / 3 |

**Node peaks against EPA SWMM** (`scripts/bellinge/peaks_vs_swmm.py`), p99 of |difference| and nodes more than 0.5 m apart:

| event | main | this change |
|---|---|---|
| E3 | 0.491 m, 10 | 0.514 m, 12 |
| E6 | 0.715 m, 20 | 0.718 m, 18 |
| E7 | 0.810 m, 34 | 0.811 m, 33 |

**Step dependence** (`scripts/bellinge/compare_depths.py`, 4 s against a 1 s run of the same build), peak difference, p99 and max over nodes:

| event | main | this change |
|---|---|---|
| E3 | 0.114, 0.602 m | 0.084, 0.290 m |
| E6 | 0.028, 0.053 m | 0.027, 0.053 m |
| E7 | 0.097, 0.486 m | 0.076, 0.493 m |

## Speed

- **Fast loop** (`scripts/fastloop/fastloop.sh`, against main e77d413), CG work ratio:
  - main f5b2a0f: dry 1.16, rising 2.20, peak 2.78
  - this change: dry 1.15, rising 2.13, peak 2.98
- **Steps on the peak snapshot:** 74 against 79.
- **Whole storms at 4 s, 3 at once:** E3 362 s, E6 304 s, E7 362 s. No same-batch comparison with main was run, so no speed claim is made.

# Steps beyond the routing step (`--beyond-routing-step`, spec 4.4)

**An EPA SWMM deck's `ROUTING_STEP` caps Inundate's step, as it caps EPA SWMM's own. On Bellinge that cap is 4 s, and most of a storm's steps sit at it. A new opt-in flag, `--beyond-routing-step`, lifts the cap so that `--dt-max` and the Courant limit alone set the step. The default is unchanged. With a 30 s cap the July 2021 storm takes 37 % fewer steps, and the August 2020 storm 27 % fewer. Against a 1 s reference, the 30 s runs are about as far off as the 4 s runs. Sensor scores are unchanged to within 0.004 in median NSE.**

- **Inundate:** branch `beyond-routing-step`, on PR 67 (`fused-volume`). Release build, default settings otherwise.
- **Events:** Bellinge E6 (2021-07-31) and E3 (2020-08-26), 30 hours each, Inundate-compatible decks (`scripts/bellinge/`). DTU data, CC BY 4.0, doi:10.11583/DTU.c.5029124.
- **Runs:** step caps of 4 s (the deck's routing step, today's behaviour), 15, 30 and 60 s (E6), 30 s (E3), and 1 s as a reference for both. Courant number 0.9 throughout, the default.
- **Machine:** a 4-CPU cloud container, with 2 to 4 runs at a time, so wall times compare only within a batch.

## Steps and time

| Event | Cap | Steps | Courant-limited | Wall time (batch) |
| :--- | ---: | ---: | ---: | ---: |
| E6 | 4 s | 30,534 | 8,039 | 327 s (2 runs at once) |
| E6 | 15 s | 19,225 | 18,810 | 247 s (3 at once) |
| E6 | 30 s | 19,140 | 19,127 | 245 s (3 at once) |
| E6 | 60 s | 19,277 | 19,275 | 242 s (3 at once) |
| E6 | 1 s | 108,324 | 1,140 | 722 s (4 at once) |
| E3 | 4 s | 31,411 | 11,588 | 358 s (4 at once) |
| E3 | 30 s | 22,933 | 22,931 | 329 s (4 at once) |
| E3 | 1 s | 108,000 | 0 | 794 s (4 at once) |

Above 4 s, the conduit Courant limit binds on almost every step: the mean step is 5.6 s on E6 and 4.7 s on E3, so caps beyond 15 s change nothing. A longer step costs more Newton work, so on E3 the wall time fell by only 8 % for 27 % fewer steps.

## Accuracy against the 1 s reference

Depths at all 1,020 nodes, every 60 s after the 4-hour warm-up (`scripts/bellinge/compare_depths.py`). For each node: the largest difference over time, the difference in its peak, and the RMS difference. The figures are the 99th percentile over nodes.

| Event | Cap | Largest difference | Peak difference | RMS difference |
| :--- | ---: | ---: | ---: | ---: |
| E6 | 4 s | 0.33 m | 0.033 m | 0.049 m |
| E6 | 30 s | 0.29 m | 0.031 m | 0.044 m |
| E3 | 4 s | 0.94 m | 0.230 m | 0.081 m |
| E3 | 30 s | 1.00 m | 0.238 m | 0.093 m |

The 4 s runs are not converged in the step at a few nodes. The largest differences, up to 2.6 m on E6 and 2.4 m on E3, are the same at 4 s and at 30 s:

- On E6, node G72F111 (at the head of a 0.15 m pipe) fills to 2.58 m in the 1 s run and stays empty at both 4 s and 30 s. The cause was the node momentum flux of spec 4.3, since changed (`node-flux-share.md`).
- On E3, nodes G72F640, G72F870 and G73F041 surcharge to 2.2–2.7 m at all three steps, but drain at different times: at 11.3 h, G72F640 is at 0.08 m in the 1 s run and 2.47 m in both others. G73F041 differs by more than 10 cm for 12 % of the event at 4 s.
- The pump wells (G80F13P, G70F11P) cycle out of phase between runs, because their pumps start and stop between steps (spec 6.1).

The 1 s run of E6 also delivers 9.4 m³ less to the outfalls than either (10,792.8 against 10,802.2 m³, of 11,185 m³ in).

## Against the sensors

`scripts/bellinge/score.py`, levels at 11 (E3) and 12 (E6) sensors:

| Event | Cap | Median level NSE | Median peak error |
| :--- | ---: | ---: | ---: |
| E3 | 4 s | 0.786 | 0.239 m |
| E3 | 30 s | 0.783 | 0.240 m |
| E6 | 4 s | −1.95 | 0.616 m |
| E6 | 30 s | −2.01 | 0.616 m |

E6 is the event where both engines score badly (`docs/results/bellinge-step-cost.md`), so it says little about accuracy.

## Conclusion

On this network, the routing-step cap buys no accuracy that the reference can see, and a 30 s cap saves a quarter to a third of the steps. The default stays as it is until a third event confirms this, and until the step dependence below is understood. The 4 s runs themselves differ from the 1 s reference by up to 0.23 m in peak depth at 1 % of nodes on E3, and at a few nodes they surcharge or drain at different times, or not at all. That is a separate finding, which needs its own study: on Bellinge, Inundate's results depend on the step at 4 s.

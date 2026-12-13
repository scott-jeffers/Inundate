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

## After the junction fix: three events (main f5b2a0f)

The study was repeated on main after PR 69 (`node-flux-share.md`), with a third event, E7 (2021-08-09), as the conclusion above asked. Same settings: Courant number 0.9, caps of 4 s (default), 30 s (`--beyond-routing-step --dt-max 30`) and 1 s (`--dt-max 1`) as the reference.

### Steps and time

Wall times compare only within a batch. E6 4 s and 30 s ran together (2 at once); E3 and E7 ran 4 at once.

| Event | Cap | Steps | Courant-limited | Wall time |
| :--- | ---: | ---: | ---: | ---: |
| E6 | 4 s | 30,359 | 7,825 | 300 s |
| E6 | 30 s | 19,429 | 19,417 | 245 s |
| E3 | 4 s | 31,382 | 11,532 | 370 s |
| E3 | 30 s | 23,561 | 23,559 | 343 s |
| E7 | 4 s | 36,254 | 10,754 | 379 s |
| E7 | 30 s | 24,912 | 24,904 | 342 s |

The 30 s cap saves 18 % of the wall time on E6, 7 % on E3 and 10 % on E7.

### Accuracy against the 1 s reference

99th percentile over nodes, after the 4-hour warm-up, as above:

| Event | Cap | Largest difference | Peak difference | RMS difference |
| :--- | ---: | ---: | ---: | ---: |
| E6 | 4 s | 0.21 m | 0.028 m | 0.045 m |
| E6 | 30 s | 0.23 m | 0.029 m | 0.040 m |
| E3 | 4 s | 0.55 m | 0.114 m | 0.063 m |
| E3 | 30 s | 0.52 m | 0.127 m | 0.058 m |
| E7 | 4 s | 0.38 m | 0.097 m | 0.044 m |
| E7 | 30 s | 0.41 m | 0.095 m | 0.048 m |

The junction fix removed most of the step dependence the first study found. On E6 the largest difference from the 1 s run fell from 2.58 m (G72F111) to 0.75 m, and the 99th percentile from 0.33 m to 0.21 m at 4 s. At every event, 30 s and 4 s are equally far from the reference.

### Against the sensors

| Event | Cap | Median level NSE | Median |peak error| |
| :--- | ---: | ---: | ---: |
| E3 | 1 s | 0.775 | 0.141 m |
| E3 | 4 s | 0.775 | 0.213 m |
| E3 | 30 s | 0.775 | 0.213 m |
| E6 | 1 s | −2.065 | 0.610 m |
| E6 | 4 s | −2.019 | 0.613 m |
| E6 | 30 s | −2.014 | 0.614 m |
| E7 | 1 s | −0.880 | 0.157 m |
| E7 | 4 s | −0.854 | 0.156 m |
| E7 | 30 s | −0.815 | 0.154 m |

The one sensor whose score depends on the step is G80F66Y on E3. Its peak error is −0.14 m at 1 s and −0.27 m at both 4 s and 30 s. That is not a better peak at 1 s. Between 10.6 h and 11.4 h the sensor rises smoothly from 1.63 m to 2.08 m. Inundate stays near 1.84 to 1.94 m and oscillates by up to 0.2 m from one minute to the next: the standard deviation of its one-minute changes is 0.049 m at 1 s and 0.020 m at 4 s and 30 s. EPA SWMM, at 0.005 m, is smooth. The 1 s "peak" of 2.06 m is one of those spikes. G80F66Y is a 4.95 m² storage with two 5 m transverse weirs to G80F66X and a 0.2 m pipe back, a stiff, partly submerged structure. The oscillation is a defect to study on its own, and it is larger at the shorter step.

### Conclusion

On three events, a 30 s cap gives the same accuracy as the 4 s routing step, against both the 1 s reference and the sensors, and saves 7 to 18 % of the wall time. Making it the default for `.inp` decks is a change to spec 4.4 and to EPA SWMM's meaning of `ROUTING_STEP`, so it is left to the owner. The larger open question is the oscillation at G80F66Y, which neither cap causes.

## Made the default (13 Dec 2026)

After the shallow-flow fixes (PRs 110 and 111, `drexel-empty-manholes.md`), lifting the cap became the default, with `--dt-max` at its default of 10 s. `--routing-step-cap` restores the cap, and `--swmm5` keeps it. Measured with main at PR 111:

| Model | capped at `ROUTING_STEP` | 10 s maximum (new default) |
|---|---|---|
| Drexel (5 s routing step), wall | 4.67 s | 2.46 s (1.9×; both medians of 3 with the machine shared with Bellinge runs) |
| Drexel, depth error against a 0.1 s run (p99 / max) | 0.0023 / 0.40 ft | 0.0055 / 0.56 ft |
| Bellinge E3 (4 s), steps / linear solves | 31,367 / 3,695,726 | 23,658 / 3,097,441 (−25 % / −16 %) |
| Bellinge E3, sensor means (NSE / RMSE / \|peak error\|) | 0.354 / 0.518 / 0.618 | 0.353 / 0.519 / 0.617 |
| Bellinge E6 (4 s), steps / linear solves | 30,423 / 2,920,660 | 20,244 / 2,345,356 (−33 % / −20 %) |
| Bellinge E6, sensor RMSE / \|peak error\| means | 0.592 / 0.900 | 0.592 / 0.900 |
| Benchmark1D2D quick gate | 13/13 | 13/13, every metric identical |

The largest sensor change is the pump well G80F13P's NSE (−0.220 → −0.235 on E3, −1.18 → −0.99 on E6): its pumps cycle out of phase between runs (above). Outflow changes by less than 0.01 %. On Drexel, the max error is at the storm peak (MH085, 42,900 s), where the 0.1 s reference has not converged either.

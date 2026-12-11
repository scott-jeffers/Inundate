# Conduit advection at every Froude number (spec 4.3)

## The defect

Inundate applied EPA SWMM's partial inertial damping to conduit advection whenever a deck said `INERTIAL_DAMPING PARTIAL`, which is EPA SWMM's default and is in every Bellinge deck. The damping factor falls from 1 at Froude 1/2 to 0 at Froude 1, so in supercritical flow a conduit had no advection at all. What is left is the local inertial equation (inertia, the level gradient and friction), which de Almeida and Bates (2013) find applicable only at low Froude numbers. In Inundate's steep pipes it oscillated.

Found while auditing the Bellinge nodes whose peaks differ most from EPA SWMM's. On E3, Inundate's G73F070 peaked at 1.02 m at 35,280 s, while EPA SWMM peaked at 0.39 m more than an hour later. A trace of every step showed the reach from G73F170 down to G73F030 sloshing:

- The reach is 0.6 to 0.7 m pipes at 1 to 2 % slopes, about 2.8 m/s and Froude 1.8.
- Manhole G73F080 filled from empty to 0.31 m and emptied again about every 2 minutes.
- The pipe below it swung between 0.03 and 0.41 m³/s. EPA SWMM carried a smooth 0.27 m³/s there.

The 1-minute reports alias this to a sawtooth.

## The change

Conduit advection keeps its full weight at every Froude number (`σ = 1`). The upwind node fluxes of spec 4.3 make advection stable without damping, as on 2D faces under Stelling and Duinmeijer.

A file's `INERTIAL_DAMPING` is now read only for the SWMM 5 compatibility mode (`--swmm5`), which still damps as EPA SWMM does. On the `.inp` test decks (`shapes_steady`, `controls`, `weirs`), `--swmm5` output is byte-identical to main. In the core engine, `--partial-damping` turns the damping back on for comparison. The run notes that the file's damping is not applied.

## Tests

- **New test** `full_advection_keeps_a_supercritical_chain_steady` (`crates/inundate-io/tests/conduit_advection.rs`). Its deck, `tests/decks/supercritical_chain.inp`, is shaped after the G73 reach: five 0.6 m pipes at 1 to 2 % between 1.167 m² shafts, then three 1.0 m pipes to a free outfall, with a steady 0.27 m³/s.
  - Over the second hour, damped flows swung between 0.001 and 0.65 m³/s.
  - With full advection, every conduit carries 0.270 m³/s, with a swing under 0.1 % of the inflow. The test checks both.
  - The same G73 reach cut from the Bellinge deck (16 nodes, steady 0.27 m³/s) behaves the same way. Damped, flows swing between 0.000 and 0.76 m³/s. With full advection, every conduit carries 0.270 m³/s.
- **All workspace tests pass.** Clippy is clean.
- **Gate:** 13/13 expected passes, against the gate run for PR 73. The criteria that changed:

| case | criterion | before | after | limit |
|---|---|---|---|---|
| A1D-001 | normal_depth | 6.27e-11 m | 6.56e-11 m | 0.01 m |
| A1D-002 | grade_line | 3.47e-10 m | 2.67e-10 m | 0.01 m |
| A1D-005 | pipe_flow | 1.124e-08 % | 1.134e-08 % | 0.5 % |
| A12-012 | surface_empty | 4.13e-4 | 4.37e-4 | 1.8 |

  A12-012's discharged volume and water balance and A1D-001's and A1D-002's pipe flows also moved, all by similar tiny amounts. No other criterion changed.

## Bellinge, whole storms

These are E3, E6 and E7 on the compat decks at the 4 s default, against main 04bdee0.

**Oscillation.** `scripts/bellinge/depth_reversals.py` counts, at each node, the 1-minute report times where the depth changes direction and both changes exceed 5 cm. This is counted after the 4 h warm-up.

| event | nodes with ≥ 10 reversals, main | this change | reversals in total, main | this change |
|---|---|---|---|---|
| E3 | 81 | 6 | 5,834 | 550 |
| E6 | 25 | 4 | 1,127 | 302 |
| E7 | 38 | 6 | 1,958 | 701 |

The remaining nodes are mostly pump wet wells (G70F11P, G80F13P, G71F12P) and the pump outlet G70F100. Their pumps switch on and off.

**Sensors** (`score.py`, 13 sensors × 3 events, 39 sensor-storms):
- NSE is better at 22 and worse at 9. Most changes are under 0.01.
- The largest changes:
  - E6 G71F05R_basin: −0.504 → −0.421
  - E6 G71F68Y_PS: −5.59 → −5.32
  - E7 G73F010: 0.079 → 0.013
  - E3 G73F010: 0.756 → 0.775
- |Peak error| is better at 6 and worse at 19, almost all by under 0.01 m. E3 G73F010 is worse by 0.038 m. E7 G73F010 is better by 0.051 m.

**Peaks against EPA SWMM.** EPA SWMM's default surcharge method (EXTRAN) is not a volume balance. A surcharged node's head moves by the flow imbalance over the summed head-derivatives of its links. A second EPA SWMM 5.2.4 run of the same decks with `SURCHARGE_METHOD SLOT` is a volume balance. It lowers most of the outliers to Inundate's values:

| event | nodes > 0.5 m apart: Inundate vs EXTRAN | Inundate vs SLOT | EXTRAN vs SLOT |
|---|---|---|---|
| E3 | 10 | 3 | 3 |
| E6 | 13 | 5 | 28 |
| E7 | 31 | 3 | 27 |

That table is for main. Examples:
- **E7 G70F379.** EXTRAN gives 2.91 m, SLOT 0.92 m and Inundate 1.11 m.
- **E7 G72F494.** EXTRAN gives 3.03 m, SLOT 2.02 m and Inundate 2.22 m.

With this change:

| event | p99 \|peak − SLOT\|, main | this change | nodes > 0.5 m from SLOT, main | this change |
|---|---|---|---|---|
| E3 | 0.282 m | 0.228 m | 3 | 1 |
| E6 | 0.443 m | 0.486 m | 5 | 9 |
| E7 | 0.336 m | 0.321 m | 3 | 4 |

The median and p90 of |peak − SLOT| fall on all three events.

**What this does not fix:**
- **G70F143 (E3, E6).** Inundate peaks at 3.2 to 3.4 m against SLOT's 1.9 to 2.4 m. Upstream, a 10 m pipe at a 40 % slope drains manhole G70F190 dry and carries all its inflow, 0.085 m³/s. EPA SWMM's normal-flow limit holds that pipe to 0.07 m³/s, and the rest goes down a second pipe. Physically the entrance controls that flow. Inundate has no inlet-control limit yet: that is the next item.
- **G70F100 (E3, E6, E7).** EPA SWMM's pumps G70F11Pp1 and p2 report flows up to 0.05 m³/s against a curve flat at 0.021 and 0.011 m³/s. EPA SWMM fills G70F100 from them; Inundate keeps to the curves.

**Speed:** the step count is unchanged to within 0.2 %: E3 31,359 → 31,407, E6 30,330 → 30,404 and E7 36,126 → 36,193. Wall time shows no measurable change.
- Run side by side (all six runs at once, on 4 cores), this change took 1,385, 1,215 and 1,437 s against main's 1,463, 1,273 and 1,456 s.
- Run separately, it took 4 to 10 % longer.
- On the fast-loop snapshots, the geometric-mean speed is 0.90x against 0.89x for main. Both are measured against main e77d413.

The results are byte-identical to the `INERTIAL_DAMPING NONE` deck runs on main.

## Reproduce

```bash
# storms (compat decks, runs in ~/data/bellinge/work/runs)
inundate run E3_2020-08-26_compat.inp --out E3_2020-08-26_ind_fa.csv
inundate run E3_2020-08-26_compat.inp --partial-damping --out E3_2020-08-26_ind_pd.csv
python3 scripts/bellinge/depth_reversals.py runs/E3_2020-08-26_ind_fa.csv runs/E3_2020-08-26_ind_pd.csv
python3 scripts/bellinge/score.py runs obs scripts/bellinge/events.csv score.csv 14400 fa
python3 scripts/bellinge/peaks_vs_swmm.py runs E3_2020-08-26 fa
# EPA SWMM 5.2.4 with the slot: copy the deck to slot/, add "SURCHARGE_METHOD SLOT" to
# [OPTIONS], run it with swmm-toolkit 0.17.0 to slot/E3_2020-08-26_swmm_compat.out, link the
# Inundate CSV into slot/, and run peaks_vs_swmm.py on slot/
```

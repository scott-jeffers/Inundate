# Each conduit takes its share of a node's momentum flux (spec 4.3)

_Superseded by `node-flux-feeders.md`: the share rule here was replaced, for feeders and for nodes drained by structures._

## The defect

In the upwind conduit advection (spec 4.3), a node that conduits both feed and drain has the momentum flux `F = Q̄ |u|`. Until this change every conduit at the node used the whole `F` at that end. Two things follow.

- A branch that carries no flow receives the through-flow's momentum flux. Its advection `σ Δt (F_to − F_from) / L` then pushes water into the branch as if the sewer's momentum turned into it.
- A node with two drains emits `2F` while receiving `F`, and a node with two feeders holds back each feeder with the whole `F`. The node does not conserve momentum flux.

Found on Bellinge storm E6 at a 1 s step (`beyond-routing-step.md`). Manhole G72F111 (invert 21.9 m) is a dead end, joined only by a 0.15 m pipe falling 0.4 m to G72K100 (invert 21.5 m), whose depth peaks at 0.39 m, so its level never reaches 21.9 m. From the state at 07:20 (t = 26,400 s), 600 one-second steps:

| build | G72F111 depth after 600 s |
|---|---|
| main e77d413 | 2.278 m |
| this change | 0 (level 3 mm under the invert, empty) |

`inundate bench E6_2021-07-31_compat.inp --state e6_7h20.state --for 600 --dt-max 1`. End-area advection and the local-inertial model also kept it empty.

## The change

Each conduit takes the share of `F` that its flow is of the flow on its side of the node: `F |Q_k| / Q_in` for a feeder, `F |Q_k| / Q_out` for a drain, at most `F`. The fluxes leaving the feeders, and those entering the drains, each sum to `F`. At a node with one feeder and one drain the share is exactly 1, so a chain of conduits is unchanged bit for bit.

## Tests

- New unit test `a_dead_end_branch_takes_no_through_flow_momentum` (`crates/inundate-hydraulics/tests/step.rs`). A 0.6 m sewer carries 0.2 m³/s past a junction; a 0.15 m branch falls 0.4 m from a dead-end manhole to the junction's invert, and starts with 1e-4 m³/s flowing up it. Over 1,200 one-second steps the earlier method stacked 1.64 m in the dead end; this change leaves it empty (under 1e-6 m).
- All workspace tests pass, including the near-critical chain, EXTRAN, A1D-005 and the random networks.
- Gate (`SKIP_SLOW=1 scripts/score_benchmark1d2d.sh`): 13/13 expected passes. The only metric that moved is B-EXTRAN-001's volume difference from EPA SWMM, a known failure, from 5.23 % to 5.33 %.

## Bellinge, whole storms

Storms E3 (2020-08-26) and E6 (2021-07-31), compat decks, default settings, against main with PRs 66 and 67 (`_ind_base4`). Peaks after the four-hour warm-up.

### Node peaks against EPA SWMM 5.2.4 (`scripts/bellinge/peaks_vs_swmm.py`)

EPA SWMM is not the truth, but it is an independent solver on the same deck, and it has no junction momentum transfer: each conduit's inertial term uses its own end areas.

| event | build | median | p90 | p99 | max | nodes over 0.5 m |
|---|---|---|---|---|---|---|
| E3 | main | 0.027 | 0.197 | 1.134 | 2.988 | 47 |
| E3 | this change | 0.026 | 0.125 | 0.491 | 1.058 | 10 |
| E6 | main | 0.020 | 0.316 | 1.349 | 2.061 | 62 |
| E6 | this change | 0.017 | 0.122 | 0.715 | 1.727 | 20 |

(|Inundate peak − SWMM peak| over 1,020 nodes, m.)

- On E3, main filled side manholes to their rims that EPA SWMM keeps under 0.4 m: G72F111 3.31 m (SWMM 0.32), G73F007 2.59 (0.09), G72F640 2.55 (0.07), G73F071 2.55 (0.09). This change gives 0.45, 0.14, 0.01 and 0.13. On E3, 99 node peaks fell by more than 0.1 m and 8 rose.
- On E6, main held back branches feeding the G60/G61 trunk: G61F160 peaked at 0.91 m (SWMM 2.97), G61F060 1.39 (2.87), G60O320 1.16 (2.61). This change gives 2.96, 2.96 and 2.61. On E6, 69 node peaks rose by more than 0.1 m and 40 fell.
- The largest remaining differences on E6 (G72R580, G72UD11, G72R570: about 1.4 to 1.7 m where SWMM has none) are the same in both builds, so they are not from this change.

### Sensors (`scripts/bellinge/score.py`)

The sensors are not at the nodes that moved, and they moved little, all slightly worse in NSE:

| event | median NSE, main | median NSE, this change | sensors better |
|---|---|---|---|
| E3 | 0.704 | 0.701 | 0 of 13 |
| E6 | −2.950 | −2.972 | 0 of 13 |

The largest drops were G73F010 on E3 (0.786 to 0.758, while its peak error improved from −0.109 m to −0.061 m) and G80F13P_PS on E6 (−0.943 to −1.066). On E3, peak errors improved at 7 of 13 sensors (by 0.5 to 4.8 cm), were within 1 cm at 5, and were 2.4 cm worse at the G71F05R basin. On E6 both builds score poorly in the same way, which `bellinge-step-cost.md` traced to the inputs (rain or runoff) for that cloudburst rather than to either engine's hydraulics.

### Speed

E6 ran in 322 s (PRs 66 and 67: 327 s, an earlier run on the same machine), so about the same. In the fast loop (`scripts/fastloop/fastloop.sh`, against main e77d413), the peak snapshot took 79 steps instead of 68 and 85 simulated seconds per second instead of 98, because the G60/G61 branches now carry their flow. The dry snapshot needed slightly less work (1.16x against 1.08x of e77d413's).

## Reproduce

```
inundate run E3_2020-08-26_compat.inp --out E3_2020-08-26_ind_nfshare.csv
python3 scripts/bellinge/peaks_vs_swmm.py RUNS E3_2020-08-26 base4 nfshare
python3 scripts/bellinge/score.py RUNS OBS scripts/bellinge/events.csv out.csv 14400 nfshare
python3 scripts/bellinge/compare_depths.py RUNS/E3_2020-08-26_ind_base4.csv RUNS/E3_2020-08-26_ind_nfshare.csv
```

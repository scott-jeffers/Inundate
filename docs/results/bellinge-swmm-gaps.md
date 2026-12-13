# Bellinge: where Inundate's node depths differ from EPA SWMM's

The QA/QC dashboard showed Inundate's node depths up to about 3 m below EPA SWMM's at surcharging nodes on OpenSWMM's bundled Bellinge example (storm of 29 June 2012). This note traces the largest differences. EPA SWMM is a second opinion here, not the truth.

## Inputs

- Inundate `main` after PR 99 (default settings, and `--swmm5`).
- EPA SWMM 5.2.4 (swmm-toolkit) on the same compat decks: `B2012_compat.inp` from `tools/qaqc/examples/bellinge.py`, and E3 (26 August 2020) from `scripts/bellinge`. OpenSWMM 6's 1D run of `B2012_compat.inp` gives EPA SWMM's continuity figures to the digit.
- Peaks compared with `scripts/bellinge/peaks_vs_swmm.py` (E3 after its 4-hour warm-up; 2012 over the whole 6 hours).

## EPA SWMM's own run quality

| | continuity error | steps not converging | flooding loss |
|---|---|---|---|
| E3 | 0.61 % | 32 % | 0.049 ha·m |
| 2012 | 4.10 % | 62 % | 0.088 ha·m |

With `LENGTHENING_STEP 0` and `MINIMUM_STEP 0.1` the 2012 run still had a 2.9 % continuity error and 49 % of steps not converging, and its peaks did not move towards Inundate's.

## Peak depths

| | median \|Δpeak\| | p99 | max | nodes over 0.5 m |
|---|---|---|---|---|
| E3, an older build (PR 64) | 0.027 m | 1.13 m | 2.99 m | 47 of 1,020 |
| E3, today | 0.005 m | 0.48 m | 0.69 m | 9 of 1,020 |
| 2012, today | 0.059 m | 1.60 m | 2.79 m | 182 of 1,020 |
| 2012, today, `--swmm5` (EPA SWMM's equations in Inundate) | 0.039 m | 1.77 m | 2.85 m | 202 of 1,020 |

On the 2012 storm, 181 nodes have EPA SWMM's peak more than 0.5 m above Inundate's. At 138 of them EPA SWMM is more than 0.25 m above Inundate's peak in at most 2 of its 360 one-minute reports: a spike, not a flood. Node G72F071 is the largest: EPA SWMM's depth is a few centimetres all storm, as Inundate's is, except for a jump to its full 3.06 m. Over time, the median node's RMS depth difference is 0.036 m (p99 0.32 m).

Inundate running EPA SWMM's own equations (`--swmm5`, every step converged) does not reproduce the spikes either, so they come from EPA SWMM's iteration, not its equations.

## The E3 cluster: EPA SWMM's surcharged nodes hold no water

The largest E3 differences that are not one-report spikes are a chain of 0.19 m pipes, G72F494 to G72F460, where EPA SWMM peaks 0.6 m higher and earlier. G72F494 is a head node (1.167 m² surface, 3.03 m deep) fed only by its lateral inflow:

| t (s) | EPA SWMM depth | inflow | outflow | Inundate depth | outflow |
|---|---|---|---|---|---|
| 36,240 | 0.25 m | 19.7 L/s | 19.7 L/s | 0.78 m | 21.1 L/s |
| 36,300 | 0.22 m | 19.1 L/s | 19.1 L/s | 0.71 m | 20.6 L/s |
| 36,360 | 1.49 m | 24.0 L/s | 23.9 L/s | 0.73 m | 22.2 L/s |
| 36,420 | 3.03 m (floods) | 34.9 L/s | 27.7 L/s | 0.99 m | 27.2 L/s |
| 36,600 | 3.03 m (floods) | 49.8 L/s | 25.4 L/s | 2.49 m | 40.2 L/s |

EPA SWMM's depth rose 1.3 m in one minute while its inflow and outflow balanced to 0.1 L/s: about 1.5 m³ of water that did not arrive. Above a node's highest crown, EPA SWMM's EXTRAN surcharge sets the depth from `Σ dQ/dh` with no surface area (`dynwave.c`, `setNodeDepth`; `docs/results/stage1b-swmm-node-storage.md`), so a surcharged node's depth is not tied to its volume. It then reached the rim and lost the excess to flooding, while its pipe carried 25 L/s. Inundate keeps the node's surface area at every depth, so its depth rose only as the water arrived, the pipe carried up to 40 L/s under the higher head, and the node reached its rim 5 minutes later.

## Conclusion

The large differences on these Bellinge runs are not an Inundate defect that EPA SWMM exposes:
- On the 2012 storm, most come from EPA SWMM's unconverged steps.
- On E3, the largest sustained one comes from its storage-free surcharge.

Neither engine is the reference for surcharging nodes. The Bellinge dataset's level sensors are (`scripts/bellinge/sensors.py`). A single NSE or peak against EPA SWMM penalizes Inundate for EPA SWMM's spikes, so the dashboard's comparison is best read with the time series.

# Bellinge 1D/2D: Inundate `couple` against OpenSWMM 6 (2026-12-14)

**On OpenSWMM 6's own Bellinge 1D/2D example, Inundate now reads the deck and runs it end to end, but the coupled run is far too slow: its first 3 hours took 3,094 s, almost 9 times OpenSWMM's 357 s for all 6, and the run was stopped there. Its pipes on their own are fast and close to EPA SWMM 5.2.4. Its surface on its own takes 520 s for the 6 hours, against OpenSWMM's 357 s coupled. The coupled run is slow because every manhole joins the network and the surface into one linear system, so each extra network solve inside a step (pressure, pass B, regime) solves all 28,000 surface cells again.**

## Inputs

- **Model:** OpenSWMM 6's Bellinge example (HydroCouple/hydrocouple.github.io, `openswmm/examples/bellinge`, LGPL: used here and never committed). It is a storm of 29 June 2012 with the rain multiplied by 30 (OpenSWMM's tenth `[RAINGAGES]` field, `MM * 30`), 03:00 to 09:00.
  - Network: 1,020 nodes (9 outfalls) and 1,044 links.
  - Surface: an unstructured mesh of 27,628 cells (20 quadrilaterals), 34.9 km², EPSG:25832. Rain falls on the mesh, spread from 2 gages by inverse distance. Every junction is joined to the mesh, and every outfall drains onto it.
- **OpenSWMM:** `openswmm==6.0.0a4.dev3` from pip, `openswmm.engine.run`, its CPU 2D marcher (`FULL_SWE`, 4 local time-step tiers) and its `FV` 1D routing.
- **Inundate:** `main` at PR 125 (`960a60d`), which added what this deck needs (spec 7 and 8: quoted tokens, dry-weather flow with patterns, the report start, OpenSWMM's rain scale, control rules, rain and outfalls on the surface in coupled runs). The 1D-only run used `main` after PR 124.
- **EPA SWMM:** 5.2.4 through `swmm-toolkit` 0.17.0, on the converted pipes-only deck with the rain file multiplied by 30 (EPA SWMM ignores OpenSWMM's scale field).
- **Conversion:** `scripts/openswmm2d.py BellingeSWMM_v021_nopervious.inp mesh OUT --runoff inundate`.
  - The surface is 223 × 125 Cartesian cells of 36 m, each holding 4 × 4 subgrid pixels of 9 m. The pixel levels are the mesh's own vertex levels, interpolated linearly over its triangles. Pixels outside the mesh are walls.
  - The 1,011 joined junctions become manholes (crest at the rim, weir coefficient 0.5, orifice 0.65). The 66 `NORMAL_FLOW` edges become outflow points. The 9 outfalls drain into the cell they sit in.
  - Rain: each gage's series, scaled by 30, times a weight per cell (inverse distance, power 2, times the cell's share inside the mesh). The rain on the surface is 22.29 Mm³, against OpenSWMM's 22.31 Mm³ (0.1 %).
  - Not supported, so changed by the converter and logged in `network_changes.txt`: flap gates on weirs (removed) and outlet rating curves that fall (made non-decreasing). `[LOSSES]` and OpenSWMM-only options are dropped.
- **Machine:** a 4-CPU cloud container. The long runs ran alongside each other, so wall times are upper bounds. The work counts are exact.

## Speed

| run | engine | wall |
| :--- | :--- | ---: |
| coupled, 6 h | OpenSWMM 6, 1 thread (no `THREADS` line) | 357 s |
| coupled, 6 h | OpenSWMM 6, `THREADS 3` | 266 s |
| coupled, first 3 h only (stopped) | Inundate `couple`, 1 thread | 3,094 s |
| pipes only, 6 h | OpenSWMM 6 (`FV`) | 393 s |
| pipes only, 6 h | EPA SWMM 5.2.4 (`DYNWAVE`) | 8.6 s |
| pipes only, 6 h | Inundate `run` | 65 s |
| surface only (rain, no pipes), 6 h | Inundate `couple` | 520 s |

The coupled Inundate run, by half hour:

| span | steps | wall |
| :--- | ---: | ---: |
| 0 to 1.5 h (dry weather only) | 540 | 66 s |
| 1.5 to 2 h (storm starts) | 978 | 1,069 s |
| 2 to 2.5 h | 862 | 756 s |
| 2.5 to 3 h | 1,099 | 1,204 s |

All storm steps are at the Courant limit. The summed step mass error over 3 h is 1.2 × 10⁻⁵ m³ on 3.05 Mm³ of inflow and rain.

## Where the coupled time goes

- On the surface alone, Inundate takes 4,490 steps at about 0.12 s each, with one water-level solve per step.
- Coupled, once the storm starts, it takes about 19 water-level solves and 1,300 linear solves per step, at the Courant limit of 3 to 4 s.
- Stack sampling (gdb) puts nearly all the time in the AMG-preconditioned conjugate gradient on one coupled group. Manholes join the whole network and the whole surface into one group, so every network re-solve inside a step re-solves the surface too.
- `--threads 4` does not help (one group), and `--local-inertial` is slower.

So the cost is the method's structure, not its arithmetic. Solving the surface once per step, with the network re-solves done on the network alone around a fixed exchange, would bring the coupled run near the sum of its parts (about 520 s + 65 s here). That is a change to the method (spec 5.2) and needs its own design.

## Accuracy

### Pipes only, against EPA SWMM 5.2.4 and OpenSWMM 6

Over 1,020 nodes and 1,044 links from 04:00 (with the QA/QC dashboard's result readers). Peak differences are each element's maximum minus the reference's. NSE is over the nodes whose reference peak exceeds 1 cm.

| run against reference | node depth: mean / p90 \|Δpeak\| (m) | median NSE | link flow: mean / p90 \|Δpeak\| (m³/s) | median NSE |
| :--- | ---: | ---: | ---: | ---: |
| Inundate vs EPA SWMM | 0.043 / 0.136 | 0.927 | 0.032 / 0.075 | 0.944 |
| OpenSWMM (`FV`) vs EPA SWMM | 0.268 / 0.446 | 0.974 | 0.038 / 0.083 | 0.963 |
| Inundate vs OpenSWMM (`FV`) | 0.287 / 0.508 | 0.897 | 0.029 / 0.070 | 0.904 |

Inundate's peaks are closer to EPA SWMM's than OpenSWMM's are. EPA SWMM is not the truth here: its report shows 81 % of steps not converging and 45 ha·m lost to flooding (this deck allows no ponding). Inflow agrees: 528,187 m³ in Inundate, 527,875 m³ in EPA SWMM.

### Coupled, against OpenSWMM 6

Up to 3 h, from `scripts/openswmm2d_compare.py` (water stored, and surface levels at the triangles' centroids where both are wetter than 3 cm):

| t | surface stored, Inundate / OpenSWMM | network stored, Inundate / OpenSWMM | wet area, Inundate / OpenSWMM / both | level diff where both wet: mean / mean \|·\| / p90 \|·\| |
| :--- | ---: | ---: | ---: | ---: |
| 1.5 h | 0 / 0 m³ | 29 / 29 m³ | 0 / 0 / 0 km² | |
| 2 h | 448,555 / 445,546 m³ | 7,623 / 11,254 m³ | 5.66 / 2.71 / 2.17 km² | +0.039 / 0.097 / 0.247 m |
| 2.5 h | 621,840 / 611,968 m³ | 9,255 / 16,331 m³ | 6.41 / 3.27 / 2.64 km² | +0.024 / 0.086 / 0.200 m |
| 3 h | 2,951,818 / 2,936,396 m³ | 19,069 / 44,280 m³ | 25.5 / 16.8 / 16.2 km² | −0.039 / 0.236 / 0.576 m |

- The water on the surface agrees to 1 % or better. Where both are wet, levels are within 0.1 m on average until 2.5 h and 0.24 m at 3 h.
- Inundate's wet area is larger: its 9 m pixels hold shallow water in hollows that OpenSWMM's triangles average away.
- Inundate's network holds less water. Against OpenSWMM's own pipes-only run over the first 3 h, Inundate's coupled node peaks differ by 0.61 m on average (median NSE 0.92) and link flow peaks by 0.078 m³/s (median NSE 0.95).
- In dry weather (to 1.5 h) node depths agree to 6 mm on average.

**OpenSWMM's coupled node depths.** From 1.75 h after the start to the end, OpenSWMM's coupled run holds 297 to 618 of its 1,011 junctions exactly at their rims, while the mesh above them is dry (2 mm of rain film), and its own pipes-only run does not (at most 50, and those come and go). For example, G61F440 stays at 4.34 m (its full depth) from 1.75 h to 6 h in the coupled run, while its pipes-only run swings between 0.1 and 4.3 m. Node depth differences against the coupled run are therefore dominated by those nodes and are not a measure of Inundate's error.

## Caveats

- One storm, one model, and no observations: these are differences between engines, not errors.
- The surfaces differ: OpenSWMM solves on the triangles, Inundate on 36 m cells with 9 m subgrid pixels taken from the same triangles.
- The coupled Inundate run was made in 30 min segments from saved states (`couple --state ... --for 1800 --final-state ...`), because the container restarted during it. A resumed run reads the same state, so the steps are those of one run, except that control-rule timers restart with each segment. It was stopped at 3 h of 6, once its cost was clear.

## Reproduce

```bash
python scripts/openswmm2d.py BellingeSWMM_v021_nopervious.inp mesh conv --runoff inundate
inundate couple conv/coupling.json --out res.csv          # or in segments, see above
python scripts/openswmm2d_compare.py conv/coupling.json res.csv b.out BellingeSWMM_v021_nopervious.2d.h5 mesh 7200 9000 14400 21600
inundate-qaqc import BellingeSWMM_v021_nopervious.inp --engine inundate --results res.csv --coupling conv/coupling.json
```

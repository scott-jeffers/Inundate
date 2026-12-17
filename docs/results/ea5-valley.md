# EA Test 5, valley flooding (A2C-EA5) in the gate (16 Dec 2026)

Benchmark1D2D's A2C-EA5 is the Environment Agency's Test 5 (Néelz and Pender 2013): a dam-failure hydrograph (3,000 m³/s at its peak, 9.45 million m³ in all) entering along a short line at the head of a 17 km valley, on 50 m cells, for 30 hours. Its one gating criterion is the stored volume at the end (within 0.1 % of the inflow), since every edge is closed. Probe depths and velocities are compared with the published packages for context only, and those results are not available to the benchmark (`manifest.json`, `ensemble.availability`).

## Model (`scripts/ea5_inputs.py`)

- **Cells.** 256 × 225 cells of 50 m, aligned with the 10 m terrain's pixels and covering the bounding box of `active_area.shp`. Each cell has one bed, the mean of its valid pixels, and no subgrid, because the scorer sums the stored volume as cell depth times cell area (as for EA2).
- **Active area.** A cell is active when its centre lies inside `active_area.shp` (read by the script, even-odd rule) and it has at least one valid pixel. Every other cell's bed is set 100 m above the highest terrain, so that no water reaches it: its faces carry nothing and it stays dry. 7,651 cells are active.
- **Inflow line.** The line from (232595, 830480) to (232785, 830290) runs along a diagonal stretch of the active area's edge and crosses 8 cells, whose centres lie on both sides of it; all 8 are made active. The hydrograph is given as a rain gage (spec 7) whose weights hold the share of the line's length in each cell, scaled so that the largest is 1. A gage holds each intensity over its interval, so each 60 s interval holds the mean of the linearly interpolated hydrograph over it. The volume that has entered by the end of every interval is then the hydrograph's: the script checks the total, 9,450,000.0 m³, against the trapezoid rule on the case's table.
- **Output.** The cells at the start and at the end (`output_interval_s` = the run's length), as for EA4: 60 s snapshots of 57,600 cells would be about 100 million rows.

## Results (Inundate on main `af3755c` plus this change; this VM, 4 CPUs, one run each)

| Surface | Wall time | Steps | Stored at 30 h | Mass error (gate: 0.1 %) |
| :--- | ---: | ---: | ---: | ---: |
| Explicit (default) | 60 s | 10,800 (86,400 base steps) | 9,450,000.000 m³ | −4.3 × 10⁻¹² % |
| Implicit | 410 s | 11,262 (1,262 Courant-limited) | 9,450,000.000 m³ | 6.4 × 10⁻¹¹ % |

Both pass. Depths at the probes at 30 h (not scored; for comparison between the surfaces):

| Probe | Bed (m) | Explicit depth (m) | Implicit depth (m) |
| :--- | ---: | ---: | ---: |
| P1 (235200, 832400) | 171.354 | 0.920 | 0.920 |
| P2 (236700, 833800) | 162.711 | 0.008 | 0.008 |
| P3 (237800, 835200) | 150.752 | 1.912 | 1.912 |
| P4 (239400, 838000) | 146.721 | 3.552 | 3.552 |
| P5 (243300, 840300) | 144.482 | 4.164 | 4.164 |

All five agree to the millimetre (17 Dec 2026). Before then the explicit surface ended P4 0.68 m higher (4.229 m) and P3 4 mm lower: in the reservoir's deep, still water its local time steps grew cell-to-cell level noise, fixed by showing lower tiers a higher-tier cell's level between its steps (`lts-levels-between-steps.md`). The case's probe criteria are context only and the published results are not available, so the agreement says the surfaces agree, not that either matches the references.

## Gate

- `scripts/score_benchmark1d2d.sh` runs A2C-EA5 (`job_ea5`) on the explicit surface. On the implicit surface (`COUPLE_FLAGS=--implicit-surface`) it is left out under `SKIP_SLOW`, as EA4 is, since it takes about seven minutes there.
- `scripts/check_scorecards.py`: A2C-EA5 is an expected pass on the explicit surface and optional (checked when its card exists) on the implicit one (`SLOW_ON_IMPLICIT`).
- CI fetches the terrain (`fetch_inputs.py A2C-EA5`, from the same EA archive as EA1 and EA2, already cached by its SHA-256).

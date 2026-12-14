# Exton_2D on Inundate's grid: first 2 hours against OpenSWMM 6

> **Correction (2026-12-14).** The OpenSWMM time here, 553.6 s, was measured while Inundate ran on the same 4-CPU machine. OpenSWMM's 4 OpenMP threads (the deck's `THREADS 4`) slow down badly when any core is busy. Run alone, it takes 11 to 14 s for the same 2 hours. Inundate is about 20 times slower, not 2 times faster. See `openswmm-timing.md`.

## Why

This is the first run of a real 1D-2D model on both engines. The model is Saturday-SWMM's Exton_2D demo: Valley Creek and its storm sewers in downtown Exton, under a 100-year 1-hour cloudburst. It has 1,782 nodes, 236 of them joined to a surface of 11,269 triangles.

## Setup

- **Conversion:** `scripts/openswmm2d.py Exton_2D.inp site-data/usgs_3dep_lidar_5ft.tif OUT`.
  - The surface is 201 × 106 cells of 12.192 m (40 ft). Each cell holds 8 × 8 lidar pixels of 1.524 m.
  - Pixels outside the mesh are walls: 722,000 of 1.36 M pixels lie inside the mesh.
  - Manning's n per cell is the mean over the triangles under the cell's pixels.
  - The 236 vertex–node pairs become manholes. 170 have no area (OpenSWMM's `COUPLING_AREA AUTO`) and are given 12.566 ft². The weir coefficient is 0.5.
  - The 305 `NORMAL_FLOW` edges become outflow points.
  - Runoff is EPA SWMM 5.2.4's lateral inflow for each node, sampled every 60 s: 1,524 series, 410,132 m³ over 3.5 h. OpenSWMM's own runoff plus external inflow over 3.5 h is 409,800 m³.
- **Runs:** 11:00 to 13:00 (7200 s) on a 4-core container.
  - OpenSWMM 6 used its CPU 2D marcher with 4 threads, driven by its Python `Solver.steps()`.
  - Inundate ran `inundate couple --dt-max 5`, single-threaded, as built at PR 80.
- **Comparison:** `scripts/openswmm2d_compare.py`, using OpenSWMM's `.out` and `.2d.h5` at its report times. Those run from 300 s to 6900 s.

## Results

**Speed.**

| | Wall | CPU | Steps |
| :--- | ---: | ---: | ---: |
| OpenSWMM 6 (4 threads) | 553.6 s | 1,635 s | 2,935 |
| Inundate (1 thread) | 4,353 s | 4,335 s | 3,487 |

Inundate was 7.9 times slower in wall time and 2.7 times slower in CPU time.

The first hour, before the surface floods, took Inundate 397 s. The cost is in the solves:
- 73,826 water-level solves, 21 per step;
- 410,443 linear solves;
- 14.0 M conjugate-gradient iterations, 13 M of them after 70 min, once the surface is wet.

The linear solver is Jacobi-preconditioned CG, and its iteration count grows with the wet surface.

A counting build over the first 4200 s attributes the solves:
- pressure passes: 1.7 `solve_links` calls per step;
- pass B for free structures: 2.3 per call;
- culvert regime switches: 1.4 per call.

**Mass balance.** Inundate's summed per-step mass error is 2.2 × 10⁻⁶ m³ on 403,700 m³ of inflow. OpenSWMM reports a flow-routing continuity error of 2.205% for the same 2 h, and 0.000% on its 2D surface.

**Water.**

| t (s) | Surface, Inundate | Surface, OpenSWMM | Network, Inundate | Network, OpenSWMM | Mean node depth diff | Wet area, Inundate / OpenSWMM |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3600 | 432 m³ | 61 m³ | 132,430 m³ | 127,395 m³ | 0.083 m | 8,118 / 874 m² |
| 4500 | 10,903 | 4,301 | 276,667 | 279,198 | 0.074 | 64,705 / 18,067 |
| 5400 | 30,109 | 15,232 | 327,559 | 342,105 | 0.067 | 146,167 / 54,797 |
| 6900 | 62,666 | 44,091 | 300,915 | 329,922 | 0.052 | 232,310 / 152,605 |

Where both engines are wet, at 6900 s, the mean water level difference is +0.026 m, the mean absolute difference 0.171 m, and the 90th percentile 0.342 m.

## Caveats

These are differences, not errors: there is no observed flood for this storm.

- **Wet area is not like for like.** It is sampled at triangle centroids from the cell's depth over its lowest pixel. A 12 m cell with a wet channel pixel counts as wet, so Inundate's wet area is overstated.
- **Uncoupled nodes.** Nodes not joined to the surface flood out of the model in Inundate (`ALLOW_PONDING NO`). OpenSWMM's file has `ALLOW_PONDING YES`. This is part of the difference in outflow: 38,469 m³ in Inundate against about 22,000 m³ in OpenSWMM at 6900 s.
- **Exchange law.** OpenSWMM's manhole exchange law and its AUTO area are not documented. The values above are Inundate's law with the stated choices.

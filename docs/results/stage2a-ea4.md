# EA Test 4 (A2C-EA4): flood propagation over a flat floodplain

A flood enters 20 m of the west edge of a flat 1,000 m × 2,000 m floodplain (Manning's n = 0.05) and spreads for 5 hours. Benchmark1D2D scores the water stored at the end against the integrated inflow hydrograph (285,000 m³, gate 0.1 %); the published model results exist only as figures and are not scored.

- **Inundate:** the `stage2a-edge-hydrographs` branch, at the commit that last changed this file; release build, default settings, steps of at most 10 s (most were Courant-limited, about 4 s).
- **Input:** `scripts/ea4_inputs.py` from the case's `case.json` and `inflow.csv`; 5 m cells (200 × 400 = 80,000); output at the end only.

| Criterion (gate) | Inundate | Pass |
| :--- | :--- | :--- |
| stored volume at 18,000 s vs 285,000 m³ (0.1 %) | 4.2e-11 % | yes |

- **Run:** 4,498 steps (4,377 Courant-limited); the sum of the per-step mass errors was 4.9e-6 m³.
- **Time:** 7 min 54 s on one core of the 2-vCPU cloud container (Intel Xeon, 2.30 GHz), a single run, for orientation only. The linear solver is Jacobi-preconditioned CG; algebraic multigrid (spec 5.1) is the planned step for speed.
- **A first profile** (callgrind instruction counts, the same case at 10 m cells for 1 hour, 20,000 cells): the nested Newton solve is 70 % of instructions, CG 34 % and its matrix–vector products 21 %; building the sparse matrix (a sort of its entries) is 16 %. Replacing that sort with row buckets gave bitwise-identical results but no measurable change in wall time (3.4–3.6 s either way over four alternating runs), so it was not kept: instruction counts are not time here, and a wall-clock profiler is needed before optimizing.
- **Depths at the output points** at 5 hours are about 0.15 m, with velocities of 1 to 3 cm/s, as expected for a slowly spreading flood that has stopped being fed. They are not scored.

# Grid convergence on the small 1D/2D model: the manhole exchange law (2026-12-14)

**With the orifice alone (OpenSWMM 6's default `COUPLING_LAW ORIFICE`, which Inundate follows since PR 131), Inundate's results on plane_h5 do not converge as the cells shrink. Manholes M4 and M5, which fill from the street, peak at 2.03 to 2.09 m on cells of 10.5 to 2.6 m, and at 1.38 m on 1.3 m cells. A coarse cell holds the water around the inlet and gives the whole cell's water to the orifice at once. A fine cell must be refilled by the surface flow around it, and that refill limits the capture. With the lesser of a weir (`cw` 0.5) and the orifice, the coarse grids already give what the fine grid gives with the orifice alone: on 5.1 m and 2.6 m cells, M4 and M5 are within 0.09 m RMS of the 1.3 m orifice-only run. So the earlier reading of the M3 to M5 gap to OpenSWMM as only OpenSWMM's under-capture (`openswmm-exchange-probe.md`) was too strong. Inundate's coarse cells over-capture with the orifice alone.**

A run on 0.64 m cells (190,000 cells) had not finished after an hour, and is not reported here.

## Runs

- **Deck.** The plane_h5 OpenSWMM deck (`crates/inundate-io/tests/decks/small1d2d/plane_h5`), converted by `scripts/openswmm2d.py plane_h5.inp mesh OUT --cell 200/k --cell-px 1 --runoff inundate --output-interval 60` for k = 19, 39, 77 and 155 cells across the 200 m width. That is 10.5, 5.1, 2.6 and 1.3 m cells, with the street line mid-cell. The ground is linear on each triangle, so the mesh terrain is exact.
- **Engine.** Inundate main (after PR 135), `inundate couple coupling.json --threads 1`, at its default steps. Per PR 131, its default steps match 5 s steps to 0.01 m.
- **The weir runs.** The same inputs, with `"cw": 0.5` added to each manhole in `coupling.json`.

## Peak depths (m; rims at 2.0) and P5's peak flow (m³/s)

| law | cells | M1 | M2 | M3 | M4 | M5 | P5 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| orifice | 10.5 m | 2.115 | 2.070 | 2.052 | 2.089 | 2.037 | 1.045 |
| orifice | 5.1 m | 2.118 | 2.088 | 2.085 | 2.081 | 2.037 | 1.045 |
| orifice | 2.6 m | 2.114 | 2.089 | 2.097 | 2.033 | 1.908 | 1.015 |
| orifice | 1.3 m | 2.132 | 2.089 | 2.073 | 1.379 | 1.386 | 0.876 |
| weir and orifice | 10.5 m | 2.145 | 2.064 | 1.781 | 1.005 | 1.059 | 0.781 |
| weir and orifice | 5.1 m | 2.129 | 2.085 | 2.070 | 1.198 | 1.219 | 0.829 |
| weir and orifice | 2.6 m | 2.110 | 2.087 | 2.078 | 1.109 | 1.187 | 0.818 |
| OpenSWMM 6, orifice, report file | 5 m triangles | 2.20 | 2.07 | 2.03 | 1.92 | 1.72 | |
| OpenSWMM 6, orifice, one-minute output | 5 m triangles | 2.20 | 2.07 | 2.03 | 1.20 | 1.35 | 0.92 |

Inundate's peaks are from its one-minute output. OpenSWMM's report-file peaks (`small1d2d-exchange-law.md`) catch short spikes at M4 and M5 that its one-minute output does not.

## Water taken in from the street over the hour (m³)

| law | cells | M2 | M3 | M4 | M5 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| orifice | 10.5 m | 45 | 8 | 561 | 416 |
| orifice | 5.1 m | 59 | 54 | 507 | 475 |
| orifice | 2.6 m | 52 | 121 | 418 | 398 |
| orifice | 1.3 m | 55 | 174 | 272 | 298 |
| weir and orifice | 10.5 m | 69 | 36 | 242 | 173 |
| weir and orifice | 5.1 m | 52 | 129 | 276 | 243 |
| weir and orifice | 2.6 m | 50 | 165 | 249 | 266 |

## RMS difference of manhole depths from the 1.3 m orifice run (m, 60 one-minute reports)

| law | cells | M1 | M2 | M3 | M4 | M5 | P5 (m³/s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| orifice | 10.5 m | 0.126 | 0.133 | 0.127 | 0.553 | 0.407 | 0.118 |
| orifice | 5.1 m | 0.186 | 0.222 | 0.229 | 0.557 | 0.436 | 0.129 |
| orifice | 2.6 m | 0.146 | 0.164 | 0.172 | 0.370 | 0.274 | 0.084 |
| weir and orifice | 10.5 m | 0.290 | 0.340 | 0.445 | 0.230 | 0.207 | 0.092 |
| weir and orifice | 5.1 m | 0.129 | 0.142 | 0.165 | 0.086 | 0.083 | 0.033 |
| weir and orifice | 2.6 m | 0.111 | 0.120 | 0.127 | 0.115 | 0.089 | 0.029 |

## Reading

- **The orifice alone converges slowly and from above.** Halving the cell from 2.6 m to 1.3 m still halves M4's intake. On a coarse cell, the orifice draws from a cell many metres wide as if the water stood over the inlet. On a fine cell, the water must first reach the inlet across the cell's faces, at no more than critical flow. That bound is the weir law, `Q ∝ P √g h^{3/2}`, with `P` the cell's perimeter.
- **The weir and orifice law is nearly grid-independent from 5 m cells down,** and it is close to the fine-grid orifice. A grid fine enough to resolve the approach to the inlet and a law that includes the weir give the same intake.
- **For OpenSWMM,** the flat-pond probe (`openswmm-exchange-probe.md`) still holds as a reading of its outputs: on a flat pond its intake stays well below its own orifice. On the street model, its plane_h5 peaks at M4 and M5 at one-minute reports (1.20 and 1.35 m) are close to Inundate's fine-grid orifice run and its weir runs, not its coarse-grid orifice runs. So part of the gap that note gave to OpenSWMM's under-capture is Inundate's coarse-grid over-capture.
- **Consequence.** With the orifice alone, Inundate's results depend on the cell size wherever inlets drain shallow sheet flow. For the default exchange law, the converter should keep the lesser of a weir and the orifice (`COUPLING_LAW WEIR_ORIFICE`, or `cw` on a manhole) rather than the orifice alone. Otherwise it should warn that the orifice alone needs cells of about a metre at inlets. Matching OpenSWMM's default law (PR 131) reproduced OpenSWMM's input, but this study shows that input over-captures on Inundate's grids. Changing the converter's default is a change to what the converter promises (OpenSWMM's own law), so it is left as a decision.

## Cost

These are one-thread wall times, while other work shared the container, so they are not timing claims:

- orifice: 0.9, 6.1, 67 and 541 s for 10.5, 5.1, 2.6 and 1.3 m cells;
- weir and orifice: 2.6, 9.3 and 53 s for 10.5, 5.1 and 2.6 m cells.

# Grid convergence on the small 1D/2D model: the manhole exchange law (2026-12-14)

**A manhole exchanges with one cell, so the result depends on that cell's size, and with either law it has no fine-grid limit. On plane_h5 with the orifice alone (OpenSWMM 6's default `COUPLING_LAW ORIFICE`, which Inundate follows since PR 131), M4 and M5 peak at about 2.05 m on cells of 10.5 to 2.6 m, at 1.38 m on 1.3 m cells and at 0.44 to 0.58 m on 0.64 m cells. With the lesser of a weir (`cw` 0.5) and the orifice, they hold at 1.0 to 1.2 m on cells of 10.5 to 2.6 m, then fall to 0.52 to 0.83 m on 1.3 m cells.**

**Why.** A coarse cell hands the inlet its whole water at once. A cell smaller than the inlet's opening (1 m² here) is a point sink: its water is drawn down and refills only across its own faces, so the capture falls without limit as the cell shrinks. On 0.64 m cells even M1's overflow onto the street falls from about 180 m³ to 38 m³. A grid-converged exchange needs the inlet spread over the cells under its footprint (spec 7, not yet done). Until then, the weir and orifice on cells of a few metres is the grid-stable choice.

**Correction.** The first version of this note (PR 143) took the 1.3 m orifice run as the converged answer. The 0.64 m run shows it is not.

## Runs

- **Deck.** The plane_h5 OpenSWMM deck (`crates/inundate-io/tests/decks/small1d2d/plane_h5`), converted by `scripts/openswmm2d.py plane_h5.inp mesh OUT --cell 200/k --cell-px 1 --runoff inundate --output-interval 60` for k = 19, 39, 77, 155 and 311 cells across the 200 m width. That is 10.5, 5.1, 2.6, 1.3 and 0.64 m cells, with the street line mid-cell. The ground is linear on each triangle, so the mesh terrain is exact.
- **Engine.** Inundate main (after PR 135), `inundate couple coupling.json --threads 1`, at its default steps. Per PR 131, its default steps match 5 s steps to 0.01 m.
- **The weir runs.** The same inputs, with `"cw": 0.5` added to each manhole in `coupling.json`.

## Peak depths (m; rims at 2.0) and P5's peak flow (m³/s)

| law | cells | M1 | M2 | M3 | M4 | M5 | P5 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| orifice | 10.5 m | 2.115 | 2.070 | 2.052 | 2.089 | 2.037 | 1.045 |
| orifice | 5.1 m | 2.118 | 2.088 | 2.085 | 2.081 | 2.037 | 1.045 |
| orifice | 2.6 m | 2.114 | 2.089 | 2.097 | 2.033 | 1.908 | 1.015 |
| orifice | 1.3 m | 2.132 | 2.089 | 2.073 | 1.379 | 1.386 | 0.876 |
| orifice | 0.64 m | 2.169 | 2.050 | 1.607 | 0.438 | 0.580 | 0.655 |
| weir and orifice | 10.5 m | 2.145 | 2.064 | 1.781 | 1.005 | 1.059 | 0.781 |
| weir and orifice | 5.1 m | 2.129 | 2.085 | 2.070 | 1.198 | 1.219 | 0.829 |
| weir and orifice | 2.6 m | 2.110 | 2.087 | 2.078 | 1.109 | 1.187 | 0.818 |
| weir and orifice | 1.3 m | 2.127 | 2.077 | 1.769 | 0.520 | 0.833 | 0.705 |
| OpenSWMM 6, orifice, report file | 5 m triangles | 2.20 | 2.07 | 2.03 | 1.92 | 1.72 | |
| OpenSWMM 6, orifice, one-minute output | 5 m triangles | 2.20 | 2.07 | 2.03 | 1.20 | 1.35 | 0.92 |

Inundate's peaks are from its one-minute output. OpenSWMM's report-file peaks (`small1d2d-exchange-law.md`) catch short spikes at M4 and M5 that its one-minute output does not.

## Water exchanged over the hour (m³; M1 negative: overflow onto the street)

| law | cells | M1 | M2 | M3 | M4 | M5 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| orifice | 10.5 m | −175 | 45 | 8 | 561 | 416 |
| orifice | 5.1 m | −184 | 59 | 54 | 507 | 475 |
| orifice | 2.6 m | −186 | 52 | 121 | 418 | 398 |
| orifice | 1.3 m | −184 | 55 | 174 | 272 | 298 |
| orifice | 0.64 m | −38 | 20 | 28 | 36 | 45 |
| weir and orifice | 10.5 m | −166 | 69 | 36 | 242 | 173 |
| weir and orifice | 5.1 m | −181 | 52 | 129 | 276 | 243 |
| weir and orifice | 2.6 m | −184 | 50 | 165 | 249 | 266 |
| weir and orifice | 1.3 m | −180 | 80 | 142 | 164 | 186 |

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

- **The orifice alone is grid-dependent in both directions.** On coarse cells it over-captures: it draws from a cell many metres wide as if all that water stood over the inlet. On cells smaller than the opening it starves: the water must reach one small cell across its faces.
- **The weir and orifice is grid-stable on cells of a few metres** (M4 and M5 within 0.2 m from 10.5 m to 2.6 m). It also starves once the cells shrink to about the opening's size: on 1.3 m cells, M4's intake falls from about 250 m³ to 164 m³.
- **Matching runs.** The 1.3 m orifice run happens to lie within 0.09 m RMS of the coarse weir runs at M4 and M5 (table above). This is not a converged reference.
- **For OpenSWMM,** the flat-pond probe (`openswmm-exchange-probe.md`) stands as a reading of its outputs: its intake stays well below its own orifice. Its plane_h5 peaks at M4 and M5 at one-minute reports (1.20 and 1.35 m) are closer to Inundate's weir runs than to its coarse-grid orifice runs. Neither engine is a converged reference for these manholes.
- **Consequence.** The converter keeps OpenSWMM's law, so comparisons stay like-for-like, and warns whenever it writes the orifice alone (PR 144, revised here). The engine's next step is spreading an inlet's exchange over the cells under its footprint, so that the capture converges as the cells shrink (spec 7).

## Cost

These are one-thread wall times, while other work shared the container, so they are not timing claims:

- orifice: 0.9, 6.1, 67, 541 and 6,019 s for 10.5, 5.1, 2.6, 1.3 and 0.64 m cells (the last on 4 threads);
- weir and orifice: 2.6, 9.3, 53 and 467 s for 10.5, 5.1, 2.6 and 1.3 m cells.

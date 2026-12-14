# Grid convergence on the small 1D/2D model: the manhole exchange law (2026-12-14)

**Spreading each manhole's exchange over the cells under its opening (option `inlet_footprint`, spec 7) removes the collapse of single-cell exchange on fine grids, but the orifice alone is not yet grid-converged at 0.64 m cells. With the orifice alone and the footprint, M4 and M5 peak at 2.02 to 2.09 m and 1.87 to 2.04 m on cells of 10.5 to 1.3 m, then at 1.61 and 1.58 m on 0.64 m cells; their intakes fall by about a fifth from 1.3 m to 0.64 m cells (403 to 330 m³ and 388 to 351 m³). Without the footprint they fall to 0.44 and 0.58 m, and the intakes to a tenth (36 and 45 m³). With the lesser of a weir (`cw` 0.5) and the orifice, and the footprint, they peak at 1.01 to 1.21 m and 1.10 to 1.23 m from 10.5 m to 1.3 m cells (not run at 0.64 m). Without the footprint they fall to 0.52 and 0.83 m on 1.3 m cells.**

**Why.** With one cell, a cell smaller than the inlet's opening (1 m² here, a disc of radius 0.56 m) is a point sink: its water is drawn down and refills only across its own faces. Spread over the cells under the disc, the opening draws from all of them, as the real grate does. On cells larger than the disc the option changes nothing unless the disc crosses a cell edge: M3 sits on a cell edge on every grid here, and all five manholes do on the 1.3 m grid.

**Corrections.** The first version of this note (PR 143) took the 1.3 m orifice run as the converged answer. The second (PR 146) said single-cell exchange has no fine-grid limit. Both describe the single-cell law only; the footprint runs below are the grid study of the spread law. The first version with them (PR 148) went to 1.3 m cells and said the capture settles; the 0.64 m footprint run shows a further fall. On the 1.3 m grid every manhole lies on a cell edge, so part of the single-cell drop there came from drawing on one side of the opening only.

## Runs

- **Deck.** The plane_h5 OpenSWMM deck (`crates/inundate-io/tests/decks/small1d2d/plane_h5`), converted by `scripts/openswmm2d.py plane_h5.inp mesh OUT --cell 200/k --cell-px 1 --runoff inundate --output-interval 60` for k = 19, 39, 77, 155 and 311 cells across the 200 m width. That is 10.5, 5.1, 2.6, 1.3 and 0.64 m cells, with the street line mid-cell. The ground is linear on each triangle, so the mesh terrain is exact.
- **Engine.** Inundate main (after PR 135), `inundate couple coupling.json --threads 1`, at its default steps. Per PR 131, its default steps match 5 s steps to 0.01 m.
- **The weir runs.** The same inputs, with `"cw": 0.5` added to each manhole in `coupling.json`.
- **The footprint runs.** The same inputs, with `"inlet_footprint": true` in `coupling.json`, run by the PR that adds the option (on main after PR 147). The 0.64 m single-cell orifice run is from PR 146; the 0.64 m footprint run needed PR 147, without which the solver's pattern cache ran the container out of memory.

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
| footprint, orifice | 10.5 m | 2.116 | 2.070 | 2.093 | 2.089 | 2.037 | 1.045 |
| footprint, orifice | 5.1 m | 2.118 | 2.088 | 2.105 | 2.082 | 2.037 | 1.045 |
| footprint, orifice | 2.6 m | 2.115 | 2.090 | 2.109 | 2.032 | 1.917 | 1.017 |
| footprint, orifice | 1.3 m | 2.120 | 2.098 | 2.111 | 2.018 | 1.871 | 1.005 |
| footprint, orifice | 0.64 m | 2.124 | 2.098 | 2.098 | 1.613 | 1.581 | 0.930 |
| footprint, weir and orifice | 10.5 m | 2.147 | 2.068 | 2.040 | 1.074 | 1.100 | 0.796 |
| footprint, weir and orifice | 5.1 m | 2.130 | 2.087 | 2.077 | 1.206 | 1.225 | 0.831 |
| footprint, weir and orifice | 2.6 m | 2.111 | 2.089 | 2.092 | 1.121 | 1.194 | 0.820 |
| footprint, weir and orifice | 1.3 m | 2.119 | 2.096 | 2.087 | 1.007 | 1.118 | 0.797 |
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
| footprint, orifice | 10.5 m | −176 | 28 | 109 | 492 | 413 |
| footprint, orifice | 5.1 m | −186 | 49 | 101 | 473 | 474 |
| footprint, orifice | 2.6 m | −187 | 50 | 135 | 415 | 400 |
| footprint, orifice | 1.3 m | −188 | 54 | 132 | 403 | 388 |
| footprint, orifice | 0.64 m | −187 | 57 | 166 | 330 | 351 |
| footprint, weir and orifice | 10.5 m | −169 | 40 | 119 | 230 | 166 |
| footprint, weir and orifice | 5.1 m | −182 | 42 | 167 | 267 | 238 |
| footprint, weir and orifice | 2.6 m | −185 | 42 | 192 | 244 | 261 |
| footprint, weir and orifice | 1.3 m | −186 | 56 | 190 | 225 | 246 |

## RMS difference of manhole depths from the 1.3 m orifice run (m, 60 one-minute reports)

| law | cells | M1 | M2 | M3 | M4 | M5 | P5 (m³/s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| orifice | 10.5 m | 0.126 | 0.133 | 0.127 | 0.553 | 0.407 | 0.118 |
| orifice | 5.1 m | 0.186 | 0.222 | 0.229 | 0.557 | 0.436 | 0.129 |
| orifice | 2.6 m | 0.146 | 0.164 | 0.172 | 0.370 | 0.274 | 0.084 |
| weir and orifice | 10.5 m | 0.290 | 0.340 | 0.445 | 0.230 | 0.207 | 0.092 |
| weir and orifice | 5.1 m | 0.129 | 0.142 | 0.165 | 0.086 | 0.083 | 0.033 |
| weir and orifice | 2.6 m | 0.111 | 0.120 | 0.127 | 0.115 | 0.089 | 0.029 |

## RMS difference of manhole depths from the 1.3 m footprint run of the same law (m, 60 one-minute reports)

| law | cells | M1 | M2 | M3 | M4 | M5 | P5 (m³/s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| footprint, orifice | 10.5 m | 0.081 | 0.095 | 0.117 | 0.263 | 0.175 | 0.049 |
| footprint, orifice | 5.1 m | 0.104 | 0.126 | 0.145 | 0.268 | 0.207 | 0.058 |
| footprint, orifice | 2.6 m | 0.062 | 0.068 | 0.076 | 0.053 | 0.048 | 0.013 |
| footprint, orifice | 0.64 m | 0.026 | 0.027 | 0.035 | 0.184 | 0.120 | 0.034 |
| footprint, weir and orifice | 10.5 m | 0.176 | 0.203 | 0.223 | 0.069 | 0.091 | 0.054 |
| footprint, weir and orifice | 5.1 m | 0.016 | 0.021 | 0.038 | 0.086 | 0.045 | 0.017 |
| footprint, weir and orifice | 2.6 m | 0.022 | 0.025 | 0.044 | 0.062 | 0.036 | 0.012 |

## Reading

- **The footprint removes the collapse, but the orifice alone still drifts.** From 2.6 m to 1.3 m cells, M4 and M5 move by about 0.05 m RMS with either law. From 1.3 m to 0.64 m, with the orifice alone, they move by 0.18 and 0.12 m RMS and their intakes fall by about a fifth; single-cell exchange lost nine tenths over the same step. Why it still falls is not established. One reading, not tested: the orifice alone sees the depth in the cells over the opening, and finer cells resolve the drawdown there, so the head it sees falls. The weir and orifice was not run at 0.64 m (about 2.5 h on one thread).
- **The orifice alone still over-captures on coarse cells,** by its nature: it draws from a cell many metres wide as if all that water stood over the inlet. The footprint cannot change that, since on cells wider than the opening it is the single cell. The weir and orifice holds within 0.1 m RMS at M4 and M5 from 10.5 m to 1.3 m cells.
- **The two laws differ** by 0.75 to 1.0 m at M4 and M5 on 1.3 m cells. Which is right is a question about the inlet, not the grid: it needs a measured or resolved inlet, not a finer mesh.
- **For OpenSWMM,** the flat-pond probe (`openswmm-exchange-probe.md`) stands as a reading of its outputs: its intake stays well below its own orifice. Its plane_h5 peaks at M4 and M5 at one-minute reports (1.20 and 1.35 m) are closer to Inundate's weir runs than to its orifice runs.
- **Consequence.** The option stays off by default (defaults unchanged, benchmark gate 13/13 as on main) until the inlet law itself is checked. The converter keeps OpenSWMM's law and writes the option when asked (`--inlet-footprint`); without it, it warns when it writes the orifice alone.

## Cost

These are one-thread wall times, while other work shared the container, so they are not timing claims:

- orifice: 0.9, 6.1, 67, 541 and 6,019 s for 10.5, 5.1, 2.6, 1.3 and 0.64 m cells (the last on 4 threads);
- weir and orifice: 2.6, 9.3, 53 and 467 s for 10.5, 5.1, 2.6 and 1.3 m cells;
- footprint, weir and orifice, 1.3 m: 433 s; footprint, orifice, 0.64 m: 8,521 s (after PR 147).

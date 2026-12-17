# A2L-EA6A: dam break past an isolated building (17 Dec 2026)

Benchmark1D2D's EA Test 6A: the UCL laboratory dam break (Soares-Frazão and Zech 2007) through a 1 m gate against a single building, 0.1 m cells, Manning n 0.01, 0.4 m upstream and 0.02 m downstream, 120 s.

**It cannot be scored yet.** The case is a draft. Its reference is the gauge measurements G1 to G6, which are not in the Environment Agency archive; the manifest marks them `request_from_authors`. Its scoring criteria (NSE ≥ 0.7, arrival within 0.5 s) are provisional. So it stays out of the gate until the benchmark has the data.

## Model

`python3 scripts/ea6a_inputs.py BENCH OUT [OUTPUT_INTERVAL_S]`: 1,010 x 56 cells of 0.1 m over the terrain's 0.05 m pixels as a 2 x 2 subgrid, walls at 10 m, initial levels from `initial_level_x` at the dam line x = 0. The terrain's last pixel column is wall and is dropped so whole cells cover the domain. Output every 1 s by default (every cell is written; 0.1 s would be about 68 million rows).

## Runs (this machine, 4 threads)

| | Explicit (default) | Implicit (`--implicit-surface`) |
|---|---|---|
| Wall time | 11.8 s | 139.7 s |
| Mass error | 0 m³ | 1.6e-10 m³ |
| Stored at the end | 15.194908 m³ | 15.194908 m³ |

Gauge depths (m) from the cell containing each gauge; arrival is the first 1 s output above 0.025 m:

| Gauge | Arrival, s (expl. / impl.) | Max (expl. / impl.) | 10 s | 20 s | 60 s |
|---|---|---|---|---|---|
| G1 | 2 / 2 | 0.117 / 0.118 | 0.101 / 0.104 | 0.076 / 0.078 | 0.047 / 0.048 |
| G2 | 2 / 2 | 0.109 / 0.100 | 0.030 / 0.032 | 0.109 / 0.098 | 0.050 / 0.052 |
| G3 | 3 / 3 | 0.126 / 0.131 | 0.112 / 0.113 | 0.090 / 0.093 | 0.051 / 0.052 |
| G4 | 3 / 3 | 0.116 / 0.113 | 0.100 / 0.100 | 0.071 / 0.075 | 0.051 / 0.053 |
| G5 | 4 / 4 | 0.087 / 0.094 | 0.078 / 0.078 | 0.056 / 0.058 | 0.046 / 0.047 |
| G6 | 1 / 1 | 0.397 / 0.386 | 0.275 / 0.286 | 0.209 / 0.214 | 0.089 / 0.089 |

The two surfaces agree within about 1 cm at every gauge and time; their largest gap is at G2's peak (0.109 against 0.100 m), the wake behind the building, where the case's own data card says 0.1 m cells barely resolve it. Neither is compared with the measurements here.

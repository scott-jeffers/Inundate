# OpenSWMM 6's manhole capture on a flat pond (2026-12-14)

**On a flat pond over one manhole, OpenSWMM 6 (openswmm 6.0.0a4.dev3) takes in far less water than the orifice its deck specifies. With the default `COUPLING_LAW ORIFICE`, CD 0.65 and a 1 m² opening, the orifice passes `0.65 √(2 g h)`. At 0.05 to 0.3 m of ponding, OpenSWMM passes a third to half of that, and its intake levels off near 0.46 m³/s on every mesh tried. Inundate follows the orifice. This explains most of what remains between the two engines at the downstream manholes of the small 1D/2D models (`small1d2d.md`, `node-flux-lateral.md`). There, Inundate drains about 0.2 m³/s more into M3 to M5 during the storm. The difference is OpenSWMM's capture, not an error in Inundate.**

## The probe

`scripts/small1d2d/exchange_probe.py WORK --inundate BIN --sizes 2.5,5,10 --rates 100,300,900` sets up a flat 60 m × 60 m square:

- **Ground:** z = 100 m, walls all round, n = 0.03.
- **Mesh:** made with MeshKit 0.2.0.
- **Manhole:** M1 at the centre, a mesh vertex with the node map's CD 0.65 and AREA 1. Its rim is at the ground, and it drains through a 1.0 m pipe at 1 % to a free outfall.
- **Rain:** 40 minutes at 100, 300 or 900 mm/h, which is 0.1, 0.3 or 0.9 m³/s on the pond.

The manhole stays far below its rim, so the exchange is a free orifice on the surface depth. Each run takes a few seconds.

OpenSWMM's surface depth is the depth at the manhole's vertex in its 2D output. Inundate runs the deck converted by `scripts/openswmm2d.py` (5 m cells), and its depth is that of the cell holding M1. Inundate's cells do not change with the mesh size.

Results at 30 and 35 minutes. "Orifice" is `0.65 √(2 g h)` at OpenSWMM's own depth.

| mesh (m) | rain flow (m³/s) | minute | OpenSWMM Q | OpenSWMM h (m) | orifice | Inundate Q | Inundate h (m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2.5 | 0.1 | 35 | 0.069 | 0.0352 | 0.540 | 0.092 | 0.0010 |
| 5 | 0.1 | 35 | 0.084 | 0.0278 | 0.480 | 0.092 | 0.0010 |
| 10 | 0.1 | 35 | 0.096 | 0.0204 | 0.411 | 0.092 | 0.0010 |
| 2.5 | 0.3 | 35 | 0.262 | 0.0823 | 0.826 | 0.318 | 0.0109 |
| 5 | 0.3 | 35 | 0.289 | 0.0594 | 0.702 | 0.318 | 0.0109 |
| 10 | 0.3 | 35 | 0.299 | 0.0405 | 0.579 | 0.318 | 0.0109 |
| 2.5 | 0.9 | 30 | 0.456 | 0.2660 | 1.485 | 0.955 | 0.1100 |
| 2.5 | 0.9 | 35 | 0.465 | 0.3030 | 1.585 | 0.971 | 0.1136 |
| 5 | 0.9 | 35 | 0.464 | 0.2945 | 1.563 | 0.971 | 0.1136 |
| 10 | 0.9 | 35 | 0.464 | 0.2876 | 1.544 | 0.971 | 0.1136 |

The full table, at 10, 20, 30 and 35 minutes, is the script's output.

## What it shows

- **OpenSWMM passes far less than its orifice.** At 0.1 and 0.3 m³/s it needs 2 to 8 cm of ponding to pass what the orifice passes at 1 cm. The finer the mesh, the more ponding it needs.
- **At 0.9 m³/s its intake levels off near 0.46 m³/s on every mesh,** while the pond rises past 0.3 m. The pipe is not the limit:
  - A 1.5 m pipe takes in 0.478 m³/s at 39 minutes, against 0.471 m³/s for the 1.0 m pipe.
  - A drop of 3 m instead of 1 m takes in 0.485 m³/s.
  - In each case the manhole is 0.2 to 0.3 m deep, far below its 2 m rim.
- **The water is taken from one triangle.** At 0.3 m³/s, the first triangle at the vertex is 4.5 mm deep while the others are 5 to 6 cm. That triangle is the first of the vertex's triangles in OpenSWMM's output. Its capture is then limited by how fast the surface refills that triangle. That would explain the dependence on the mesh at low flows. The 0.46 m³/s ceiling is not explained by this. OpenSWMM's engine source was not available here, so these are readings of its outputs, not of its code.
- **Inundate takes in the rain's flow at about 1 cm of ponding,** as the orifice requires (0.65 √(2 g × 0.0109) = 0.30 m³/s). Its reported exchange is within 6 % of the orifice at its reported depth.

## Consequence for the small 1D/2D models

**Corrected by `small1d2d-grid-study.md`.** With the orifice alone, Inundate's intake at M4 and M5 is not converged on 5 m cells, and it falls by half on 1.3 m cells. So part of the gap this section gives to OpenSWMM is Inundate's coarse cells over-capturing. The flat-pond readings above stand.

During the storm on plane_h10, OpenSWMM's surface depth at M5's vertex is 8 to 11 cm and its intake into M5 is 0.18 to 0.31 m³/s. Its own orifice would pass 0.8 to 0.95 m³/s there. Inundate's surface at M5 is 6 to 7 cm and its intake about 0.43 m³/s, which is what the orifice passes against its surcharged M5.

So Inundate fills M4 and M5 to the rim, while OpenSWMM's water stays on the street and leaves by the east edge (930 m³ in OpenSWMM). The remaining depth differences at M3 to M5 come from OpenSWMM capturing less than its specified orifice. Matching them would mean copying that behaviour, which is not the specified exchange law. Inundate keeps the orifice of spec 7.

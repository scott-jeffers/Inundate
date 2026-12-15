# Manhole capture fitted to HEC-22, independent of the grid (2026-12-15)

**A manhole can now capture what HEC-22 says its grate takes, and get the same answer on any cell size from 2.6 m down to 0.32 m. It takes two opt-in keys (spec 7). `capture_radius` spreads the capture over a disc of fixed radius, here 2 m. `capture` holds a curve fitted on the inlet probe so that the probe captures HEC-22's flow.**

- **The probe.** The fitted curve captures within about 5 % of HEC-22 from 0.01 to 0.2 m³/s on 1.3 to 0.32 m cells.
- **plane_h5.** M4 and M5 peak at 1.73 and 1.64 m on both 2.6 m and 1.3 m cells, within 2 mm. Single-cell exchange moved them by 0.35 to 0.65 m over the same step.

## Why a disc, and why a fitted curve

The earlier notes found two problems (`inlet-capture-probe.md`, `inlet-capture-curve.md`).

- **The 1 m² opening is too small a sink.** Read only at the cells under the opening, the capture draws those cells down. Above about 0.1 m³/s, even an unlimited sink there takes less than HEC-22.
- **The depth the curve reads.** HEC-22's curve is written for the depth of the approaching flow at the street line. In the model the curve can only read the cells it links to.

**A wider disc lets the 2D surface deliver HEC-22's capture.** On the probe (plane_h5's street, n 0.015), a near-unlimited sink spread over a 2 m disc reaches HEC-22's capture at every inflow tried, from 0.005 to 0.4 m³/s. Over the 1 m² opening it falls 17 to 27 % short from 0.1 m³/s up (0.64 m cells).

**A wider disc reads shallower water.** On a V street, the cells beside the street line hold less water, so HEC-22's own curve read over the disc captures less. The radii 1.1, 2 and 3 m capture 26, 21 and 15 % at 0.05 m³/s. The capture is grid-stable to ±0.01, but it is not HEC-22's.

**So the curve is fitted.** `scripts/small1d2d/calibrate_capture.py` runs the probe with the street's slopes and roughness at several inflows. At each inflow it scales the curve at the street-line depth by HEC-22's capture over the probe's, until they agree. Each run takes about a second on 0.64 m cells.

## Probe: the fitted curve across grids (n 0.015, 2 m disc, fitted on 0.64 m cells)

The fit converged to within 5.1 % of HEC-22 at 0.64 m cells over 0.005 to 0.4 m³/s.

| inflow (m³/s) | HEC-22 | 2.6 m | 1.3 m | 0.64 m | 0.32 m |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 78 % | 87 % | 73 % | 79 % | 85 % |
| 0.05 | 56 % | 46 % | 57 % | 57 % | 58 % |
| 0.2 | 37 % | 38 % | 39 % | 39 % | 39 % |

At 0.05 m³/s, 2.6 m cells read low, because a 2 m disc covers only a few such cells. At 0.01 m³/s the fitted curve's first segments are steep, and the capture varies by ±7 % between grids.

## plane_h5 (n 0.05; curve fitted on the probe with n 0.05, within 1.0 %)

**Correction (2026-12-15).** plane_h5's street cells are n 0.03, not 0.05. The automatic fit with the right n is in `inlet-capture-auto.md`. The runs below stand as runs of a curve fitted for n 0.05.

Every manhole has the same fitted curve and a 2 m disc. There is no weir, so flow out of a manhole is the orifice alone. Peak depths are in m (rims at 2.0) and P5's peak flow in m³/s:

| capture | cells | M1 | M2 | M3 | M4 | M5 | P5 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HEC-22, fitted, 2 m disc | 10.5 m | 2.112 | 2.069 | 2.050 | 1.595 | 1.431 | 0.895 |
| HEC-22, fitted, 2 m disc | 5.1 m | 2.097 | 2.087 | 2.091 | 1.767 | 1.653 | 0.951 |
| HEC-22, fitted, 2 m disc | 2.6 m | 2.097 | 2.095 | 2.102 | 1.728 | 1.635 | 0.946 |
| HEC-22, fitted, 2 m disc | 1.3 m | 2.098 | 2.097 | 2.106 | 1.730 | 1.635 | 0.946 |
| orifice, footprint | 2.6 m | 2.115 | 2.090 | 2.109 | 2.032 | 1.917 | 1.017 |
| orifice, footprint | 1.3 m | 2.120 | 2.098 | 2.111 | 2.018 | 1.871 | 1.005 |
| orifice, footprint | 0.64 m | 2.124 | 2.098 | 2.098 | 1.613 | 1.581 | 0.930 |

Water taken in over the hour (m³; M1 negative, as overflow onto the street) on 2.6 m and 1.3 m cells: M4 332 and 338, M5 345 and 343. The 10.5 m cells are wider than the disc, so the capture reads whole 10.5 m cells and comes out lower. The 10.5 m run also had 4 unconverged linear solves. The 0.64 m run was not repeated (about 2.5 h).

## Limits

- **The fit is street-specific.** It depends on the street's slopes, roughness and the grate, as HEC-22 does, and it assumes the inlet sits on a street like the probe's. A different street needs its own fit.
- **On-grade only.** The fit is for an on-grade grate. In a sag or a pond, deep water is the orifice's: the curve continues along its last segment, and the lesser of the two applies.
- **Kinks.** Curves that flatten to near-zero slope at small heads act as fixed-rate sinks. One such test curve stalled the nested Newton solve. The fitted curves here ran on every grid.

## Commands

```
python scripts/small1d2d/calibrate_capture.py WORK --inundate BIN --sl 0.01 --sx 0.01 --n 0.05 --sides 2 --radius 2.0 --cell 0.64 --flows 0.01 0.02 0.05 0.1 0.2 0.4 0.8
python scripts/small1d2d/inlet_probe.py WORK --inundate BIN --capture WORK/capture.json --capture-radius 2.0 --q 0.05 --cells 2.6 1.3 0.64 0.32
```

Inundate main at 2c05785 with this change, on one thread.

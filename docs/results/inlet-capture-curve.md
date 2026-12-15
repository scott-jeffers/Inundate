# A capture curve makes manhole intake grid-independent, but not yet HEC-22's (2026-12-15)

**The new opt-in capture curve sets a manhole's intake as a function of the head over its rim, in place of the weir (spec 7). On the one-manhole street probe (`inlet-capture-probe.md`) it converges as the cells shrink, which the orifice alone does not.**

| inflow | cells | 2.6 m | 1.3 m | 0.64 m | 0.32 m |
| :--- | :--- | ---: | ---: | ---: | ---: |
| 0.05 m³/s | orifice | 92 % | 59 % | 79 % | 70 % |
| 0.05 m³/s | HEC-22 curve | 27 % | 27 % | 25 % | 24 % |

**The catch.** The curve reads the depth of the cells under the opening. HEC-22 writes its curve for the depth of the approaching gutter flow. Read at the cells, HEC-22's curve captures only 40 to 50 % of what HEC-22 gives, because the capture draws the cells down. Above about 0.1 m³/s, the 1 m² footprint cannot receive HEC-22's capture even with an unlimited sink. A curve that matches HEC-22 needs reading on the approaching flow; that is the next design step.

## Runs

- **Probe.** `scripts/small1d2d/inlet_probe.py WORK --inundate BIN --footprint --capture CURVE.json --q Q`, on the 40 m × 20 m stretch of plane_h5's street. The ground falls 1 % along the street and 1 % toward it from each side, n is 0.015, and one manhole has a 1 m² opening that drains freely. Steady intake is the mean over the last 300 of 1,200 s.
- **Curve.** `scripts/hec22_capture.py --sx 0.01 --sl 0.01 --n 0.015 --length 1.0 --width 1.0 --sides 2 --json`. This is HEC-22's on-grade grate (P-50 bar, the default) in the V street: each side carries half the flow and sees half the grate. It is a port of EPA SWMM 5.2.4 `inlet.c`. At 0.05 m³/s the gutter runs 3.2 cm deep, and HEC-22 captures 0.0278 m³/s (56 %).
- **Engine.** Inundate main at 71f8bf4 with this change, on one thread.

## Capture as a share of the inflow

| inflow (m³/s) | HEC-22 | 2.6 m | 1.3 m | 0.64 m | 0.32 m |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 78 % | 19 % | 34 % | 30 % | 32 % |
| 0.05 | 56 % | 27 % | 27 % | 25 % | 24 % |
| 0.2 | 37 % | 23 % | 18 % | 16 % | 15 % |

The steps between grids shrink: at 0.2 m³/s they are 0.045, 0.02 and 0.008 of the inflow. The 2.6 m cells differ most at the smallest flow. A cell wider than the gutter's spread averages the gutter's depth with shallower water beside it. With the orifice alone at 0.05 m³/s the capture was 92, 59, 79, 70 and 59 % on 2.6 to 0.16 m cells (`inlet-capture-probe.md`).

## Why it falls short of HEC-22

**The depth the curve reads.** HEC-22 gives capture against the approach depth: 3.2 cm at 0.05 m³/s. The cells under the opening hold 2.2 to 2.4 cm with the curve applied, because the capture draws them down. So the curve, read there, gives less than HEC-22.

**The footprint's limit.** A curve that saturates at HEC-22's capture after a few millimetres of depth acts as a near-unlimited sink. With it, the cells under the opening drain to 2 to 9 mm, and the intake is what reaches them:

| inflow (m³/s) | HEC-22 capture | 1.3 m cells | 0.64 m cells |
| ---: | ---: | ---: | ---: |
| 0.005 | 0.0043 | 0.0038 | 0.0036 |
| 0.02 | 0.0138 | 0.0133 | 0.0131 |
| 0.05 | 0.0278 | 0.0275 | 0.0234 |
| 0.1 | 0.0460 | 0.0401 | 0.0380 |
| 0.2 | 0.0746 | 0.0585 | 0.0572 |
| 0.4 | 0.1191 | 0.0931 | 0.0866 |

From about 0.1 m³/s, HEC-22 counts more side flow than reaches a 1 m² region of the 2D surface. No curve read at those cells can reach it.

**Kinks.** A first attempt at this sink used a curve with a sharp kink: full capture by 0.5 mm, then flat. It stopped the nested Newton solve (inner iterations stalled at a residual ratio of 0.89). The smooth curves here, and HEC-22's curve at 2 mm steps, ran on every grid.

## What follows

- **The feature.** The capture curve is usable as it stands for a capture rating (an inlet's measured or manufacturer's curve on the depth at the inlet). It gives a grid-converged intake.
- **HEC-22 itself.** The curve must be read on the approaching flow, not the drawn-down cells: for example the depth or the flux over a ring of cells around the footprint, at a fixed distance in metres. That changes the exchange from a two-volume link, so it is a design step of its own.

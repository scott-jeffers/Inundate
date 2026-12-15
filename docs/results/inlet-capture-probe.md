# Why a manhole's capture keeps falling on fine cells (2026-12-14)

**On plane_h5, with the orifice alone and the inlet footprint (spec 7), M4 and M5 peak about 0.4 m lower on 0.64 m cells than on 1.3 m cells (`small1d2d-grid-study.md`). A one-manhole probe reproduces this in seconds. The fall is not in the exchange law. The cells under the opening are drained to under a millimetre, so the opening takes whatever water reaches it, and the 1 mm regularization of the orifice changes nothing. The street flow approaching the opening is the same on every fine grid. What changes with the cell size is how much flow from beside the opening is drawn in. A cell of size `Δx` at the edge of the opening drains water from up to a cell's width outside it. That side capture shrinks with the cells, and the capture is levelling off: 82, 67 and 59 % of the inflow on 0.64, 0.32 and 0.16 m cells, the steps roughly halving (a first-order extrapolation gives about 51 %). FHWA HEC-22's empirical efficiency of a grate of the same size in this flow is about 62 %. So the fine grids are not starving the inlet. The coarse ones over-capture, by drawing on water beside the opening.**

## The probe

`scripts/small1d2d/inlet_probe.py WORK --inundate BIN [--footprint] [--cells ...] [--length L --width W --x X]` builds a stretch of plane_h5's street:

- **Ground:** `z = 100 − 0.01 x + 0.01 |y − 100|`, so the street slopes 1 % lengthwise and 1 % from each side. The street line runs mid-cell, as in plane_h5. Manning n is 0.015.
- **Inflow:** a steady 0.05 m³/s spread across the upstream edge. It leaves through Manning sheet-flow outflows (slope 0.01) along the downstream edge.
- **Manhole:** one manhole on the street line with plane_h5's opening (1 m², orifice `c_o` 0.65, rim at the ground). It drains through a 0.6 m pipe to a free outfall, so it never surcharges and the capture is the inlet's alone.

Each run lasts 1,200 s. The intake reported is the mean over the last 300 s, by which time the flow is steady.

## Capture against cell size (share of the 0.05 m³/s inflow)

The domain is 40 m × 20 m with the manhole at x = 20 m, or 20 m × 10 m with it at x = 12 m:

| cell (m) | one cell, 40 × 20 | footprint, 40 × 20 | footprint, 20 × 10 |
| ---: | ---: | ---: | ---: |
| 5.0 | 0.000 | 0.877 | |
| 2.6 | 0.916 | 0.916 | |
| 1.3 | 0.590 | 0.590 | |
| 0.64 | 0.238 | 0.788 | 0.820 |
| 0.32 | 0.168 | 0.695 | 0.673 |
| 0.16 | 0.082 | 0.589 | 0.592 |

- **One cell:** the single-cell link is the point sink of the earlier grid study. Its capture falls to nothing.
- **5 m cells, one cell:** the cell's bed at its centre lies 2.5 cm below the opening's rim, and the street flow (3 cm deep) does not reach the rim, so the link never runs.
- **The footprint up to 1.3 m:** the opening lies inside one cell up to 1.3 m, so the footprint is the single cell there.
- **Position:** moving the manhole from x = 20.0 to 20.48 m changes the capture by up to 0.08 on 1.3 m cells and 0.03 on 0.64 m cells.

## What it is not

- **The orifice law.** The cells under the opening hold 0.0 to 3 mm of water. The opening's capacity at that depth, `0.65 √(2 g h)` per m², far exceeds what arrives. So the intake is what reaches those cells across their faces. Lowering the orifice's regularization head from 1 mm to 0.01 mm changes the capture by under 0.03 (0.938, 0.562, 0.783 and 0.702 on 2.6 to 0.32 m cells, against 0.916, 0.590, 0.788 and 0.695).
- **The approaching flow.** Two metres upstream of the opening, the gutter flow is 3.1 cm deep and 0.50 m/s on 0.64, 0.32 and 0.16 m cells. 40.8 to 40.9 % of it runs within the opening's width (1.13 m) on all three. Izzard's spread for this street gives 40.8 % for the same width, using the HEC-22 frontal ratio `E_o = 1 − (1 − W/T)^{8/3}` with T = 3.16 m per side.

## What it is

The flow within the opening's width falls in: that is 41 %. The rest is side flow, running beside the opening and toward the street line. A cell under the opening's edge is drained, so the cells beside it drain into it across their shared face. The water drawn in this way comes from about one cell's width outside the opening. With 0.64 m cells that adds 0.38 of the inflow to the frontal 0.41; with 0.16 m cells, 0.18.

How much side flow a real opening takes is a property of the inlet, not of the grid. HEC-22's side-flow efficiency for a grate of length L is `R_s = 1 / (1 + K_u V^{1.8} / (S_x L^{2.3}))`, with `K_u` = 0.0828 in SI units. With V = 0.50 m/s, `S_x` = 0.01 and L = 1.13 m (a square of the opening's area), `R_s` = 0.36. The total efficiency is `E = E_o + R_s (1 − E_o)` (splash-over ignored, so `R_f` = 1), which gives 0.62. HEC-22 is fitted to bar grates in curb gutters, not a disc in a V street, so it is a reference for the order of the answer, not a target.

## Consequences

- **The 1.3 m footprint peaks on plane_h5 over-capture.** Peaks of about 2.0 m at M4 and M5 come from cells as wide as the opening, which hand it side flow it would not take. The 0.64 m peaks (1.61 and 1.58 m) are closer to the converged answer, but not at it.
- **Converged capture needs very fine cells.** On the 1 to 5 m cells that catchment models use, a cell-based exchange cannot hold a converged capture: the opening is smaller than the cells.
- **A grid-independent alternative.** Compute the capture from the approaching flow with an inlet-efficiency law (as HEC-22 does), rather than from the cells' depth. That is a change to spec 7, not made here.

A 0.08 m run (about an hour) was lost to a container restart, so the extrapolation is not yet checked.

## Runs

Inundate main at e3cfb23, one thread. Wall times are recorded with each row in the probe's output. They are not timing claims.

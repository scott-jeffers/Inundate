# EPA SWMM cross-section shapes (`.inp` `[XSECTIONS]`)

Inundate now reads every EPA SWMM 5 shape except `CUSTOM`, `IRREGULAR`, `STREET` and `FORCE_MAIN` (spec 3.3 and 8). This file records how the shapes were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-shapes` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4, from the `v5.2.4` tag of `USEPA/Stormwater-Management-Model` (public domain): its `xsect.c` built with `scripts/swmm_xsect_reference.c`, and full runs through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py`).

## 1. Geometry against `xsect.c`

`crates/inundate-geom/tests/swmm_shapes.rs` compares Inundate's area, hydraulic radius and free-surface width with EPA SWMM's `xsect_getAofY`, `xsect_getRofY` and `xsect_getWofY` at 101 depths of 22 sections. Worst differences, relative to the full area, full radius and widest width:

| Shape | Area | Radius | Width | Why it differs |
| :--- | :--- | :--- | :--- | :--- |
| Ten tabulated shapes (egg, horseshoe, gothic, catenary, semi-elliptical, basket-handle, semi-circular, both ellipses, arch; custom and standard sizes) | ≤ 4.1e-16 | ≤ 3.3e-16 | ≤ 1.2e-15 | Same tables, same interpolation |
| `TRIANGULAR`, `PARABOLIC` | ≤ 1.5e-16 | ≤ 1.9e-16 | 0 | |
| `RECT_TRIANGULAR` | ≤ 1.6e-16 | ≤ 2e-16 below 98 % full | 0 | EPA SWMM ramps the lid in above 98 % of the full area; Inundate counts it when full |
| `RECT_ROUND` | 1.5e-16 | 1.9e-16 above the arc | 0 | Within the arc EPA SWMM's radius is wrong (below) |
| `MODBASKETHANDLE` | 1.6e-16 | 4.0e-4 | 0 | EPA SWMM inverts its circle tables for the top arc |
| `POWER` (exponents 1.5 and 0.5) | ≤ 1.2e-16 | 1.3e-4, 2.6e-5 | ≤ 3e-16 | EPA SWMM sums 50 chords for the perimeter |
| `FILLED_CIRCULAR` (3 ft, filled 0.5 and 2 ft) | 9.3e-4, 2.2e-3 | see below | 6.5e-2, 7.4e-2 | EPA SWMM interpolates its circle tables; Inundate's circles are exact |

**Two EPA SWMM 5.2.4 defects** (pinned by tests, not reproduced):

1. **`RECT_ROUND`, within the bottom arc.** `rect_round_getRofY` returns `r (1 − sin θ)/(2θ)`; the circular segment's radius is `r (1 − sin θ/θ)/2`. In the test section (3 ft high, 2 ft wide, 1.5 ft radius, arc 0.38 ft deep) EPA SWMM's radius is 1.14 ft at 0.03 ft deep, where the true value is 0.020 ft. It then falls as the depth rises, to 0.013 ft at 0.33 ft deep (true: 0.209 ft). `dwflow.c` uses this function for friction (`getHydRad`), so shallow flow in such a conduit has almost no friction in EPA SWMM.
2. **`FILLED_CIRCULAR`, the sediment surface.** `xsect_setParams` sets `yBot`, then takes the sediment surface's width from `xsect_getWofY(xsect, yBot)`, whose `FILLED_CIRCULAR` branch adds `yBot` again: the width is read at `2 yBot/(D + yBot)` of the diameter. Every wetted perimeter is off by the difference: +0.47 ft for a 3 ft pipe filled 0.5 ft (radii 9 % low at mid depth), −0.43 ft filled 2 ft (radii 12 % high). After removing that offset, EPA SWMM's perimeters match Inundate's to within its circle tables (residual under 0.02 ft up to 90 % of the diameter).

## 2. Steady flow against full EPA SWMM runs

`crates/inundate-io/tests/swmm/shapes_steady.inp`: 21 independent chains, each a junction, one 500 ft conduit (slope 0.002, n = 0.013) and a free outfall, with 4 cfs of constant inflow for four hours. Every shape's conduit is in the deck, plus the circle, closed rectangle and trapezoid that Inundate read before, as controls. Command: `inundate run shapes_steady.inp` (defaults: 10 s steps at most, conduits over 150 m split, so each is two segments). Mass error 7.5e-7 m³ against 34,252 m³ of inflow.

Every conduit carries 4.0000 cfs at four hours in both engines. Upstream junction depth at four hours:

| Shape | EPA SWMM (ft) | Inundate (ft) | Difference |
| :--- | ---: | ---: | ---: |
| `CIRCULAR` (control) | 0.7655 | 0.7301 | −4.6 % |
| `RECT_CLOSED` (control) | 0.7591 | 0.6980 | −8.1 % |
| `TRAPEZOIDAL` (control) | 0.5840 | 0.5472 | −6.3 % |
| `TRIANGULAR` | 1.4328 | 1.3651 | −4.7 % |
| `RECT_TRIANGULAR` | 1.0028 | 0.9620 | −4.1 % |
| `RECT_ROUND` | 0.8281 | 0.7831 | −5.4 % |
| `MODBASKETHANDLE` | 0.5345 | 0.4843 | −9.4 % |
| `FILLED_CIRCULAR` | 1.1170 | 0.5339 | −52.2 % |
| `PARABOLIC` | 0.6619 | 0.6281 | −5.1 % |
| `POWER` | 0.7789 | 0.7441 | −4.5 % |
| `EGG` | 1.1964 | 1.1293 | −5.6 % |
| `HORSESHOE` | 0.6542 | 0.6181 | −5.5 % |
| `GOTHIC` | 0.8250 | 0.7861 | −4.7 % |
| `CATENARY` | 0.6635 | 0.6369 | −4.0 % |
| `SEMIELLIPTICAL` | 0.6166 | 0.5759 | −6.6 % |
| `BASKETHANDLE` | 0.7087 | 0.6566 | −7.3 % |
| `SEMICIRCULAR` | 0.5278 | 0.4634 | −12.2 % |
| `HORIZ_ELLIPSE` | 0.6865 | 0.6561 | −4.4 % |
| `VERT_ELLIPSE` | 0.9830 | 0.9308 | −5.3 % |
| `ARCH` (2 × 3 ft) | 0.5916 | 0.5598 | −5.4 % |
| `ARCH` (size code 20) | 0.8032 | 0.7679 | −4.4 % |

**What it shows.** The new shapes fall in the band of the three controls, whose geometry is not in question. So the differences belong to the two methods' treatment of a short conduit draining freely (the same open question as B-EXTRAN-001, `stage1b-extran.md`), not to the shapes. With one segment per conduit (`--max-segment none`) the controls move to +6.2 % (circle), +7.4 % (rectangle) and +7.4 % (trapezoid): the sign of the difference depends on Inundate's discretization. The wide, shallow sections (`SEMICIRCULAR`, the closed rectangle, `MODBASKETHANDLE`) differ most. `FILLED_CIRCULAR` is the exception, and is EPA SWMM's perimeter defect: at this depth its radii are 12 % low, which deepens the flow.

`tests/inp_swmm.rs` holds this run to its result: every conduit at 4 cfs in both engines, and every upstream depth within 13 % of EPA SWMM's except `FILLED_CIRCULAR`.

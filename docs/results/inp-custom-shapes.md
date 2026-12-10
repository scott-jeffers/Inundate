# `.inp` reader: CUSTOM cross-sections

**Question:** does Inundate read EPA SWMM's `CUSTOM` cross-sections, and how does its geometry compare with EPA SWMM's? Real networks use them for non-circular pipes. The Bellinge model (Pedersen et al. 2021, https://doi.org/10.5194/essd-13-4779-2021) does.

**Inputs.**
- Inundate at the commit of this change.
- EPA SWMM 5.2.4's `shape.c` (`computeShapeTables`, `normalizeShapeTables`, `getNextInterval`, `getWidth`, `getArea`, `getPerim`) and `xsect.c` (`lookup`, `xsect_setCustomXsectParams`), from the `v5.2.4` tag of `USEPA/Stormwater-Management-Model` (public domain). These were ported line by line to Python for this comparison (the port is not part of the repository). A full EPA SWMM build was not available here, so this is a port of its code, not a run of it.
- Three shapes, sampled at 101 depths:
  - an egg, 1.5 m high, with 14 curve points;
  - a box with chamfered bottom and top corners, 2 m high;
  - a rectangle, 2 m by 1.5 m.

## Method

Inundate takes the curve's polyline as the shape (spec 3.3). Areas are the integral of the width. The wetted perimeter is the bottom, the sides of each segment and any ledge, plus the lid when full. EPA SWMM samples the same polyline into 51-entry tables of area, hydraulic radius and width, then interpolates them.

## Results

Largest difference below full depth, as a fraction of the full value:

| Shape | Area | Hydraulic radius | Width |
| :--- | :--- | :--- | :--- |
| egg | 6.2e-4 (at 97 % of full) | 8.4e-3 (95 %) | 2.8e-2 (95 %) |
| chamfered box | 1.0e-4 | 0.135 (99 %); 5.4e-4 below 97 % | 1e-15 |
| rectangle | 6e-16 | 0.136 (99 %); 8.6e-4 below 97 % | 0 |

- **Area** agrees to the sampling error of EPA SWMM's 51-point table.
- **Hydraulic radius near the crown.** EPA SWMM adds the lid to the perimeter in its last table entry, so between 98 % and 100 % of full depth its interpolated radius falls linearly towards the full-pipe value. Inundate counts the lid only when full, as for every closed section (`RECT_CLOSED`, spec 3.3). For the rectangle at 99 % of full depth, the exact radius is 2.97 / (1.5 + 3.96) = 0.544 m. EPA SWMM gives 0.486 m.
- **Width** differs where the curve has a corner between table depths (the egg at 95 %). Inundate's width is the polyline's.

## Tests

- `custom_rectangle_and_trapezoid_are_exact` and `custom_polygon_converges_to_its_circle` (`crates/inundate-geom/src/shape.rs`). The second gives a 400-sided polygon within 10⁻⁴ of its circle.
- `custom_curve_edges_follow_epa_swmm_or_are_refused`: the start, end and crossing rules, and invalid curves.
- `width_integrates_to_area` covers two CUSTOM shapes.
- The random volume-function property tests (`crates/inundate-geom/tests/properties.rs`) now draw CUSTOM shapes, widening and narrowing, so the solver's hypotheses are checked on them.
- `reads_custom_shapes_from_their_shape_curves` (`crates/inundate-io/src/inp.rs`): a CUSTOM box has `RECT_CLOSED`'s geometry exactly, and a missing or non-`SHAPE` curve is an error.

`Section`, `Shape` and `Conduit` are no longer `Copy`, because a CUSTOM shape holds its curve. The change is mechanical. The benchmark gate passes 13/13 with every results file byte-identical to `main`.

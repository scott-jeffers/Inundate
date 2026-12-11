# Surfaces from terrain (spec 7)

## Why

Saturday-SWMM's Exton_2D demo is a real catchment: a lidar surface, a Manning's n per mesh triangle, a 1D network in an EPA SWMM file, and 305 edges where water leaves the mesh. To run it on Inundate's grid, a coupled model has to read all four. Before this change it took only an analytic bed, a single n, a network written in JSON and straight normal-depth sides.

## What Inundate does

- **Bed.** The bed is an ESRI ASCII grid in metres whose pixels are the subgrid's pixels. Nothing is resampled: a grid that does not align with the cells, has the wrong pixel size, or leaves a pixel without data is refused. Ground outside the model is given as high wall pixels, which hold no water and pass none.
- **Manning's n.** One value per cell, from a grid with the cells' size. A face takes the mean of its two cells, which is exact for a single n.
- **Network.** Read from an EPA SWMM file (`network_inp`), split as `inundate run` splits it. A node joined to the surface by a manhole has its flooding link closed, so surcharge leaves through the manhole onto the surface.
- **Outflow points.** Each drains the cell that holds it by `Q = w h^{5/3} √S / n`. This is an outlet with `b = 5/3`, solved exactly, like a `normal_depth` edge. Its flow counts in the boundary outflow.

## Checks

In `crates/inundate-io/src/coupled.rs`, module `terrain_tests`:
- `grids_reproduce_the_formulas`: a bed grid holding a plane's pixel values, and an n grid of one value, build the plane-bed, single-n yard to round-off (cell beds within 10⁻¹² m). The runs take the same number of steps and give the same outflow within 10⁻⁹ relative.
- `refuses_grids_that_do_not_fit`: pixels the wrong size, misaligned, missing data, too small to cover the surface, an n grid with pixels that are not cells, and a missing file are all refused.
- `outflow_point_drains_by_sheet_flow`: a level pond of 200 m² drains through a 0.2 m outflow point (S = 0.004, n = 0.05). The surface volume lost equals the reported outflow within 10⁻⁹ relative. After 3600 s the depth is 0.0827253 m, against 0.0827231 m from the exact solution of `A dh/dt = −c h^{5/3}`, a difference of 2.7 × 10⁻⁵ relative (test bound 10⁻³).
- `network_from_an_inp_file`: the yard's network written as an EPA SWMM file builds the same coupled model as the JSON network. The manhole exchange at 600 s and the outflow agree within 10⁻⁶. The flooding link is closed and the mass error is below 10⁻⁹ m³. Giving both forms of network is refused.

Existing results are unchanged: the benchmark gate (`SKIP_SLOW=1`) passes 13 of 13 with no metric changed (relative 10⁻⁶), A12-010, A12-011 and A12-012 included.

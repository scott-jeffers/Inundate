# Conduits of several barrels (spec 3.3)

## Why

Saturday-SWMM's Exton_2D demo model has 18 conduits of two or more barrels, and Inundate refused them. Culverts and box sections under roads are commonly laid as several barrels.

## What Inundate does

A conduit of `N` barrels keeps one link, whose section is `N` copies of one barrel (`Section::Barrels`). Area, wetted perimeter, free-surface width, pressure area and volume are `N` times one barrel's. The hydraulic radius, velocity, hydraulic depth and critical depth are therefore one barrel's at `Q/N`. This is EPA SWMM's treatment: `dwflow.c` solves one barrel's momentum and multiplies its flow, `dqdh` and volume by the barrels, and `dynwave.c` multiplies the end surface areas.

As in EPA SWMM (`link.c`, `link_readXsectParams`), the count is read for conduits only, and not for `IRREGULAR` sections; a count below one is an error.

## Checks

The deck is `crates/inundate-io/tests/swmm/barrels.inp`, with EPA SWMM 5.2.4 results in `barrels.report.csv` and the test `barrels_carry_their_share_at_one_barrels_depth`. Each pair is one barrel at flow `Q` beside `N` barrels at `N Q`. Depths are upstream depths after 6 h (ft), from `inundate run barrels.inp --dt-max 5 --courant 0.9 --max-segment 150`.

| Pair | Inundate, 1 barrel | Inundate, N barrels | Reference | EPA SWMM, 1 / N barrels |
| :--- | ---: | ---: | ---: | ---: |
| 5 × 3 ft box, 20000 ft at 0.1 %, 20 cfs; 3 barrels at 60 cfs | 1.380635 | 1.380635 | normal depth 1.380582 | 1.928047 / 1.928044 |
| 2 ft pipe, 20000 ft at 0.1 %, 6 cfs; 2 barrels at 12 cfs | 1.401946 | 1.401946 | normal depth 1.401887 | 1.884818 / 1.894034 |
| 2 ft pipe, 1000 ft, full under a fixed outfall head, 10 cfs; 2 barrels at 20 cfs | 5.954206 | 5.954206 | 4 ft + friction head 1.953991 = 5.953991 | 5.953987 / 5.953987 |

- Each pair agrees to 10⁻⁹ ft, and every link carries its inflow.
- The free-surface reaches stand at Manning's normal depth to 6 × 10⁻⁵ ft. EPA SWMM's upstream depths are higher because it routes each 20,000 ft conduit as one element; Inundate splits it into 150 ft segments (spec 3.1). Under `--swmm5`, which does not split, Inundate gives 1.922358 / 1.922362 and 1.890706 / 1.890716, near EPA SWMM's.
- EPA SWMM's own circular pair differs by 0.009 ft after 6 h; its box pair by 4 × 10⁻⁶ ft.
- The full pipes stand at the friction head of Manning's formula, in both engines.

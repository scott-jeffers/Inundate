# Local losses, EPA SWMM's `[LOSSES]` (spec 3.1, 8)

## Why

Benchmark1D2D B-RTC-001 (pump station rules, EPA SWMM parity) gives 84 conduits entry and exit losses of 0.2, and Inundate refused the `[LOSSES]` section. Local losses at manholes, bends and transitions are a standard part of EPA SWMM models.

## What Inundate does

As in EPA SWMM 5.2.4 (`dwflow.c`, `findLocalLosses`, the term `dq5`), a conduit loses `K_entry u_from²/2g + K_exit u_to²/2g + K_avg u²/2g` over its length. In the momentum equation that is a rate `γ_L = Σ K |Q| / A / (2 L)` added to the friction rate and made implicit in the new flow with it (spec 4.1). The end areas are the areas at the conduit's end depths, floored at the area at critical depth where an end is shallower than the flow's critical depth (the floor the advection's end fluxes use). A split conduit keeps the entry loss on its first segment and the exit loss on its last, and shares the average loss by length. A `YES` in the flap gate field is a flap gate on the conduit (on the last segment of a split one). A seepage rate other than zero, and losses on a link that is not a conduit, are refused by name. The frozen `--swmm5` mode refuses decks with losses.

A deck without `[LOSSES]` runs exactly as before: the term is skipped when all three coefficients are zero.

## Checks

- **Exact, surcharged chain** (`crates/inundate-hydraulics/tests/step.rs`, `local_losses_raise_a_surcharged_grade_line`): A1D-002's five full 0.6 m pipes with `K_entry 0.5, K_exit 1.0, K_avg 0.3`. Each manhole stands `1.8 u²/2g` above A1D-002's reference for every pipe below it, to 1e-7 m.
- **Against EPA SWMM 5.2.4** (`crates/inundate-io/tests/swmm/losses.inp`, results `losses.report.csv` from `scripts/swmm_reference.py report`, test `local_losses_raise_the_grade_line_as_epa_swmm_does`). Each pair is the same conduit without and with losses; the table gives the upstream junction's depth after 4 h (ft), from `inundate run losses.inp` (default options, 150 m segments).

| Pair | Inundate, no loss / loss | rise | EPA SWMM, no loss / loss | rise |
| :--- | ---: | ---: | ---: | ---: |
| full 2 ft pipe, 1000 ft, 8 cfs, `0.5 / 1.0 / 0.3` | 5.250692 / 5.432083 | 0.18139 | 5.250552 / 5.431797 | 0.18125 |
| backwater, 2 ft pipe, 1000 ft at 0.02 %, 4 cfs, `0.5 / 0.5 / 0.2` | 1.496916 / 1.535584 | 0.03867 | 1.510746 / 1.550995 | 0.04025 |
| dead end behind a pipe, flap gate / none | 0 / 0.963148 | | 0 / 0.963106 | |

The exact rise of the full pipe is `1.8 u²/2g = 0.18120` ft (`u = 8/π` ft/s). The backwater rise differs by 1.6 × 10⁻³ ft (4 % of the rise), against a 0.014 ft difference in the depths without losses; the cause was not isolated (the engines' end and mean depths differ, EPA SWMM setting its end depths by flow class).

All workspace tests pass unchanged.

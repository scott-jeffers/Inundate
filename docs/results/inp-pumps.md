# EPA SWMM pumps (`.inp` `[PUMPS]`)

Inundate now reads EPA SWMM 5 pumps of all five curve types, with their initial status and their startup and shutoff depths (spec 6.1 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-pumps` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`).
- **Deck:** `crates/inundate-io/tests/swmm/pumps.inp` runs for 12 hours with 5 s routing steps. Five wet wells, W1 to W5, are cylindrical storage units 30 ft across with inverts at 100 ft. Each receives the same hydrograph: it rises from 0 to 15 cfs over the first hour, holds 15 cfs for two hours, and falls to 0 over the fourth. W3 starts 2 ft deep. The pumps are:

| Pump | Curve | From → to | What it exercises |
| :--- | :--- | :--- | :--- |
| P1 | `PUMP1`: 5, 15, 25 cfs below 1,000, 3,000 and 6,000 ft³; `OFF`, startup 5 ft, shutoff 1 ft | W1 → outfall held at 112 ft | volume steps, startup and shutoff |
| P2 | `PUMP2`: 4, 12, 20 cfs below 1, 3 and 6 ft | W2 → outfall held at 112 ft | depth steps |
| P3 | `PUMP3`: 30, 20, 5 cfs at 5, 10, 15 ft of head | W3 → outfall held at 110 ft | head curve, an inlet that runs dry |
| P4 | `PUMP4`: 0, 8, 16, 24 cfs at 0, 2, 4, 8 ft | W4 → junction J4 → pipe C4 → free outfall | depth curve, into a volume |
| P5 | `PUMP5`: as P3; `OFF`, startup 4 ft, shutoff 2 ft | W5 → outfall held at 111 ft | variable-speed curve at full speed, cycling on and off |

- **Test:** `crates/inundate-io/tests/inp_swmm.rs`, `pumps_discharge_as_epa_swmm_does`. The reference is `crates/inundate-io/tests/swmm/pumps.report.csv`.

## Results

Command: `inundate run pumps.inp --dt-max 5`. The run took 8,640 steps. The mass error was 7.8e-8 m³ against 22,937 m³ of inflow. EPA SWMM's flow routing continuity error for the deck is −0.208 %. Both engines were compared at every five-minute report time.

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| W3, W4 | 0.003, 0.003 ft | 0.002 / 0.000, 3.750 / 3.750 ft |
| J4, O4 | 0.006, 0.016 ft | 0.963 / 0.963, 0.963 / 0.963 ft |
| P3, P4, C4 | 0.010, 0.010, 0.014 cfs | 15.000 / 15.000 cfs each |
| W2 | 0.024 ft | 2.998 / 3.002 ft |
| W1 | 0.075 ft | 4.244 / 4.209 ft |
| **P1, P2** | **6.5, 6.2 cfs** | **15.000 / 15.000, 15.000 / 19.200 cfs** |
| **P5, W5** | **26 cfs, 1.71 ft** (cycles out of phase) | **25.856 / 26.000 cfs, 4.014 / 4.094 ft** |

The head curve (P3) and the depth curve (P4), with the pipe P4 feeds, agree within 0.03 ft and within 0.1 % of their peak flows. W3 ends its drawdown 0.002 ft deep in Inundate, inside the 1 mm (0.0033 ft) ramp to an empty inlet, and at 0 in EPA SWMM.

### EPA SWMM's levels lag by one routing step

Both engines run 5 s steps. EPA SWMM's levels trail Inundate's by one step from the start. At 300 s, W1 (still filling, its pump off) holds 0.265258 ft in Inundate, which is the exact volume of the hydrograph so far (15 · 300² / 7,200 ft³ over the well's 706.86 ft²). EPA SWMM holds 0.256505 ft at 300 s, and 0.265273 ft at 305 s. Every wet well shows the same lag while filling. One step's inflow at 15 cfs is 0.106 ft of W1. That lag accounts for most of W1's difference while it fills, and it shifts every startup and shutoff by up to a step.

### Step curves (P1, P2): EPA SWMM chatters, Inundate settles on the step

EPA SWMM's type 1 and 2 curves are steps (`table_intervalLookup`). When a well's inflow lies between two steps, no level gives a pump flow equal to the inflow. Inundate replaces each step with a linear ramp over the millimetre below it, and solves the pump exactly inside the nested Newton (spec 6.1). The well rises into the ramp and stays there, and the pump passes exactly the inflow.

- **P2**, from 1.08 h to 3 h: the inflow is 15 cfs, between the 12 and 20 cfs steps either side of 3 ft. In Inundate, W2 holds 2.998 ft and P2 carries 15.000 cfs. At 5 s resolution, EPA SWMM's W2 moves between 2.984 and 3.003 ft. Its five-minute reports of P2 take the values 12.0, 12.8 and 19.2 cfs, with a mean of 15.00 cfs over that window.
- **P1**, from 0.5 h to 1 h: the inflow, rising from 7.5 to 15 cfs, lies between the 5 and 15 cfs steps at 1,000 ft³ (1.4147 ft). In Inundate, W1 holds 1.412 to 1.414 ft and P1 carries the inflow. In EPA SWMM, P1 switches between 5 and 15 cfs every few steps, and its five-minute reports read 14, 14, 6, 14, 14 and 14 cfs. At 5 s resolution over that half hour, EPA SWMM's W1 swings between 1.390 and 1.451 ft, and its P1 takes the values 5, 6, 14 and 15 cfs.
- Both engines pump the same volume. P1's total over the run is 159,877 ft³ in Inundate (1.1960 million gallons); EPA SWMM's pumping summary gives 1.196 million gallons.

Before the exact solve, Inundate used the curve's tangent at the start of each step, as it does for other structures. On a flat part of a step curve the tangent has no slope. The level then crossed the 1 mm ramp at every step, and P2 alternated between 12 and 20 cfs at alternate steps, much as EPA SWMM's does.

### Startup and shutoff (P1, P5)

Both engines apply the startup and shutoff depths at the start of each step (EPA SWMM's `link_setTargetSetting`). P5 cycles between 2 and 4 ft through most of the hydrograph. With 5 s reports (the deck with `REPORT_STEP 00:00:05`):

| | Inundate | EPA SWMM |
| :--- | :--- | :--- |
| P5 startups | 48 | 46 (its pumping summary agrees) |
| W5 at the end of the first six startup steps | 3.85 to 3.94 ft | 3.95 to 4.03 ft |
| W5 at the end of the first six shutoff steps | 1.96 to 2.08 ft | 1.91 to 1.98 ft |
| Volume pumped by P5 | 160,032 ft³ | 160,020 ft³ (sum of 5 s reports) |
| Highest W5 | 4.101 ft | 4.118 ft |

A pump that starts runs for the whole step, so each engine overshoots each depth by at most one step: 0.106 ft of inflow above 4 ft, or 0.184 ft of pumping below 2 ft. Both engines stay within those bounds, and the test checks this for both. The one-step lag puts EPA SWMM's cycles 5 s behind Inundate's at first. Each cycle lasts about 300 s, so the small differences accumulate, and by 3 h the two engines' cycles are out of phase. That is why the five-minute reports of P5 and W5 differ by a whole cycle, as do the final levels: once the inflow stops, each well keeps whatever was left after its last shutoff (W5: 2.082 ft in Inundate, 2.787 ft in EPA SWMM; W1: 3.003 ft and 3.078 ft).

The mass balance closes in both engines. For W1, the hydrograph delivers 162,000 ft³. Inundate's final storage (2,122.7 ft³) plus its pumped volume (159,877 ft³) equals 161,999.9 ft³. EPA SWMM's final storage plus its pumped volume is 162,086 ft³. The 86 ft³ excess is within EPA SWMM's own continuity error.

## Effect on the benchmark gate

None. Every Benchmark1D2D case's output is byte-identical to `main` at `0630579`. A1D-004's pump is a head–flow pump given in `network.json`, whose law this change keeps. The gate's summary is unchanged: 13/13 expected passes, with known failures B-EXTRAN-001 and A1F-010.

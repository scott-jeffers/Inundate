# EPA SWMM control rules (`.inp` `[CONTROLS]`)

Inundate now reads EPA SWMM 5 control rules that act on pumps and outlets (spec 6.2 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-controls` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`).
- **Deck:** `crates/inundate-io/tests/swmm/controls.inp` runs for 12 hours with 5 s routing steps. Six wet wells, W1 to W6, are cylindrical storage units 30 ft across. Each receives the hydrograph of the pumps deck: 0 to 15 cfs over the first hour, 15 cfs for two hours, and back to 0 over the fourth. The rules are:

| Rule | Acts on | Premises | Action |
| :--- | :--- | :--- | :--- |
| R1 | pump P1 (type 3), initially off | `SIMULATION TIME > 2` `AND NODE W1 DEPTH > 3` `OR NODE W1 HEAD > 108` | `STATUS = ON`, else `OFF` |
| R2A, R2B | pump P2 (type 5, variable speed) | W2 deeper than 2 ft (priority 1), deeper than 6 ft (priority 5) | `SETTING = 0.8`, else `0.5`; `1.0` |
| R3 | outlet R3, `10 h^0.5` | W3 depth ≥ 0 | `SETTING = CURVE` of W3's depth: 0 at 0 ft, 0.2 at 2 ft, 1 at 4 ft |
| R4 | outlet R4, `10 h^0.5` | W4's inflow above 1 cfs | `SETTING = TIMESERIES`: 1 at 0 h, 0.3 at 2 h, 0.6 at 3 h, 1 at 12 h; else 0 |
| R5 | outlet R5, `10 h^0.5` | W5's depth not 3 ft | `SETTING = PID 0.5 10 0` |
| R6A, R6B | pump P6 (type 3), initially off | W6 deeper than 4 ft `AND` P6 off; P6 open for 20 min `AND` R5's flow above 0.1 cfs (priority 2) | `STATUS = ON`; `STATUS = OFF` |

- **Tests:** `crates/inundate-io/tests/inp_swmm.rs`, `control_rules_act_as_in_epa_swmm`, against `crates/inundate-io/tests/swmm/controls.report.csv`. The evaluation order, priorities, missing values, curves, clock times, `TIMEOPEN` at the start, calendar premises, `RULE_STEP` and the refusals are tested one by one in `crates/inundate-io/src/controls.rs`.

## Results

Command: `inundate run controls.inp --dt-max 5`. The run took 8,640 steps. The mass error was 2.5e-8 m³ against 27,524 m³ of inflow. EPA SWMM's flow routing continuity error for the deck is −0.004 %. Both engines were compared at every five-minute report time.

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| W2, W3, W4, W5 | 0.021, 0.010, 0.011, 0.003 ft | 4.333 / 4.333, 3.503 / 3.503, 15.000 / 15.000, 2.250 / 2.250 ft |
| R3 (curve) | 0.02 cfs | 15.000 / 15.000 cfs |
| R4 (time series) | 0.20 cfs, at 300 s | 17.460 / 17.468 cfs |
| R5 (PID) | 0.02 cfs | 15.000 / 15.000 cfs |
| P2 (priorities, speed), away from its switching depths | 0.02 cfs | 15.000 / 15.000 cfs |
| **P2 at a switching depth** | **3.7 cfs** | |
| **P1, W1; P6, W6** | **22.3 cfs, 0.12 ft; 27.7 cfs, 1.34 ft** (on/off cycles at different instants) | **30.000 / 30.000 cfs, 15.001 / 15.000 ft; 27.704 / 26.634 cfs, 3.852 / 3.544 ft** |

The settings computed from a control curve, a time series and a PID controller agree throughout. R4's largest difference is at the first report time. Both engines open R4 once W4's inflow passes 1 cfs, just after 240 s. Inundate's W4 is a little deeper by then, because EPA SWMM's levels lag by one routing step from the start (`docs/results/inp-pumps.md`).

### On/off rules: the same rule, switched at different instants

Rules R1 and R6 switch whole pumps, and P2's setting changes as W2 crosses 2 ft and 6 ft. A switch happens at the first step whose starting state meets the premise. Because of the one-step lag, the two engines meet a depth premise up to a step apart. A pump that then runs for that step moves 30 cfs × 5 s more or less. So the two engines' switching instants drift apart, as they did for startup and shutoff depths in the pumps deck.

- **P2:** from 3.75 h, W2 falls through 2 ft and R2A drops P2 from 0.8 to 0.5 speed. EPA SWMM's report at 3.75 h, with W2 at 1.98 ft, still shows 0.8 speed (6.19 cfs), and Inundate's, with W2 at 2.00 ft, shows 0.5 speed (2.50 cfs). At every report time where W2 is more than 0.05 ft from 2 ft and from 6 ft, P2 agrees within 0.03 cfs.
- **P1:** R1 is a bang-bang rule. After 2 h, P1 (30 cfs at that head) runs whenever W1 is above 3 ft, against an inflow of 15 cfs, so it switches every few steps in both engines. At 5 s resolution (the deck with `REPORT_STEP 00:00:05`), Inundate starts P1 401 times and EPA SWMM 287 times (EPA SWMM's pumping summary agrees). The volumes pumped are 89,300 ft³ and 89,569 ft³ (0.3 %). Over the first 2 h, P1 stays off in both engines, although W1 fills to its rim at 15 ft, far above the 108 ft head of R1's `OR` premise. EPA SWMM's evaluation order makes `A AND B OR C` false whenever `A` is: the false `TIME` premise ends the evaluation before the `OR` premise is reached. Both engines first start P1 in the step that begins at 2 h (7200 s), and the test checks this at 5 s resolution.
- **P6:** each engine starts P6 9 times. R6B stops it after 20 minutes while R5 still flows. P6 pumps 160,668 ft³ in Inundate and 161,317 ft³ in EPA SWMM (0.4 %). At five-minute reports, both engines show 7 starts of P6, and the test checks this, as it checks P6's 9 starts and both pumps' volumes within 0.5 % at 5 s resolution. P1 switches every few steps, so which five-minute reports catch it running is a matter of phase: Inundate's show 4 starts and EPA SWMM's 5.

## Effect on the benchmark gate

None. Every Benchmark1D2D case's output is byte-identical to `main` at `c1f33e1`. The settings default to 1, which leaves every law as it was. The gate's summary is unchanged: 13/13 expected passes, with known failures B-EXTRAN-001 and A1F-010.

## Update: EPA SWMM's control clock (the gates change)

EPA SWMM's rules read a clock that runs 1 ms ahead of the routing time: `getDateTime` (`swmm5.c`) adds 1 ms to the elapsed time. So `SIMULATION TIME > 2` is already true in the step that starts at 2 h. Inundate now does the same (spec 6.2). Before, it started P1 one step later than EPA SWMM, at 7210 s; it now starts it at 7205 s, as EPA SWMM does. The figures above are from the run after this change. Only P1's and W1's changed: P1's 5 s starts went from 400 to 401, its volume from 89,187 ft³ to 89,300 ft³, and its and W1's worst differences from 22.1 to 22.3 cfs and from 0.14 to 0.12 ft. P1's five-minute report starts went from 5 to 4, against EPA SWMM's 5, so the test now checks P1 at 5 s resolution instead (its first start and its volume) and checks report-time starts for P6 only. Every other figure in the table is unchanged to the digits shown.

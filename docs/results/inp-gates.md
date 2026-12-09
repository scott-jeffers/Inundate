# EPA SWMM control rules on orifices, weirs and conduits

Inundate now reads EPA SWMM 5 control rules that set orifice and weir openings and open and close conduits (spec 6.2 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-gates` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`).
- **Deck:** `crates/inundate-io/tests/swmm/gates.inp` runs for 12 hours with 5 s routing steps. Six storage units, S1 to S6, are cylinders 30 ft across (S6 is 80 ft across). Each receives 0 to 10 cfs over the first hour, 10 cfs until 6 h, and back to 0 at 8 h. Each drains through one link to its own outfall:

| Link | Law | Rule | Setting |
| :--- | :--- | :--- | :--- |
| OR1 | side orifice, `RECT_CLOSED` 2 ft high and 3 ft wide, `C_d` 0.65, open/close time 0.25 h | `SIMULATION TIME > 1`; `TIME > 5 AND TIME <= 7` (priority 2) | 0.4, else 1; 0.25 |
| OR2 | bottom orifice, `CIRCULAR` 1.5 ft, `C_d` 0.6 | S2's depth ≥ 0 | `CURVE` of S2's depth: 0 at 0 ft, 0.2 at 2 ft, 1 at 4 ft |
| WR3 | transverse weir, 4 ft high and 3 ft long, crest 1 ft, `C_d` 3.33, 2 end contractions, to an outfall held at 2.5 ft (S3 starts at 2.5 ft) | `ORIFICE OR1 SETTING < 0.5`; `TIME > 8` (priority 2) | 0.5; 0 |
| WR4 | trapezoidal weir, 2 ft high, 2 ft bottom, sides 1:1, `C_d` 3.33, `C_d2` 2.5 | `TIME >= 0` | 0.6 |
| WR5 | V-notch weir, 3 ft high and 4 ft wide, `C_d` 2.5, `C_d2` 2.0 | `TIME > 3 AND TIME < 9` | 0.5, else 1 |
| C6 | conduit, `CIRCULAR` 2 ft, 400 ft | `TIME > 1 AND TIME < 2 AND CONDUIT C6 STATUS = OPEN`; `CONDUIT C6 TIMECLOSED >= 1:30` | `CLOSED`; `OPEN` |

- **Tests:** `crates/inundate-io/tests/inp_swmm.rs`, `gate_rules_act_as_in_epa_swmm`, against `crates/inundate-io/tests/swmm/gates.report.csv`. The laws at a setting are tested in `crates/inundate-io/src/lib.rs` (`gates_follow_their_setting`), and the refusals in `crates/inundate-io/src/controls.rs`.

## Results

Command: `inundate run gates.inp --dt-max 5`. The run took 8,640 steps. The mass error was 1.1e-7 m³ against 39,757 m³ of inflow. EPA SWMM's flow routing continuity error for the deck is 0.077 %. Both engines were compared at every five-minute report time.

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| S1, S2, S3, S4, S5 | 0.002, 0.010, 0.002, 0.012, 0.006 ft | 1.885 / 1.883, 3.086 / 3.086, 4.050 / 4.050, 1.600 / 1.600, 2.801 / 2.801 ft |
| OR1 (open/close time) | 0.016 cfs, at 300 s | 10.000 / 10.000 cfs |
| OR2 (partly open circle) | 0.037 cfs | 10.000 / 10.000 cfs |
| WR3, after 300 s | 0.012 cfs | 10.000 / 10.000 cfs |
| WR4 (trapezoid at 60 %) | 0.012 cfs | 10.000 / 10.000 cfs |
| WR5 (V-notch at 50 %) | 0.021 cfs | 10.000 / 10.000 cfs |
| **WR3 at 300 s** | **0.61 cfs** (0.83 / 0.21) | |
| **S6, C6** | **0.61 ft, 1.06 cfs** | **12.071 / 11.466 ft, 35.101 / 34.822 cfs** |

Every orifice and weir agrees within 0.4 % of its peak flow, and every level within 0.012 ft, except for two cases explained below. That holds while OR1 strokes from 1 to 0.4 at a full stroke per 15 minutes, while WR3's crest rises by 2 ft and later shuts, and while WR5 runs as EPA SWMM's partly open V-notch.

- **WR3 at 300 s.** S3 starts at its outfall's 2.5 ft, so at 300 s both sides of WR3 are within 0.001 ft of 102.5 ft. Villemonte's factor is ill-conditioned there. EPA SWMM gives 0.21 cfs with S3 falling; Inundate gives the inflow, 0.83 cfs. The test leaves this one report out.
- **S6 while C6 is closed.** C6 is closed at the same report times in both engines, from 3,900 s to 9,000 s, and carries nothing then. S6 then holds all 10 cfs. Inundate's S6 rises by 0.5968 ft per five minutes, which is the inflow over the storage's own area, π (40 ft)² = 5,027 ft². EPA SWMM's rises by 0.5655 ft, which needs 5,305 ft²: 278 ft² more. EPA SWMM still gives a closed conduit's water surface to its nodes (`dwflow.c`: `dwflow_findConduitFlow` calls `findSurfArea` before it sets a closed conduit's flow to zero). At S6 that is `(w₁ + w_mid) L/4`. Here `w₁` is the 2 ft pipe's width at EPA SWMM's crown cutoff of 0.96 of its depth, 0.78 ft, and `w_mid` its width at mid-depth, 2.0 ft. Over L = 400 ft that is 278 ft². Inundate's storage of a full pipe has no free surface. So S6 is 0.61 ft deeper when C6 reopens, and C6's flow is up to 1.06 cfs higher as S6 drains.

## What the comparison found

EPA SWMM's rules read a clock 1 ms ahead of the routing time: `getDateTime` (`swmm5.c`) adds 1 ms. So `SIMULATION TIME > 1` is already true in the step that starts at 1 h. Without this, Inundate acted one step later than EPA SWMM on every such premise: it raised WR3's crest a step late, and that left S3 0.02 ft lower at 4,200 s and WR3's flow lower by 1.6 % of its peak. Inundate now uses the same clock (spec 6.2). This also moves P1's first start in the controls deck to EPA SWMM's step (`docs/results/inp-controls.md`).

EPA SWMM refuses `LINK` as the object of an action (`addAction`: `ERROR 205: invalid keyword LINK`). Inundate accepted it before; it now refuses it too.

A partly open circular orifice's area is the exact segment area in Inundate. EPA SWMM interpolates a 51-point table, which differs by at most 0.07 % of the full area (spec 6.2).

## Effect on the benchmark gate

None. Every Benchmark1D2D case's output is byte-identical to `main` at `07426ef`. No Benchmark1D2D case has control rules, and conduits start open. The gate's summary is unchanged: 13/13 expected passes, with known failures B-EXTRAN-001 and A1F-010.

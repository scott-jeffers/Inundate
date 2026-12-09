# EPA SWMM weirs (`.inp` `[WEIRS]`)

Inundate now reads EPA SWMM 5 weirs: transverse, side-flow, V-notch and trapezoidal (spec 6.1 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-weirs` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`).
- **Deck:** `crates/inundate-io/tests/swmm/weirs.inp` runs for 12 hours, with a 15 cfs hydrograph (rising over 1 h, held 2 h, falling over 1 h) into each tank. Its weirs are:

| Weir | Kind | From → to | What it exercises |
| :--- | :--- | :--- | :--- |
| W1 | transverse, 4 ft wide, 2 end contractions, crest 1 ft | tank T1 → junction J1 → pipe → free outfall | free weir flow with end contractions |
| W2 | V-notch, 3 ft deep, 4 ft wide, crest 0.5 ft | tank T2 → junction J2 → pipe → free outfall | free V-notch flow |
| W3 | side-flow, 1 ft wide, 4 ft high, crest 0.5 ft, no surcharge | tank T3 (6 ft deep) ↔ tank B3 (3 ft deep) | head capped at the crown at the start; submerged; reverses when B3 is filled (30 cfs, 4 to 7 h) |
| W4 | transverse, 2 ft wide, 1 ft high, crest 0.5 ft | tank T4 → outfall held below the crest | surcharged, free: the equivalent orifice |
| W5 | trapezoidal, 2 ft bottom, side slopes 1, 2 ft high, `Cd2` 2.5 | tank B3 → outfall held 1 ft above the crest | submerged, then surcharged while submerged |

- **Test:** `crates/inundate-io/tests/inp_swmm.rs`, `weirs_discharge_as_epa_swmm_does`.

## Results

Command: `inundate run weirs.inp --dt-max 5`. The run took 8,640 steps. The mass error was 7.3e-8 m³ against 24,466 m³ of inflow. Both engines were compared at every five-minute report time.

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| T1, T2 | 0.010, 0.010 ft | 2.125 / 2.125, 2.908 / 2.908 ft |
| T4 | 0.009 ft | 3.536 / 3.536 ft |
| J1, J2 | 0.018, 0.008 ft | 1.109 / 1.109, 1.109 / 1.109 ft |
| W1 | 0.09 cfs | 15.000 / 15.000 cfs |
| W2 | 0.04 cfs | 15.000 / 15.000 cfs |
| W3 | 0.36 cfs (0.10 off B3's plateau) | 15.000 / 15.000 cfs; reversed to −0.458 / −0.459 cfs |
| W4 | 0.04 cfs | 15.000 / 15.000 cfs |
| T3, B3 off B3's plateau | 0.015, 0.013 ft | 3.250 / 3.250 ft (T3) |
| **B3 on its plateau (5 to 6 h)** | **0.031 ft** | **2.029 / 2.000 ft** |
| **W5** | **0.97 cfs (0.26 off the plateau)** | **30.000 / 30.968 cfs** |

Every depth agrees within 0.03 ft, and every weir flow within 3 % of its peak, except at B3's plateau, where T3 follows B3.

## B3: EPA SWMM's jump at the crown

A surcharged weir is EPA SWMM's equivalent orifice, whose coefficient makes it equal to the free weir at the crown. When the lower side is above the crest, EPA SWMM reduces the weir by Villemonte's factor below the crown but not the orifice above it, so the law jumps at the crown. At W5, with the outfall 1 ft above the crest, it jumps from 29.05 cfs to 32.98 cfs. B3's inflow on the plateau, 30 cfs, falls inside the jump.

- **EPA SWMM** keeps B3 between 1.998 and 2.0004 ft on the plateau, with W5 alternating between about 29.2 and 31.0 cfs from one report time to the next. W3, between B3 and T3, alternates with it.
- **Inundate's continuous law** (spec 6.1) continues the Villemonte weir above the crown until it meets the orifice, as for side orifices (`inp-orifices.md`). B3 settles at 2.02938 ft, where that weir passes exactly 30 cfs; this level was also solved by hand from the formula.

Where EPA SWMM's law has no jump, the continuous law is identical to it: W4, surcharged into a free outfall, agrees within 0.04 cfs.

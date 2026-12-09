# EPA SWMM orifices (`.inp` `[ORIFICES]`)

Inundate now reads EPA SWMM 5 orifices, side and bottom, with circular and closed rectangular openings (spec 6.1 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-orifices` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`).
- **Deck:** `crates/inundate-io/tests/swmm/orifices.inp` runs for 12 hours, with a 15 cfs hydrograph (rising over 1 h, held 2 h, falling over 1 h) into each tank. Its orifices are:

| Orifice | Kind | From → to | What it exercises |
| :--- | :--- | :--- | :--- |
| OR1 | side, 1 × 2 ft rectangle, crest 1 ft | tank T1 → junction J1 → pipe → free outfall | free weir and orifice flow |
| OR2 | bottom, 1 ft circle | tank T2 → junction J2 → pipe → free outfall | free bottom orifice; T2 floods |
| OR3 | side, 1.5 ft circle, crest 0.5 ft | tank T3 (6 ft deep) ↔ tank B3 (3 ft deep) | submerged flow; reverses when B3 is filled (30 cfs, 4 to 7 h) |
| OR5 | bottom, 1 × 1 ft rectangle | tank B3 → outfall held 1 ft above B3's invert | submerged bottom orifice into a fixed head |
| OR4 | side, 2 × 1.5 ft rectangle, crest 0.5 ft | tank T4 → outfall held at mid-opening | submerged side orifice at its crown |

- **Test:** `crates/inundate-io/tests/inp_swmm.rs`, `orifices_discharge_as_epa_swmm_does`.

## Results

Command: `inundate run orifices.inp --dt-max 5`. The run took 8,640 steps. The mass error was 8.2e-8 m³ against 24,466 m³ of inflow. Both engines were compared at every five-minute report time.

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| T1 | 0.010 ft | 3.569 / 3.567 ft |
| T2 | 0.014 ft | 15.000 / 15.000 ft (floods) |
| T3 | 0.021 ft | 15.000 / 15.000 ft (floods) |
| B3 | 0.022 ft | 15.001 / 15.000 ft (floods) |
| J1, J2 | 0.014, 0.006 ft | 1.109 / 1.109, 1.092 / 1.092 ft |
| OR1 | 0.08 cfs | 15.000 / 15.000 cfs |
| OR2 | 0.03 cfs | 14.641 / 14.646 cfs |
| OR3 | 0.17 cfs | 14.586 / 14.586 cfs; reversed to −4.713 / −4.708 cfs |
| OR5 | 0.42 cfs | 18.009 / 18.016 cfs |
| **T4** | **0.141 ft** | **2.646 / 2.505 ft** |
| **OR4** | **0.80 cfs** | **15.000 / 14.460 cfs** |

Every depth agrees within 0.03 ft, and every orifice flow within 3 % of its peak, except at T4.

## T4: EPA SWMM's jump at the crown

When the lower side is above the crest, EPA SWMM's side-orifice law jumps at the crown. Below the crown it is a weir reduced by Villemonte's factor; at and above, an orifice on the head over the higher of mid-opening and the lower level. At OR4 the jump runs from 13.2 cfs, the weir with factor 0.845, to 15.6 cfs, the orifice. T4's inflow, 15 cfs, falls inside it, so no level passes exactly the inflow.

- **EPA SWMM** reports T4 fixed at 2.5046 ft, just above the crown, with 14.46 cfs leaving, at every report time on the plateau.
- **Inundate with EPA SWMM's jumping law**, which was this branch's first version, oscillated between the two branches: T4 between 2.4975 and 2.5116 ft, and OR4 between 13.3 and 15.7 cfs.
- **Inundate's continuous law** (spec 6.1) continues the Villemonte weir above the crown until it meets the orifice. With it, T4 settles at 2.646 ft, passing the full 15 cfs.

Where EPA SWMM's law has no jump, the continuous law is identical to it. That covers a lower side below the crest, and the weir and orifice branches away from the switch. Every other orifice in the deck agrees as tabulated above.

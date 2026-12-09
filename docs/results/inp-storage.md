# EPA SWMM storage units (`.inp` `[STORAGE]` and `[CURVES]`)

Inundate now reads EPA SWMM 5 storage units of every shape: tabular area curves, functional curves, and the cylindrical, conical, paraboloid and pyramidal shapes (spec 6.1 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-storage` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py`, modes `storage` and `report`).
- **Deck:** `crates/inundate-io/tests/swmm/storage_units.inp` has six independent units, one per shape. They are:
  - a tabular curve that narrows between 4 and 6 ft, which exercises the convex split's `Q`;
  - `FUNCTIONAL 300 0.8 400`;
  - `CYLINDRICAL 60 40`;
  - `CONICAL 40 30 3`;
  - `PARABOLIC 80 60 10`;
  - `PYRAMIDAL 30 20 2`.

  Each unit starts 1 ft deep and has a 12 cfs hydrograph (rising over 1 h, held 2 h, falling over 1 h). Each drains through a 400 ft, 1.5 ft circular pipe to an outfall held at 1 ft above the unit's invert. The run lasts 12 hours.
- **Test:** `crates/inundate-io/tests/inp_swmm.rs`, `storage_units_hold_water_as_epa_swmm_does`.

## 1. Geometry

EPA SWMM's depth and volume at each unit were recorded at the first routing step after every five minutes (864 pairs, `storage_units.storage.csv`). EPA SWMM computes that volume from the depth with its own geometry (`storage_getVolume`). Inundate's volume function at the same depth agrees:

| Unit | Worst relative difference | Why |
| :--- | :--- | :--- |
| Tabular, functional, pyramidal | ≤ 7.4e-15 | Round-off |
| Cylindrical, conical, paraboloid | 1.3e-10 | EPA SWMM's π is 3.141592654 (`consts.h`) |

## 2. Routing

Command: `inundate run storage_units.inp --dt-max 5`. The run took 8,640 steps. The mass error was 9.9e-7 m³ against 22,019 m³ of inflow. Both engines were compared at every five-minute report time.

| Unit | Peak depth, Inundate / EPA SWMM (ft) | Worst depth difference (ft) | Peak pipe flow, Inundate / EPA SWMM (cfs) |
| :--- | :--- | :--- | :--- |
| Tabular | 6.131 / 6.115 | 0.110 | 11.896 / 11.878 |
| Functional | 6.210 / 6.205 | 0.156 | 11.988 / 11.983 |
| Cylindrical (control) | 6.196 / 6.187 | 0.104 | 11.971 / 11.962 |
| Conical | 6.073 / 6.057 | 0.130 | 11.828 / 11.810 |
| Paraboloid | 6.183 / 6.174 | 0.201 | 11.956 / 11.947 |
| Pyramidal | 6.174 / 6.164 | 0.158 | 11.946 / 11.935 |

Peak depths agree within 0.016 ft (0.3 %), and peak flows within 0.15 %. The worst differences fall on the rising limb, where the two methods route the pipe differently. The cylinder has a constant area, which Inundate could already store. It differs by 0.10 ft there, the same order as the area curves. The test pins three bands: peaks within 0.02 ft and 0.3 %, and every depth within 0.25 ft.

## 3. Findings outside storage

Two other decks showed differences in conduit hydraulics. Neither comes from the storage geometry. Both are recorded here because the storage deck found them.

1. **Free outfall below a surcharged pipe.** In the same deck with `FREE` outfalls, Inundate's peak depths are 0.29 to 0.31 ft (6 %) above EPA SWMM's for every shape, the cylinder included. With the outfall held, as above, the offset goes away. So the difference lies in how the two engines set a free outfall's depth when the pipe reaching it runs full. It has not been investigated yet.
2. **Conduit advection at a nearly dry end.** Inundate's conduit advection term, `σ Δt q² (1/A_to − 1/A_from)/L` (`step.rs`), grows without bound as one end's flow area goes to zero. Consider a storage unit that starts dry below the outfall stage. EPA SWMM fills it by backflow, to about 2 ft after 30 minutes. In Inundate, the first step of backflow leaves a few millimetres in the unit. The term then turns the flow around and holds it there, carrying the inflow uphill to the higher outfall. Units of 600 ft² or less fill; units of 700 ft² or more stay at 0.003 ft for the whole run. A shorter step does not help. With the term set to zero, the unit fills to 1.97 ft. EPA SWMM's form, `Δt v² (a₂ − a₁)/L` with `v` the mid-section velocity (`dwflow.c`, `dq4`), stays bounded. The conduit momentum belongs to the planned `swmm5` compatibility work, and it has been handed over there. That is why the storage deck starts its units at the outfall stage.

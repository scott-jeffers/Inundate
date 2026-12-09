# EPA SWMM outlets (`.inp` `[OUTLETS]`)

Inundate now reads EPA SWMM 5 outlets: functional and tabular ratings, on depth or on head, with or without a flap gate (spec 6.1 and 8). This file records how they were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-outlets` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`).
- **Deck:** `crates/inundate-io/tests/swmm/outlets.inp` runs for 12 hours. Each tank receives a 15 cfs hydrograph, which rises over 1 h, holds for 2 h and falls over 1 h. T3 receives 0.3 of it. B3 receives 30 cfs from 4 to 7 h. The outlets are:

| Outlet | Rating | From → to | What it exercises |
| :--- | :--- | :--- | :--- |
| R1 | `FUNCTIONAL/DEPTH`, 10 h^0.5, crest 1 ft | tank T1 → junction J1 → pipe → free outfall | free power law |
| R2 | `FUNCTIONAL/HEAD`, 5 h^1.5, crest 0.5 ft, gated | tank T2 → outfall held 1.5 ft above T2's invert | submerged head rating; the gate holds T2 at the outfall's level |
| R3 | `TABULAR/DEPTH`, 5 points, crest 0.5 ft | tank T3 (4 ft deep) ↔ tank B3 (2 ft deep) | free table, then two level tanks, reversing |
| R4 | `TABULAR/HEAD`, 4 points | tank T4 → outfall held 1 ft above T4's invert | submerged table on head |
| R5 | `FUNCTIONAL/HEAD`, 12 h^0.5 | tank B3 → outfall held 1 ft above B3's invert | submerged power law |

- **Test:** `crates/inundate-io/tests/inp_swmm.rs`, `outlets_discharge_as_epa_swmm_does`.

## Results

Command: `inundate run outlets.inp --dt-max 5`. The run took 8,640 steps. The mass error was 3.4e-8 m³ against 24,466 m³ of inflow. Both engines were compared at every five-minute report time.

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| T1, T2, T4 | 0.010, 0.015, 0.002 ft | 3.250 / 3.250, 3.580 / 3.580, 3.091 / 3.091 ft |
| T3, B3 | 0.019, 0.012 ft | 6.945 / 6.950, 6.945 / 6.940 ft |
| J1 | 0.012 ft | 1.109 / 1.109 ft |
| R1 | 0.03 cfs | 15.000 / 15.000 cfs |
| R2 | 0.06 cfs | 15.000 / 15.000 cfs |
| R4 | 0.02 cfs | 15.000 / 15.000 cfs |
| R5 | 0.11 cfs | 29.258 / 29.243 cfs |
| R3, tanks apart | 0.42 cfs | 15.000 / 15.000 cfs |
| **R3, tanks level** | **14.7 cfs** | **−2.39 / −16.86 cfs** |

Every depth agrees within 0.02 ft. Every outlet flow agrees within 3 % of its peak, except R3 while T3 and B3 are level: at the first report time, and from 4 to 7.08 h. After its gate closes, T2 settles at the outfall's level, 1.500 ft in Inundate and 1.5003 ft in EPA SWMM.

## R3: EPA SWMM's depth rating between two level tanks

A depth rating depends on the higher level only. When both tanks are above the crest, EPA SWMM's flow is `+R(up − crest)` or `−R(up − crest)`, depending on which level is higher. It jumps between the two as the levels cross. Over the 4 to 7 h window, R3's table gives between 2 and 25 cfs at those heads. So the two tanks lock together.

- **EPA SWMM** keeps T3 and B3 within about 0.02 ft of each other. R3's reported flow alternates between −16.86 and +11.25 cfs from one report time to the next. Its mean over the window is +0.53 cfs.
- **Inundate** applies the weir's regularization (spec 6.1): within 1 mm of equal levels, the flow is the law at 1 mm of difference scaled to zero. The tanks also stay level. R3 then carries what keeps them level, which is the share of B3's inflow that T3 takes: −2.39 cfs at most while B3 fills, and +2.78 cfs at most while it drains. Its mean over the window is −0.003 cfs.

Both engines' levels in the two tanks agree within 0.02 ft throughout, so the stored water is the same. Only EPA SWMM's instantaneous flow at R3 differs.

## Effect on the benchmark gate

The change to the explicit-outflow limiter (spec 4.2) applies to every structure on its tangent, including the manhole–surface exchanges of the coupled cases. It changes only A12-011 and A12-012; every other case's output is byte-identical to `main` at `eb07587`. Both still pass every criterion, by margins that barely move. Before → after, with Benchmark1D2D at the same commit:

| Case | Criterion (gate) | `main` | This branch |
| :--- | :--- | :--- | :--- |
| A12-011 | yard level at 7,200 s vs crest (10 mm) | +3.23786 mm | +3.23795 mm |
|  | discharged volume (2 %) | −1.347850 % | −1.347887 % |
|  | continuity (0.5 %) | 1.22e-10 % | 1.19e-10 % |
|  | steps (Courant-limited) | 872 (319) | 875 (322) |
| A12-012 | discharged volume (2 %) | −1.1356e-3 % | −1.1556e-3 % |
|  | surface empty at 10,800 s (1.8 m³) | 4.01e-4 m³ | 4.21e-4 m³ |
|  | continuity (0.5 %) | 5.0e-10 % | 4.3e-10 % |
|  | steps (Courant-limited) | 2,211 (1,589) | 2,249 (1,601) |

In those cases the limiter acts on exchanges at some steps. Before the change it scaled the exchange's `G`, which mixes the flow with its restoring term. Now it scales the flow alone. A build with only the limiter change reverted reproduces `main`'s A12-011 output byte for byte, so this change, and not the pass-B one, accounts for the difference. The gate's summary is unchanged: 13/13 expected passes, with known failures B-EXTRAN-001 and A1F-010.

# Ponding, DUMMY links and B-RTC-001 (spec 8)

## Why

Benchmark1D2D B-RTC-001 (pump-station control rules, EPA SWMM 5.2.4 parity) needs three things Inundate did not read: `[LOSSES]` (`docs/results/inp-losses.md`), `ALLOW_PONDING YES` with a junction's ponded area, and a `DUMMY` link. Its pump curve `U435_C_Pplu` also has a point 0.1 mm from a step, which the step-curve reader refused.

## What Inundate does

- **Ponding.** A junction with a ponded area, under `ALLOW_PONDING YES`, stores water above its full depth over that area and loses none to flooding, as in EPA SWMM (`dynwave.c`, `setNodeDepth` and `getFloodedDepth`; `node.c`, `node_getPondedArea`). Its volume function gains a prismatic store of the ponded area less the shaft's, from its full depth.
- **DUMMY links.** EPA SWMM gives a DUMMY conduit its first node's whole inflow (`dynwave.c`, `findNonConduitFlow`). Inundate makes it a depth pump rated at 10³ m³/s per metre of that node's depth, solved implicitly, and raises both end nodes' full depths to its offsets as EPA SWMM does.
- **Step curves.** A point between two equal flows is dropped before the curve becomes ramps; EPA SWMM's interval lookup is unchanged.

## Checks against EPA SWMM 5.2.4

`crates/inundate-io/tests/swmm/ponding_dummy.inp` (results `ponding_dummy.report.csv`, test `ponded_junctions_and_dummy_links_behave_as_in_epa_swmm`), `inundate run` with default options. Peaks and volumes from the 5-minute reports.

| Element | Inundate | EPA SWMM |
| :--- | ---: | ---: |
| JP (ponded, 2,000 ft²) peak depth, ft (time, s) | 14.130 (4500) | 13.843 (4500) |
| CP volume, ft³ (report sums × 300 s) | 42,923 | 42,999 |
| JF (no ponded area) peak depth, ft | 6.0007 (floods) | 6.0 (floods) |
| CD (DUMMY) peak flow, cfs / volume, ft³ | 3.983 / 14,397 | 3.998 / 14,400 |
| JD (DUMMY's sump) peak depth, ft | 0.0004 | 0 |

A smaller deck (a 0.3 m³/s inflow to a sump of zero maximum depth, lifted 9 m by a DUMMY link) first showed the full-depth rule: without the DUMMY's offsets the sump's rim was its invert, and its flood outlet took half the inflow. With them, the junction downstream stands at 0.29596 m in both engines.

## B-RTC-001

The case now runs (36 h, 24,711 steps, 9.6 s, mass error 6e-8 m³) but fails its parity tolerances, which are 2 % on every node's peak depth and every link's volume, and 120 s on every peak's time:

| Criterion | Worst element | Value |
| :--- | :--- | ---: |
| peak depth | node `1` (DUMMY's sump) | +71.6 % |
| link volume | 7523 | −22.3 % |
| peak timing | fictive_conduit | −101,340 s |

The pump stations behave as in EPA SWMM. Pump starts are 36 against 37 (`U433_Psan_1_ou_2`), 22 against 23 (`U433_Psan_1_et_2`) and 98 against 101 (`U435_Psan_1_ou_2`). Pumped volumes are within 3 to 11 %, and the wet wells peak at the same depths (5.100 and 5.000 m). `U435_Psan_3` runs once in EPA SWMM for 3.4 m³ and never in Inundate. The case's README records that the official EPA SWMM 5.2.4 binaries fail it too (−3.7 % peak depth at `Out_U435`, and a flow peak moved by 92,400 s), so the tolerances are not a test that a second engine can be expected to pass.

The worst elements are downstream of the pumps, at a 10 m pipe (`fictive_conduit`) from `Out_U435` that falls 8.7 m into node `1`. At Inundate's default steps of about 5 s this pipe alternates between carrying nothing and carrying twice its inflow. The pattern fits the dry-link rule (spec 4.1; read from the code, not yet isolated by a probe): the step that drains the upstream junction leaves it at its bed, so the next step finds the conduit dry at time `n` and gives it no flow while the junction fills; the step after drains it again. A small deck shows the same cycle: a 0.15 m³/s inflow into a junction draining through a 10 m pipe at 8 % into a free overfall. With 1 s steps it is steady at 0.143 m deep, where EPA SWMM stands at 0.138 m. With 5 s steps it alternates between 0 and 0.265 m, and the pipe between 0 and 0.30 m³/s. The mean flow is right, but the peaks and their times are not. This is a defect of the core engine's dry-link rule, not of the readers above, and it is left for its own change.

Update 17 Dec 2026: the case is in the CI pin and the gate as a known failure, and the alternation below `Out_U435` is fixed (spec 4.4, reachable Courant limit). See `rtc-parity.md`.

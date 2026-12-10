# Stage 1b: upwinded conduit advection

**Question:** why does the default engine's flow oscillate in EXTRAN Example 1's outfall channel at steady inflow, and what removes it?

**Inputs.**
- Inundate at the commit of this change.
- [`inputs/conduit-1030-steady.inp`](inputs/conduit-1030-steady.inp): EXTRAN's conduit 1030 alone (triangular, 3:1 sides, 9 ft deep, 4500 ft, 11.7 ft drop, `n` 0.016), carrying a steady 122 cfs to a free outfall for 3 h, with `INERTIAL_DAMPING NONE` as in EXTRAN.
- Benchmark1D2D B-EXTRAN-001 v3.0.0, which reports every 30 s (scott-jeffers/benchmark1d2d#23), against EPA SWMM 5.2.4.
- `inundate run <file> [--end-area-advection] [--max-segment M]`. "Q range" is the outfall link's flow over the last 1.5 h.

## How it was found

Benchmark1D2D's EXTRAN case reported every 15 minutes. At 30 s, the default engine's flow in conduit 1030 swung between 57 and 198 cfs at a steady 122 cfs, and the outfall depth swung between 1.7 and 3.2 ft. EPA SWMM was steady at 2.53 ft. The 15-minute samples had made it look like a 25 % peak error.

## The one-channel case

| `n` | Froude at normal depth | Normal depth (ft) | Stage 1a end areas: Q range (cfs) | Upwind: Q range (cfs) | Upwind: upstream depth (ft) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 0.010 | 1.32 | 2.263 | 71.7 – 184.5 | 122.0 – 122.0 | 2.263 |
| 0.012 | 1.11 | 2.423 | 120.1 – 123.5 | 122.0 – 122.0 | 2.423 |
| 0.014 | 0.96 | 2.567 | 58.0 – 197.3 | 122.0 – 122.0 | 2.567 |
| 0.016 | 0.85 | 2.699 | 65.5 – 184.9 | 122.0 – 122.0 | 2.699 |
| 0.018 | 0.76 | 2.821 | 118.5 – 126.0 | 122.0 – 122.0 | 2.821 |
| 0.020 | 0.69 | 2.934 | 122.0 – 122.0 | 122.0 – 122.0 | — |
| 0.030, 0.050 | < 0.6 | — | steady | steady | — |

Normal depths are by bisection on Manning's equation. Under the upwind form, the upstream depth equals the normal depth to the last digit shown.

**Stage 1a, other settings (`n` 0.016):**
- *Segment length:* 300 m gives 114.9 – 128.3 cfs; 150 m (the default) 65.5 – 184.9; 75 m 57.7 – 190.7; 30 m 112.0 – 130.4. It does not converge away with the grid.
- *Time step:* a 2 s step gives 57.4 – 196.3 cfs, so this is not a time-step instability.
- *Steady settings:* one link (`--max-segment none`), local inertia, and `INERTIAL_DAMPING PARTIAL` are all steady at 122.0 cfs.

**Cause.** In Stage 1a, each segment takes its own `Q²/A` at the depths of its two end nodes. Along a chain, that is a centred difference of the momentum flux. Undamped, a centred difference of advection is unstable near Froude 1. EPA SWMM's partial damping hides it by switching advection off there. The upwind form takes the flux at each node from the conduits that feed it, as Section 4.3 already does for 2D faces.

## Wetting fronts, dead ends and critical flow

The first form of the node flux broke the unit tests in two places, and was refined in three ways (Section 4.3). The one-channel results above are unchanged by them.
- **Wetting front.** A1D-001 fills ten 1.0 m pipes from dry at 0.15 m³/s with 10 s steps. At step 12, conduit 6, 10⁻¹² m deep at the front, took its upstream node's flux, reached about 10 m/s and stopped the run at Courant 1.74 (Stage 1a: largest Courant 0.12). Taking each conduit's speed at no less than critical depth lowered that to 1.04. Advection is now also off on a conduit under 1e-8 m deep, the film depth of the 2D faces, which carries no speed into its nodes. The largest Courant number is then 0.11, 0.17 and 0.22 at 0.15, 0.5 and 1.0 m³/s, against 0.12, 0.17 and 0.20 under Stage 1a, and A1D-001's depths are again within 10⁻⁶ m of normal.
- **Dead end.** A pipe between two 50 m² tanks (`flap_gate_blocks_reverse_flow`) failed at Courant 1.16. The receiving tank has inflow only, so `Q̄` there was half the inflow, and half the pipe's momentum flux vanished at its exit. A node that no conduit drains now passes the conduit's own flux, as a head boundary does.
- **EXTRAN.** These changes alter the rising limb only (at most 0.28 ft and 0.9 cfs at a 30 s sample, between 1620 and 2130 s). The peaks in the table below are those of the final form.

## EXTRAN (B-EXTRAN-001 v3.0.0, default engine, 30 s)

Peak against EPA SWMM 5.2.4:

| Element | Stage 1a end areas | Upwind |
| :--- | :--- | :--- |
| link 1030 | +62.9 % | +0.8 % |
| link 1570 | +47.4 % | −1.0 % |
| link 1630 | +23.0 % | +0.8 % |
| link 8130 | +17.7 % | −2.0 % |
| link 8060 | +13.0 % | +12.1 % |
| link 8100 | −5.4 % | −7.0 % |
| link 1600, 1602, 8040 | +7.9, +6.2, +7.8 % | +2.9, +6.1, −1.1 % |
| node 10208 (outfall) | +35.1 % | +0.3 % |
| node 15009 | +25.6 % | −2.1 % |
| node 16009, 10309 | +11.2, +10.9 % | +0.8, −0.3 % |
| node 16109 | +5.0 % | +10.3 % |
| node 81009 | −6.6 % | −8.1 % |
| node 81309 | +6.6 % | −10.4 % |
| nodes 80408, 80608, 82309 | +0.0, +0.0, −1.7 % | −0.1, +0.0, −1.9 % |

The scored result is a worst peak of +35.1 % (10208) under Stage 1a, and −10.4 % (81309) under upwind. The worst link volume is +5.5 % and +5.2 % respectively.

**Junction 81309 at steady state.** Upwind gives 2.78 ft, EPA SWMM 3.0 to 3.1 ft.
- Conduit 8130 downstream of it (4.5 ft circle, 3500 ft, 6 ft drop, `n` 0.015, 50 cfs) has a normal depth of 2.797 ft and a critical depth of 2.046 ft, so it is mild.
- A standard-step integration of `dy/dx = (S₀ − S_f)/(1 − Fr²)` upstream from 15009 gives 2.797 ft at 81309, whatever the downstream depth (2.30, 2.45 or 2.60 ft). The profile is an M2 curve that rises to normal depth.
- Inundate is within 0.6 % of that. EPA SWMM is 7 to 11 % above it, so this difference is EPA SWMM's.
- Upstream, 81009 is at 8100's normal depth (2.62 ft) in all three runs once steady.

## Gate

`scripts/score_benchmark1d2d.sh` passes 13/13 expected cases. Against the Stage 1a default:
- A1D-005 profile error: 0.30 mm → 0.66 mm (tolerance 20 mm). Upwinding is first order in space. The unit test `a1d005_backwater_through_manholes`, which starts and steps differently, measures 0.30 mm and 0.59 mm; it now runs both forms, holding the Stage 1a form to its 0.5 mm bound and the upwind form to 0.6 mm.
- A1D-001 and A1D-002: changes at round-off (10⁻¹¹ to 10⁻⁸).
- The coupled cases change in their transients, and their scores barely move:
  - A12-010: peak depth at J0 4.080 → 4.083 m; the largest change at any sample is 3.6 cm (J0, t = 30 s, while the pipe fills). All criteria still score 0.
  - A12-011: discharged volume error −1.3479 → −1.3477 %; the largest depth change is 2.8 cm (M1, t = 900 s).
  - A12-012: J0's peak depth 2.559 → 2.484 m, and J0 empties one 60 s sample later (last wet sample 1920 → 1980 s); discharged volume error −0.00116 → −0.00120 %, surface left 0.00042 → 0.00049.
- All 2D-only cases: byte-identical.

These figures compare every sample of the results files from `main` and from this change, not only the scorecards.

## Test

`upwinded_conduit_advection_keeps_a_near_critical_chain_steady` (`crates/inundate-hydraulics/tests/step.rs`) builds 1030 in ten segments to a free outfall:
- the upwind form must hold the flow within 0.1 % and the upstream depth within 1 mm of normal;
- the Stage 1a form must oscillate by more than 10 %.

Switching the default back to Stage 1a fails the test. Dropping advection altogether passes it, because the case is steady without advection too. A1D-005 covers the advection term itself.

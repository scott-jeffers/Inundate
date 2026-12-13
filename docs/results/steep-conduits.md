# Steep conduits governed from upstream

Spec 3.1, *Supercritical conduits are governed from upstream*. Scott chose a physical control over EPA SWMM's normal-flow rule (`NORMAL_FLOW_LIMITED`, which stays in the SWMM 5 compatibility mode only).

## The defect

A conduit's flow area, hydraulic radius, velocity and pressure area were all taken at the mean of its two end depths. That is centred: a junction's depth sets the area of the conduits on both sides of it. In supercritical flow, where nothing travels upstream, this let a junction's depth feed back through the conduit above it.

- **A steep uniform chain** (ten 1 m circular pipes, 10 m long at 5 %, n = 0.013, 0.15 or 0.5 m³/s, free outfall) never settled. Its junction depths saw-toothed between about 0.01 m and 0.4 m for 20,000 one-second steps.
- **Exton_2D, junction T35-009** (invert 130.515 m; T35_R07 at 0.84 % in, T35_R08 at 6 % out, irregular sections, n = 0.040; the next junction, T35-010, stands in a culvert's backwater over 1.2 m deep). It ran a three-step cycle: depth 0.039, 0.015, then empty (−1.64 m below its invert after the solve, so emptied). The upstream conduit was dry at its upstream end every third step, and the dry-upwind-end rule stopped its flow. OpenSWMM held 0.42 m there at the peak.

## The change

A conduit's depth is moved from the mean `h̄` towards its upstream end's depth `h_up` by EPA SWMM's inertial-damping weight `ρ`: `h = h_up + ρ (h̄ − h_up)`. `ρ` is 1 at Froude ≤ 1/2, `2 (1 − Fr)` up to 1, and 0 above. The flow area, hydraulic radius, velocity, advection and Courant limit use `h`. The pressure area is weighted the same way between the conservative area and the upstream end's area. There is no weighting where the upstream end is full (pressurized), dry, or the flow is zero.

### Where the Froude number is taken

Two places were tried, each on the three exact cases and on Exton_2D:

| | steep chain (exact: normal depth) | pressurization front, full momentum (exact; test tolerance 0.4 %) | T35-009, 9 steps from the 4,200 s snapshot (m above invert) |
|---|---|---|---|
| no weighting (main) | never settles | −0.22 % | 0.039, 0.015, empty, … (three-step cycle) |
| Froude at the mean depth (EPA SWMM's) | settles, exact | **+0.405 %: fails** (+0.37 % with the passes converged) | 0.039, 0.022, 0.046, 0.041, 0.070, … smooth |
| **Froude at the upstream end** | settles, exact | −0.22 % (unchanged) | 0.039, 0.015, 0.042, 0.023, 0.045, … (a ±0.01 m two-step ripple, no emptying) |

At the bore's toe on the front, a conduit's ends were 0.988 m and 0.884 m deep in a 1 m pipe. Its Froude number at the mean depth was 0.79, at its upstream end 0.51: the mean of two unlike ends is no state of the flow. Weighting there broke the conservative pressure term (spec 4.2), which is what fixes the bore's speed.

Two further variants failed. Taking the larger weight of the two (weighting only when both are supercritical) brought back the T35-009 emptying. Weighting friction and velocity but keeping the conservative pressure area left a stationary saw-tooth from the outfall up the chain (2.1 cm at the last junction, 3.5 × 10⁻⁵ m five junctions up).

### A bug the change exposed

The pressure passes (spec 4.2) stop when no conduit's pressure area would move by more than 3 × 10⁻³ of its full area. The test recomputed the unweighted area and compared it with the weighted area used, so a weighted conduit never passed it and every step ran the full 8 re-solves. Each pass now records the weight and direction it used, fixed from time `n`, and the test recomputes the same weighted area. `full_culverts_stay_under_inlet_control_in_a_step` now checks that a settled culvert takes no pass; it fails if the test compares against the unweighted area.

## Checks

- **Steep chain** (`steep_chain_settles_at_normal_depth`, new). Over the last 100 of 20,000 one-second steps no level moves by 10⁻⁹ m, every conduit carries the inflow to 10⁻⁹ of it, and junctions 0 to 7 are at normal depth (0.114991 m and 0.206325 m) within 10⁻⁵ of the diameter. The outfall's drawdown falls about a hundredfold at each junction upstream: at 0.15 m³/s, −5.4 mm at the last junction, −2.9 × 10⁻⁵ m, −1.6 × 10⁻⁷ m, −8.8 × 10⁻¹⁰ m, then round-off.
- **Pressurization front** (`a_pressurization_front_conserves_momentum`, unchanged): flow behind the front −0.216 % from exact (−0.221 % on main), speed −0.224 %.
- **Tests whose negative controls changed**, each kept and given a stronger assertion:
  - `full_culverts_stay_under_inlet_control_in_a_step`. With the mean, the culvert cycled in and out of inlet control (its flow swung from 0.28 to 0.93 m³/s under a steady 0.5), which is what exercised the rule under test. Those runs are kept with `upwind_area: false`, unchanged. With the weighting, the 5 and 20 m² cases no longer cycle: the test now asserts the culvert's flow rises to the inflow without overshooting or falling back, and that it takes no pressure pass once settled.
  - `full_advection_keeps_a_supercritical_chain_steady` (`.inp` deck). EPA SWMM's partial damping still swings by more than the inflow with mean areas (kept as the negative control); with the weighting it is steady to 10⁻³ of the inflow, which the test now asserts.
  - `upwinded_conduit_advection_keeps_a_near_critical_chain_steady`. The end-area advection's swing is kept as the negative control with mean areas; with the weighting it is steady, which the test now asserts.
- **Gate:** 13/13 expected passes, known failures B-EXTRAN-001 and A1F-010 (`SKIP_SLOW=1`, as CI). Every change is at round-off or within a few percent of a margin: A1D-005 profile depth 0.66510359 → 0.66510377 mm; A12-012 −1.166 → −1.135 and 0.430 → 0.455 (both inside their criteria); B-EXTRAN-001 peak depth −10.36 → −10.29 and volume 5.332 → 5.317.
- Workspace tests, clippy and fmt pass.

## Exton_2D, 2 hours, against OpenSWMM 6

`inundate couple run2h.json`, 4 threads, the same deck as `docs/results/still-volumes.md`, compared with `scripts/openswmm2d_compare.py` at 3,600, 5,400 and 6,900 s.

| | main | Froude at the mean | **this change** |
|---|---|---|---|
| node depth, mean \|diff\| over 1,782 nodes (m) | 0.083 / 0.067 / 0.052 | 0.055 / 0.042 / 0.043 | **0.048 / 0.029 / 0.033** |
| coupled nodes (236), mean \|diff\| (m) | 0.070 / 0.064 / 0.110 | 0.068 / 0.065 / 0.125 | 0.051 / 0.044 / 0.116 |
| surface level where both wet, mean \|diff\| (m) | 0.182 / 0.139 / 0.171 | 0.179 / 0.184 / 0.213 | 0.180 / 0.138 / 0.181 |
| stored at 6,900 s, network + surface (m³); OpenSWMM 329,922 + 44,091 | 300,915 + 62,665 | 288,474 + 82,493 | 306,567 + 68,346 |
| outflow over 2 h (m³) | 45,418 | 38,671 | 32,889 |
| total \|mass error\| (m³) | 4.6 × 10⁻⁵ | 4.0 × 10⁻⁵ | 5.4 × 10⁻⁵ |
| water-level solves | 32,954 | 46,958 | 25,841 |
| pressure re-solves | 8,858 | 15,936 | 5,601 |
| wall time, run alone (s) | 373.8 | (not timed) | **283.4** |

At the steep reach, depth above invert (m):

| | 4,800 s | 5,400 s | 6,900 s |
|---|---|---|---|
| T35-009, OpenSWMM | 0.421 | 0.385 | 0.285 |
| T35-009, main | 0.000 | 0.000 | 0.000 |
| T35-009, this change | 0.446 | 0.424 | 0.287 |
| T35-008, OpenSWMM | 0.319 | 0.285 | 0.216 |
| T35-008, main | 0.545 | 0.468 | 0.319 |
| T35-008, this change | 0.282 | 0.266 | 0.182 |

Main left T35-009 empty for the whole flood while both its neighbours stood deep. With the change it holds the backwater OpenSWMM holds, and T35-008 upstream falls from 70 % too deep to 12 % too shallow at 4,800 s.

The node depths agree with OpenSWMM better at every time; the surface levels are unchanged within 0.01 m. More water is held in the network and on the surface (outflow −28 %), which brings the total stored at 6,900 s to 374,913 m³ against OpenSWMM's 374,013 m³ (main: 363,580 m³). OpenSWMM is a comparison, not the truth: the point here is that an artefact which emptied a junction is gone, and the node depths moved towards an independent engine everywhere.

The run is 24 % faster: weighted conduits settle instead of cycling, so the steps need fewer solves (−22 %), and the passes stop when they converge instead of running to their limit.

## Not done here

- **EA Test 4 memory.** Run alone, `A2C-EA4` grew past 7 GB of memory within two minutes and was killed during the full gate (the gate here ran with `SKIP_SLOW=1`, as CI does). EA4 has no conduits, so this change cannot touch it; it is logged as a separate defect.
- The two-step ripple at T35-009 after the snapshot (about ±0.01 m, still there after 40 steps) is about a hundred times smaller than main's cycle, which emptied the junction. The 5-minute reports of the full run are smooth once the backwater arrives, but the ripple is not removed.

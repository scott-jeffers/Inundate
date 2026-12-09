# EPA SWMM `.inp` input and the EXTRAN parity case (B-EXTRAN-001): not yet passing

Inundate now reads EPA SWMM 5 `.inp` files (hydraulics subset, spec 8) and runs EXTRAN Manual Example 1 as Benchmark1D2D's Track B case B-EXTRAN-001. **It does not pass.** The gate is 1 % of EPA SWMM 5.2.4 on every node's peak depth and every link's conveyed volume; the best Inundate run is 7.9 % and 4.4 % away. This file records what was measured and what it shows, so the next step starts from evidence.

- **Inundate:** the `stage1b-swmm-inp` branch, at the commit that last changed this file; release build.
- **Benchmark1D2D:** commit `e52d59cf283d`; reference `reference/swmm-5.2.4.parquet` (EPA SWMM 5.2.4 via swmm-toolkit 0.17.0).
- **Command:** `inundate run inputs/network.inp [--max-segment M] --out results.csv`, then `benchmark1d2d score B-EXTRAN-001`.
- Steps of at most 10 s (the file's 20 s routing step, further limited by the default `--dt-max 10`).

## Results

The file sets `INERTIAL_DAMPING NONE`, which Inundate honours (full conduit advection at every Froude number). The "PARTIAL" rows change that one line to SWMM's default; they are diagnostics, not scored submissions.

| Run | Conduit segments | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- | :--- |
| file as is (NONE) | one per conduit | +155.6 % (81309) | −59.1 % |
| file as is (NONE) | at most 150 m | +55.2 % | −12.2 % |
| file as is (NONE) | at most 75 m | +48.0 % (outfall 10208) | −4.4 % |
| file as is (NONE) | at most 30 m | +50.7 % (outfall 10208) | −5.9 % |
| PARTIAL | one per conduit | +41.5 % (16009) | −5.9 % |
| PARTIAL | at most 75 m | −7.9 % (81009) | −4.4 % (8130) |
| PARTIAL | at most 30 m | −7.9 % (81009) | −4.4 % |

Every run conserves mass: the sum of per-step mass errors is below 2 × 10⁻⁶ m³ against 41,286 m³ of inflow.

## What the runs show

1. **One segment per conduit misbehaves in long, steep pipes.** With SWMM's own layout (one link per conduit, the 5,100 ft pipe 8100 included), Inundate's flow area at the mean of the end depths (spec 3.1) gives:
   - a **persistent oscillation at steady inflow**: junction 81009 swings between 1.6 and 2.2 ft and pipe 8100 between 46 and 52 cfs for three hours of constant 50 cfs inflow. It appears in the local-inertial model too, at every step size tried (1, 5, 20 s), so it is a property of the spatial discretization, not of the time step or of advection;
   - a **second, surcharged state**: with 5 s steps, 81009 settles at 6.19 ft (surcharged) instead of about 2 ft. The mean-depth conveyance of a circular pipe falls between 0.938 d and full, so a link can carry the same flow at two levels;
   - with full advection (`NONE`), junction 80408 floods most of its inflow (pipe 8040 conveys 59.6 % less than in SWMM).

   Split into segments of 150 m or less, the oscillation and the second state disappear and the plateau matches SWMM: 81309 within 0.1 %, 16009 and 16109 within about 1 %, pipe 8040 at exactly 45.00 cfs.

2. **With fine segments, what remains is SWMM's own numerical diffusion.** SWMM routes each conduit as one link, so the inflow fronts spread through the network almost at once (pipe 8130 carries 23.9 cfs at 30 minutes in SWMM, 0.1 cfs in Inundate with 75 m segments, where the front has not arrived) and recessions tail off more slowly. Refining Inundate moves it away from SWMM. That it moves towards the solution of the continuous equations is an interpretation, not a measurement: no converged reference for this network has been run (issue #18). Either way, a 1 % match on conveyed volume does not come from refinement.

3. **Upstream junction depth (−7.9 % at 81009).** SWMM's peak there is a transient overshoot (2.84 ft at 30 minutes, then a steady 2.62 ft); Inundate with segments holds 2.62 ft throughout. SWMM's `NORMAL_FLOW_LIMITED` option, which Inundate does not model, acts at exactly such upstream ends.

4. **Full advection is unstable at the free outfall.** With `NONE` the outfall 10208 peaks 48–51 % high and pipe 1030 reaches 183 cfs against SWMM's 122. Inundate's conduit advection is a centred momentum-flux difference, which needs damping above Froude 1 (SWMM's own reason for `PARTIAL`).

## Tried and rejected

**SWMM's `NORMAL_FLOW_LIMITED`, decided at time `n`.** A conduit whose flow had reached the Manning normal flow at its upstream depth (with SWMM's slope and Froude tests) was solved as a free link: a function of the upstream level only, using the two-pass solve of spec 7. Diagnosis behind it: with the area at the mean end depth, a rise in the *downstream* depth of a steep link increases its conveyance, a positive feedback that fits finding 1; the normal-flow limit removes that dependence. Measured:

| Run | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- |
| file as is (NONE), one segment | +1141 % (80608) | −82.1 % |
| file as is (NONE), 75 m segments | +14.0 % (outfall) | −3.8 % |
| PARTIAL, one segment | +33.4 % (16009) | +4.2 % |
| PARTIAL, 75 m segments | −7.5 % (81009) | −4.5 % |

Decided once per step, the limit switches on and off from step to step; with full advection, junction 80608 swung between flooding and 899 ft. Rejected. The code is kept on the `experiment/normal-flow-limit` branch. A version that decides the limit inside the nonlinear solve (as SWMM does within its iterations) is still open.

## Next steps (proposed, not started)

- Decide in the spec how a SWMM conduit is discretized by default: one link (SWMM's layout, needed for parity) or segments (needed for accuracy). Finding 1 says one link per long conduit is not safe with mean-depth areas; the options are an upwind-weighted area near the crown, or splitting by default.
- Model `NORMAL_FLOW_LIMITED` as SWMM defines it, behind the option, for parity runs.
- Make conduit advection upwind (or always damp it above Froude 1) so `NONE` cannot destabilize a run.

## Default since issue #13: conduits split at 150 m

The command line now splits conduits longer than 150 m by default (spec 12.2), and `--max-segment none` restores one link per conduit. The run prints the split as a note: on EXTRAN, 9 conduits become 63 segments. Scored on benchmark1d2d `f6151cf`, the file as is (`NONE`):

| Run | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- |
| default (150 m segments) | +55.2 % | −12.2 % |
| `--max-segment none` (previous default) | +155.6 % | −59.1 % |

Both match the table above. The case still fails the 1 % gate, for the reasons recorded there.

## After the critical-depth floor on conduit ends

`stage1b-conduit-dry-end.md` bounds conduit advection at an end shallower than critical depth. On the same file and scorer:

| Run | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- |
| default (150 m segments) | +24.6 % (10208) | −5.4 % (1030) |
| `--max-segment none` | +27.3 % (81309) | −5.9 % (8040) |

Finding 4 (unbounded advection at the free outfall) is resolved. The case still fails the 1 % gate.

## SWMM 5 compatibility mode: `NORMAL_FLOW_LIMITED` (`--swmm5`)

`--swmm5` keeps one link per conduit and applies the file's `NORMAL_FLOW_LIMITED` (`BOTH` here) as EPA SWMM 5's `checkNormalFlow` does (spec 8). The default engine is unchanged: its gate outputs are bitwise identical with and without this change. Same file and scorer, on top of the critical-depth floor:

| Run | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- |
| `--max-segment none` (one link, no normal flow limit) | +27.3 % (81309) | −5.9 % (8040) |
| **`--swmm5`** (one link, `NORMAL_FLOW_LIMITED BOTH`) | **+17.0 % (81009)** | **+2.9 % (1602)** |
| `--swmm5` without the critical-depth floor | +157.3 % (16009) | −7.1 % (1630) |

The normal flow limit and the critical-depth floor are both needed: either one alone leaves EXTRAN far off. Finding 3 above (the upstream junction 81009) is now the worst node. The case still fails the 1 % gate. The next SWMM rules in the plan (spec 8) are its momentum terms, then its end conditions.

## SWMM 5 compatibility mode: EPA SWMM's conduit momentum (`--swmm5`)

`--swmm5` now also replaces Inundate's conduit momentum with EPA SWMM 5's (`dwflow.c`, `dwflow_findConduitFlow`; spec 8): velocity at the mid-section area, the inertial terms `dq3` and `dq4`, and the upstream-weighted area and hydraulic radius. The critical-depth floor of Section 4.3 is not used in this mode. The default engine is unchanged (gate check below). Same file, scorer and step as above:

| Run | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- |
| `--swmm5` before (normal flow limit only) | +17.0 % (81009) | +2.9 % (1602) |
| **`--swmm5`** (normal flow limit and EPA SWMM's momentum) | **−2.5 % (81009)** | **−8.2 % (8060)** |

Peak depth (node) and peak flow (link) against EPA SWMM 5.2.4, from the run's report steps:

| Node | Peak depth | Link | Peak flow |
| :--- | :--- | :--- | :--- |
| 10208 | −0.05 % | 1030 | −0.15 % |
| 10309 | −0.05 % | 1570 | −0.34 % |
| 15009 | −0.22 % | 1600 | −0.01 % |
| 16009 | −0.06 % | 1602 | −0.01 % |
| 16109 | −0.02 % | 1630 | −0.16 % |
| 80408 | +0.01 % | 8040 | −0.02 % |
| 80608 | +0.01 % | 8060 | +3.78 % |
| 81009 | −2.51 % | 8100 | −0.67 % |
| 81309 | −1.55 % | 8130 | −0.83 % |
| 82309 | −0.02 % | | |

Eight of ten nodes are now within 0.25 % of EPA SWMM's peak depth, and seven of nine links within 0.9 % of its peak flow. The volumes conveyed, summed over report steps, are within 0.9 % in every link but 8060 (−7.5 % by that sum; −8.2 % by the scorer).

What is left is at two places, both named in the plan's next rule (EPA SWMM's end conditions):
- **Conduit 8060** enters junction 82309 2.2 ft above its invert, the only offset in the file. EPA SWMM takes such an end at critical depth when the junction is below it (`DN_CRITICAL`); Inundate does not yet. 8060 carries less water than EPA SWMM, and 80608 upstream of it sits at its rim (16.7 ft) in both engines, so the difference most likely leaves by flooding there. Not yet confirmed by a run with the rule.
- **Junctions 81009 and 81309**, at the head of the 8100–8130 branch, start dry. EPA SWMM treats a conduit with a dry end by its dry-end classes, which are also in that rule.

The case still fails the 1 % gate.

Gate check: `scripts/score_benchmark1d2d.sh` on this change and on its base (c0ba9b9) passes 13/13 expected cases in both, and all 32 result files are byte-identical, so the default engine is unchanged.

## SWMM 5 compatibility mode: EPA SWMM's end conditions (`--swmm5`)

`--swmm5` now also takes EPA SWMM 5's flow classes (`dwflow.c`, `getFlowClass` and `findSurfArea`; spec 8). An offset end is held at the lesser of critical and normal depth, and a conduit with a dry end whose head cannot reach it carries nothing. Same file and scorer:

| `--swmm5` | Worst node peak depth | Worst link volume |
| :--- | :--- | :--- |
| momentum terms, no end conditions | −2.51 % (81009) | −8.18 % (8060) |
| **with EPA SWMM's end conditions** | **−2.51 % (81009)** | **−7.84 % (8060)** |

Peak depths and peak flows move by less than 0.01 percentage points everywhere. The end conditions change little here, because the one offset end (8060 into 82309) is critical only while 82309 is low.

### Where the remaining difference comes from: node storage

EPA SWMM 5.2.4 was run on the same file with a 30 s report step (swmm-toolkit 0.17.0), against Inundate `--swmm5` at the same step. The fill of 80608 and 82309 follows the same sequence in both engines, but Inundate runs about 300 s ahead:
- at 600 s, 80608 is 0.89 ft deep in Inundate and 0.65 ft in EPA SWMM, with the same inflow through 8040 (22.6 and 21.8 cfs);
- 82309 then rises past the crown of 1602 and jumps (6.0 to 14.6 ft in 30 s) at 1710 s in Inundate and about 1980 s in EPA SWMM.

At the 900 s report steps that the case scores, this shift falls on the 1800 s sample, where 8060 carries 5.5 cfs in Inundate and 43.2 cfs in EPA SWMM. That one sample is most of 8060's −7.8 % volume.

The cause is how each engine stores water at a node:
- **Inundate** stores half of each attached conduit at each end node, as a fixed function of level (spec 3.1).
- **EPA SWMM** gives a node a surface area that its conduits' flow classes assign each step (`findSurfArea`). At a critical end, the whole conduit's surface goes to the upstream node, so 8060's full 2075 ft counts at 80608. Closed conduits keep the top width they have at 96 % of full depth, so a node does not lose its conduits' area at their crowns. Above the highest crown, the EXTRAN surcharge rule takes over, blended with the last free-surface area up to 1.25 times the crown depth (`dynwave.c`, `setNodeDepth`).

**Experiment (not committed):** giving 80608 the whole of 8060's storage, as `DN_CRITICAL` does, brings the early fill into line with EPA SWMM (80608 0.67 ft against 0.65 ft at 600 s, 1.53 against 1.53 ft at 960 s). The later jump at 82309 is still early, because Inundate's 82309 loses its conduits' area above their crowns, which EPA SWMM's 96 % rule and surcharge blend prevent.

Porting EPA SWMM's node storage into `--swmm5` would mean replacing Inundate's volume functions with a surface area that changes from step to step, so that mode would no longer conserve volume exactly. That is a decision for review (spec 8). The case still fails the 1 % gate.

Gate check: `scripts/score_benchmark1d2d.sh` on this change passes 13/13 expected cases, and all 32 result files are byte-identical to those of the momentum change before it.

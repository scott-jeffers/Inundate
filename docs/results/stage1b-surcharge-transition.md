# Stage 1b: the surcharge transition at steady state

**Question:** where a pipe runs full downstream and free upstream, does Inundate put the transition, and the profiles either side of it, where the equations do? Inundate has no Preissmann slot: above the crown a conduit's area stops changing and the level becomes the piezometric head (spec 3.3).

**Inputs.**
- Inundate at the commit of this change.
- A 2 km circular pipe, 1.0 m in diameter, slope 0.001, `n` 0.013, carrying 0.6 m³/s to an outlet held 1.5 m above its invert. Junctions every segment, with 1.167 m shafts, as in A1D-005. Segments of 100, 50 and 25 m. 50 s calls of `advance` with 5 s maximum steps, from 0.8 m depth.
- The test `surcharged_reach_meets_a_free_surface_profile` (`crates/inundate-hydraulics/tests/step.rs`), which holds the reference and the 25 m run.

## Reference

The pipe's full-flow capacity at this slope is 0.758 m³/s, so 0.6 m³/s runs part full at normal depth. Its full-pipe friction slope is `S_f = (Q n / (A R^{2/3}))² = 6.263e-4`. Downstream, the pipe is full and the grade line falls at `S_f` while the invert falls at 0.001, so the pressure head drops by `0.001 − S_f` per metre going upstream. It reaches the crown 1337.8 m upstream of the outlet. Upstream of that, the free-surface profile is the M1 curve `dy/dx = (S₀ − S_f) / (1 − Fr²)`, integrated from the crown by fourth-order Runge–Kutta in 1 cm steps with the circle's exact geometry. It falls to 0.733 m at the inlet, 2 km from the outlet, against a normal depth of 0.707 m.

The reference is semi-analytic: exact in the full reach, and an ODE solved far below the errors measured here elsewhere.

## Results

Worst depth error against the reference:

| Segment | Conduit advection | Free surface (worst at) | Pressurized reach |
| :--- | :--- | :--- | :--- |
| 100 m | upwind (default) | 2.93 mm (1700 m) | 0.064 mm (1300 m) |
| 100 m | end areas | 1.36 mm (1700 m) | 0.0005 mm |
| 50 m | upwind | 1.32 mm (inlet) | 0.0005 mm |
| 50 m | end areas | 0.29 mm (1350 m) | 0.0005 mm |
| 25 m | upwind | 0.82 mm (inlet) | 0.0005 mm |
| 25 m | end areas | 0.29 mm (1350 m) | 0.0005 mm |

Flows are 0.6 m³/s in every link to 10⁻⁸.

- **The pressurized reach is exact** to half a micrometre: with the area constant, the full-pipe momentum balance is the reference's grade line. The one exception, 0.064 mm at 100 m upwind, is the junction just below the crown (1300 m, 1.014 m deep), whose upstream conduit is part full: its upwinded momentum flux comes from that conduit.
- **The transition** falls between the right junctions in every run: the deepest junction below 1.0 m is the first upstream of 1337.8 m.
- **The free surface** converges at about first order under upwind advection (2.93, 1.32, 0.82 mm), as on A1D-005 (Section 4.3). The end-area form stops at 0.29 mm at 1350 m, the junction 12 m above the crossing, where the conduit spanning the crown takes its area at its mean depth.

## A solver stall, found and fixed

At 25 m segments with upwind advection the run stopped at the 1325th call (and at 50 m, by the 10 685th): `NotConverged`, after 100 outer iterations, with the worst residual at 1.00003 times its tolerance, at a pressurized junction (1.089 m deep). The levels were steady to 10⁻¹¹ m.

**Cause.** The inner iteration tests `P(η) − [Q(η^m) + q(η^m)(η − η^m)] + Tη − b`; the outer one tests `V(η) + Tη − b`. At a fixed point these are equal, but they are rounded differently. The inner test accepted a point at 0.99999 of its tolerance; the outer test put it at 1.00003. The next inner iteration started from that point, accepted it again with no Newton step, and the outer iteration repeated until its limit.

**Fix (spec 5.2.1).** The inner iteration stops at half the tolerance of the final test, so its solution passes the outer test with a margin far above rounding. The test above runs to call 1400 and fails with the old rule (verified by setting the fraction back to 1).

## Gate

`scripts/score_benchmark1d2d.sh` passes 13/13 expected cases. The inner fraction changes results at the level of the solver tolerance, compared sample by sample with `main`:
- A1D-001, A1D-002, A1D-005, A12-010, A12-011, A1F-001, A1F-040 and EA4: at most 4 × 10⁻¹⁰ (m or m³/s).
- A1F-010 and A2A-010: at most 7 × 10⁻⁶ m.
- A12-012: velocities on films 4 nm deep (2.29 m/s against 0.002 m/s), depths within 2 × 10⁻⁵ m; discharged volume error −0.00120 → −0.00119 %, surface left 0.00049 → 0.00046.
- B-EXTRAN-001: the same peaks (worst −10.36 % at 81309); worst link volume +5.244 → +5.244 %. The largest change at a sample is on the rising limb of the surge (t = 1830 s): 0.11 ft at 80608 and 1.7 cfs in link 1602, where the step-by-step sensitivity was already seen in `stage1b-conduit-upwind.md`.

## Not covered

This is a steady case. A moving pressurization front (a pipe filling, with the interface travelling as a bore) has its own jump conditions, and is the next check.

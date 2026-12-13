# Drexel: manholes that stay empty at 5 s steps

Spec 4.1 (friction, conduit lip) and 5.2 (empty volumes). Recorded 13 Dec 2026 on the 4-core Xeon used for the other Drexel notes, with `crates/inundate-io/tests/swmm/drexel_campus.inp` (US units, so depths are in feet) and a 5 min report step.

## The error

The time-step error was measured against the same engine at steps of at most 0.1 s (`--courant 0.05 --dt-max 0.1`, about 1.08 million steps). At the model's own 5 s step, main's node depths sat p99 0.037 ft and at most 0.46 ft from that run. EPA SWMM 5.2.4 at 5 s sits p99 0.0006 ft from its own 0.5 s run.

Most of the p99 came from three manholes on steep pipes (MH056, MH064, MH065). From 2 h to 11 h the 0.1 s run holds MH064 at 0.036 to 0.083 ft; EPA SWMM, at 5 s and at 0.5 s, holds it at the same depths to 0.001 ft. Main at 5 s held it at 0.000 to 0.009 ft. At 10 s, whole stretches of the main line did the same: MH095 at 0 ft for 11 hours where the 0.1 s run holds 0.08 to 0.28 ft.

Started from the 0.1 s run's state at 30,000 s, the 5 s step holds MH064 at 0.051 ft. So the 5 s scheme has the right answer as a steady state, and a second, spurious one that it fell onto from the start.

## Why

A trace of C064 (MH064 to MH072, 2.8 % slope) at 5 s steps showed a 2-step cycle:

1. A step drained MH064 completely. The solve's level for the empty volume came out 0.70 m below its bed. That level only balances an outflow larger than the water held; the volume is flat below its bed.
2. The next step read that level as time-n water far below C064's invert. Under the lip rule (spec 4.1) C064 was dry, so it carried nothing and MH064 filled from C056.
3. The step after that started from zero flow. The pipe's area came from the mean end depth, including the water standing at its lower end, so it drained MH064 below its bed again, at the flow of two steps.

With the level stored at the bed and the pipe kept wet while it carries flow, the cycle became a smooth empty state: the friction factor at the trace depth was so large that the carried flow `Q^n / (1 + Δt γ)` collapsed. With `w = 0`, a flow near its friction balance moves by the factor `(1 − Δt γ) / (1 + Δt γ)` a step. That factor alternates once `Δt γ > 1`, and in these shallow pipes `Δt γ` was 1.6 to 2.2 and far more at a millimetre of depth.

## The change

- **Empty volumes at their bed** (spec 5.2). A volume that the step emptied, from a level at or above its bed, is stored at its bed. Its water and the mass balance are unchanged.
- **A conduit carrying flow stays wet at its lip** (spec 3.1, 4.1). It is dry only when the levels are below the invert of its higher end, or at it with no time-n flow.
- **Friction** (spec 4.1). `γ^n ((1 + w) Q^{n+1} − w Q^n)` with `w = 1 − 1 / (Δt γ)` where `Δt γ > 1`, and 0 elsewhere. The factor above is then zero. Steps with `Δt γ ≤ 1` and 2D faces are unchanged.

The rules work only together. In the experiments, run with full Newton friction (below), dropping either of the first two rules left the 5 s p99 at 0.034 ft, which is also what the friction change alone gives. The first two without the friction change left it at 0.037 ft.

| Drexel, 5 s steps (inp cap) | p99 | max | linear solves | wall, median of 3 |
|---|---|---|---|---|
| main | 0.037 ft | 0.46 ft | 213,613 | 3.99 s |
| this change | **0.0052 ft** | 0.40 ft | **90,176** | **3.62 s** |

The errors are each method against its own 0.1 s run. Most of what is left at 5 s is the empty state, which this change shortens but does not remove: MH064 sits empty until between 6 h and 7 h, then follows the 0.1 s run to 10⁻⁴ ft (0.0471 against 0.0471 ft at 7 h, 0.0636 against 0.0635 at 10 h). Main never left it before the storm peak at 12 h. The test `steep_shallow_manholes_hold_water_at_five_second_steps` (inundate-io) checks MH064 at 10 h and 11 h. The full Newton friction below left the empty state at about 4 h. Removing it entirely is the follow-up below. Main's 0.1 s run and this change's differ by p99 0.005 ft. They differ most at the storm peak (max 0.45 ft at MH018, 42,900 s), where neither 0.5 s nor 0.1 s has converged: the 0.5 s run is 0.56 ft from the 0.1 s run there. Both sit equally far from EPA SWMM's 0.5 s run (p99 0.084 against 0.085 ft): that difference is the methods', not the step's.

**Longer steps** (`--beyond-routing-step --dt-max S`; opt-in, spec 4.4):

| step | main p99 / max | this change p99 / max | this change, wall |
|---|---|---|---|
| 10 s | 0.062 / 0.84 ft | 0.012 / 0.56 ft | 1.91 s |
| 20 s | 0.111 / 1.65 ft | 0.017 / 0.56 ft | 1.09 s |
| 30 s | 0.126 / 1.35 ft | 0.020 / 0.56 ft | 0.87 s |
| 60 s | 0.149 / 1.03 ft | 0.035 / 0.56 ft | 0.87 s |

At 20 s and 30 s steps this change is more accurate in p99 than main at 5 s, in about a quarter of the time. EPA SWMM 5.2.4 runs the model in 1.2 to 1.3 s at its 5 s step. The routing-step cap stays as it is; lifting it is a separate decision.

**Not adopted: full Newton friction** (`w = 1`, `γ^n (2 Q^{n+1} − Q^n)`). On Drexel at 5 s it reached p99 0.0015 ft and max 0.23 ft, and at 30 s p99 0.014 ft. But with it, the downstream pipe in `full_culverts_stay_under_inlet_control_in_a_step` gathers speed more slowly. The culvert's downstream end then stays full at the fourth step, and its flow swings once (0.90, then 0.29 m³/s) before rising to the inflow. The test asserts no such swing. The converged solution (0.05 s steps, with either friction) swings too, between 0.27 and 0.67 m³/s over the first 18 s. Changing the test is the owner's decision.

## Other models

| | main | this change |
|---|---|---|
| Quick gate | 13/13 | 13/13. EXTRAN volume 5.31 → 5.30, A12-012 discharged volume error −0.00115 → −0.00112; the rest are unchanged to rounding |
| Bellinge E3, linear solves | 8,213,716 | 4,338,017 (−47 %) |
| Bellinge E3, 13 sensors | | NSE, RMSE and peak error within 0.012 of main. The largest change is G71F05R_inlet's NSE, −2.416 → −2.403. The means over the sensors are unchanged (NSE 0.356 → 0.358, RMSE 0.518, mean \|peak error\| 0.618). *Corrected:* this note first called these changes within the noise of the 1-ulp control perturbation (`circle-asin.md`). That control moved the scores by at most 0.004, so they are small real changes, not noise |
| Bellinge E3, outflow | 22,398.2 m³ | 22,435.9 m³ (+0.17 %) |
| Exton_2D 2 h, linear solves | 5,206,687 | 4,725,810 (−9 %) |
| Exton_2D vs OpenSWMM, node depth mean \|diff\| at 1 h / 1.5 h / 1 h 55 | 0.053 / 0.034 / 0.036 m | 0.053 / 0.034 / 0.035 m |

`cargo test --workspace --release` passes with no existing test changed, and the new Drexel test fails on main (MH064 at 0.005 ft against 0.064 ft). `lake_at_rest_over_an_island` is why only volumes the step emptied are reset: its island cells start below their beds and keep those levels.

## Follow-up: the first hours (spec 3.1, 4.2)

Above, MH064 still sat empty for the first 6 to 7 hours. A trace at 1 h 40 min showed:

- At the start of each step the manhole was empty. The limiter counts only a volume's own water and sources, so it scaled C064's carried momentum to zero.
- C064's whole flow was then its implicit part. The manhole's dry end took no upstream weight (`ρ = 1`), so the pipe kept the mean area from the water at its lower end (MH072). That conductance drained more than arrived, and the solve's level for MH064 fell 0.41 m below its bed.

Two changes, neither enough alone:

- **The limiter counts water arriving through links** (spec 4.2). Each inflow is scaled by its source's factor, at the largest factors that satisfy every volume (Jacobi sweeps down from 1, at most 64; otherwise the old factors stand).
- **A dry upstream end with water arriving has weight `ρ = 0`** (spec 3.1), the limit of the Froude weighting as the end dries. Its pressure area, and so its conductance, is zero; the conduit carries its time-n momentum, held to the water that arrives.

With only the second, the 5 s p99 is 0.032 ft. With only the first, it is 0.037 ft. MH064 now follows the 0.1 s run from the first hour: 0.0190 against 0.0189 ft at 1 h, and 0.0357 against 0.0356 ft at 2 h.

| Drexel (error against this method's 0.1 s run) | p99 | max | linear solves | wall |
|---|---|---|---|---|
| main before PR 110, 5 s | 0.037 ft | 0.46 ft | 213,613 | 3.99 s |
| PR 110, 5 s | 0.0052 ft | 0.40 ft | 90,176 | 3.54 s |
| this change, 5 s | **0.0023 ft** | 0.40 ft | 90,654 | 3.60 s |
| this change, 10 s | 0.0055 ft | 0.56 ft | 47,469 | |
| this change, 20 s | 0.0098 ft | 0.56 ft | 28,777 | 1.10 s |
| this change, 30 s | 0.013 ft | 0.56 ft | 25,497 | 0.87 s |

Wall times are medians of 3 at 5 s, and single runs otherwise. The 10 s steps (opt-in `--beyond-routing-step`) are now about as accurate as PR 110's 5 s steps, and 20 s steps are more accurate than main's 5 s steps before PR 110 by a factor of 3.8 in p99. The largest errors are all at the storm peak (MH085, 42,900 s), where the 0.1 s reference has not converged either.

| Other models | PR 110 | this change |
|---|---|---|
| Quick gate | 13/13 | 13/13. A12-012's surface-empty error is 0.00039 → 0.00037 and its discharged-volume error is −0.00112 → −0.00110. EXTRAN's volume is 5.30 → 5.31, as before PR 110 |
| Bellinge E3, linear solves | 4,338,017 | 3,695,726 (−15 %; −55 % against before PR 110) |
| Bellinge E3, sensors against before PR 110 | | Means unchanged (NSE 0.356 → 0.354, RMSE 0.518, mean \|peak error\| 0.618). The largest change is G71F05R_inlet's NSE, −2.416 → −2.437. The control moves scores by at most 0.004 |
| Bellinge E3, outflow | 22,435.9 m³ | 22,412.3 m³ (22,398.2 before PR 110) |
| Exton_2D 2 h, linear solves | 4,725,810 | 4,525,970 (−4 %). Agreement with OpenSWMM is unchanged to 0.001 m |

`cargo test --workspace --release` passes with no test changed. The Drexel test now also checks MH064 at 2 h and 3 h, which fail with PR 110 alone.

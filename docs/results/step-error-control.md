# Step-error control for `.inp` runs (spec 4.4)

**A `.inp` run's steps are now set by an estimate of their own error. On the Drexel campus model the run takes 4,147 steps instead of 10,811, in 1.06 to 1.11 s instead of 1.80 to 2.04 s. Its storm peaks are closer to a 0.25 s run: 0.018 ft off on average instead of 0.032 ft, and 0.21 ft at most instead of 0.37 ft. On Bellinge E3 and E6 the change is close to neutral: 7.4 % and 1.3 % more steps, and the sensor scores are unchanged apart from one pump well.**

- **Inundate:** main at `19949bb` (PR 123), against this branch. Release builds.
- **EPA SWMM:** 5.2.4 through `swmm-toolkit`.
- **Models:**
  - Drexel campus: `crates/inundate-io/tests/swmm/drexel_campus.inp` with a 5 min report step. It is in US units, so depths are in feet. Peak errors use the same deck with a 1 min report step.
  - Bellinge E3 and E6: DTU Bellinge, CC BY 4.0, doi:10.11583/DTU.c.5029124. The Inundate-compatible decks are made by `scripts/bellinge/`.
- **Machine:** a 4-CPU cloud container. Drexel timings are 3 runs each, alternating between the two builds. Bellinge wall times ran alongside other runs and are not compared. The work counts, which are exact, are compared instead.

## The method

- After each step, each volume's local level error is estimated from the step's own levels and those of the step before (spec 4.4).
- The root mean square of those estimates over the volumes that measure it sets the next step. That is `Δt · clamp(0.9 √(tol/e), 0.2, 2)`, with `tol` = 0.3 mm.
- Steps run from the file's `ROUTING_STEP`, but no longer than 10 s, up to 30 s. The Courant limit still applies.
- A step lands on a pump switch.
- Left out of the estimate are volumes within 1 mm of their bed, pressurized volumes, and volumes whose outflow the limiter scaled.

## Drexel

Against a run at `--dt-max 0.25 --courant 0.25` (432,000 steps), sampled at a 1 min report step. Peak error is each node's maximum minus the reference's, over the 108 nodes deeper than 0.05 ft. RMSE is per node over the run.

| run | steps | wall | peak error mean / p95 / max, ft | RMSE mean, ft | p99 depth error, ft |
|---|---|---|---|---|---|
| main, 10 s maximum | 10,811 | 1.80–2.04 s | 0.032 / 0.149 / 0.371 | 0.0028 | 0.0056 |
| this change (0.3 mm, 5 s to 30 s) | 4,507 | 1.06–1.11 s | 0.018 / 0.097 / 0.207 | 0.0020 | 0.0074 |
| EPA SWMM, 5 s, against its own 0.5 s run | about 21,700 | 1.32 s | 0.0085 / 0.028 / 0.537 | 0.0027 | |

- The wall times are for the 5 min deck, which takes 4,147 steps with the control on.
- Main's peaks are damped: 89 of the 108 nodes peak low. Its steps through the storm's rise are 10 s, and the error of a θ = 1 step grows with the step.
- The control shortens the steps there, to the file's 5 s, and lengthens them to 30 s elsewhere.
- The 99th percentile of depth errors grows from 0.0056 to 0.0074 ft. That is the cost of the 30 s steps in the long recession.

### Choices measured on the way

These runs used the prototype (`level-error-control-prototype.patch` in the project files). Wall times were single runs.

| variant | steps | wall | peak error mean / p95 / max |
|---|---|---|---|
| fixed 20 s / 30 s / 60 s maximum, no control | 5,487 / 3,777 / 2,652 | 1.30 / 0.93 / 0.86 s | 0.031–0.032 / 0.150 / 0.34–0.37 |
| largest error, 1 mm, 0.5 s to 60 s | 5,927 | 1.47 s | 0.007 / 0.042 / 0.062 |
| largest error, 3 mm | 4,230 | 1.06 s | 0.010 / 0.068 / 0.105 |
| RMS, 0.1 mm, 0.5 s to 60 s | 6,361 | 1.50 s | 0.005 / 0.032 / 0.049 |
| RMS, 0.3 mm, 5 s to 60 s | 4,373 | 1.05 s | 0.018 / 0.098 / 0.208 |
| RMS, 0.3 mm, 5 s to 10 s | 10,933 | 2.25 s | 0.018 / 0.098 / 0.208 |

- Longer fixed steps alone were not adopted. Their peaks are no better than at 10 s, because the Courant limit sets the steps at the peak.
- At a 30 s fixed maximum, the gate's A1D-003 storage-depth error grows from 0.16 mm to 1.4 mm, against a 5 mm bound.
- A tighter tolerance or a shorter shortest step buys more peak accuracy on Drexel. They were not chosen because of Bellinge (below).

## Bellinge E3 and E6

| run | E3 steps | E3 linear solves | E6 steps | E6 linear solves |
|---|---|---|---|---|
| main | 23,660 | 1,462,204 | 20,244 | 988,066 |
| this change | 25,418 | 1,494,623 | 20,502 | 962,668 |

- On E3, 4,014 steps were shortened by the estimate and 343 to land on a pump switch. On E6 the counts were 533 and 317.
- Most steps on both events are still set by the Courant limit.

### Against the sensors

Scored with `scripts/bellinge/score.py`, 4 h warm-up, 12 level series per event.

| event | run | median NSE | median RMSE, m | median \|peak error\|, m |
|---|---|---|---|---|
| E3 | main | 0.781 | 0.242 | 0.233 |
| E3 | this change | 0.781 | 0.242 | 0.233 |
| E6 | main | −1.991 | 0.297 | 0.622 |
| E6 | this change | −2.119 | 0.297 | 0.622 |

- Every series' NSE moves by under 0.003 except the pump well G80F13P: −0.233 to −0.225 on E3 and −0.934 to −1.188 on E6.
- Its pumps cycle on startup and shutoff depths. The phase of the cycle moves with any change to the steps (`beyond-routing-step.md` saw −1.18 to −0.99 on E6 for the step-cap change).
- E6's median moves because that series sits at the median.

### Against a quarter-Courant run (E3)

The reference is `--courant 0.25`, 81,894 steps.

| run | mean depth error, m | p99, m |
|---|---|---|
| main | 0.0009 | 0.0115 |
| prototype, without landing on pump switches | 0.0012 | 0.0203 |
| this change | 0.0009 | 0.0137 |

- Excluding the trunk below the pump well G80F13P (nodes `G80F*`), the prototype's p99 was 0.0054 m against main's 0.0042 m.
- Over the storm, the first 20 h, the control was closer to the reference than main: p99 0.0068 against 0.0084 m.
- The remaining difference is late in the recession, where 30 s steps put the pump cycle out of phase.

### Why the estimate needed care on Bellinge

| failure | where | what was done |
|---|---|---|
| The step collapsed to 1e-7 s at 39,890 s, and the Newton solve then failed with a level of 101 m | A surcharged interior node of a split pipe (`G60R303_G60R302_l1#seg1`) jumped 0.13 m between steps of 1e-5 s | Pressurized volumes are left out, and steps are no shorter than `ROUTING_STEP`. The solver failure at 1e-7 s steps is a defect of its own, recorded below. |
| A node's level depended on the step: 23, 19, 12 and 8 mm at 2, 1, 0.5 and 0.25 s, carrying the same 0.104 m³/s | `G71F06R_ovl`, a weir overflow chamber above a 0.8 m pipe on a 10.7 % slope | Volumes the outflow limiter scaled are left out. With `--entrance` the node stands at 0.202–0.204 m at every step, so the entrance energy, once it is implicit, fixes the node itself. |
| A storage basin's surge, a 56 s oscillation, decays over about 250 s at 0.25 s steps and is damped out by 2 s steps | `G71F05R` | The control uses the root mean square, not the largest error. |
| A two-step wobble of about 1 cm in ponded pipes at 3 s steps, not seen at 7.5 s | `G72R490` | The control uses the root mean square, and steps are no shorter than `ROUTING_STEP`. |

- With the largest error and a 1 mm tolerance, E3 took 38,098 steps and E6 23,647.
- With the root mean square at 0.3 mm but a 0.5 s shortest step, E3 took 28,101 steps.
- Neither improved the sensor scores or the error against the quarter-Courant run.

## Gate

- `SKIP_SLOW=1`: 13/13 expected passes. The known failures are B-EXTRAN-001 and A1F-010.
- Only B-EXTRAN-001 is a `.inp` case. Its worst peak depth is unchanged (node 81309, −10.29 %). Its worst relative volume moves from 5.315 % to 5.337 % (link 8060). It stays a known failure.
- The gate caught a flaw in the first version. That version took the file's `ROUTING_STEP` as the shortest step even when it is longer than the fixed rule's 10 s maximum. B-EXTRAN-001's is 20 s, and node 80408 peaked at 14.79 ft against 13.40 ft with 10 s and with 1 s steps. That made the worst relative peak +10.36 %.
- The shortest step is now `ROUTING_STEP` but at most 10 s. Node 80408 then peaks at 13.40 ft, in 1,274 steps against 2,880.
- Network and coupled runs are unchanged. A12-011's results file is byte-identical to main's.

## Open

- Entrance energy made implicit (spec 3.1). That would remove the step-dependent level at nodes like `G71F06R_ovl`, which today are left out of the estimate.
- The Newton failure at 1e-7 s steps on a surcharged split-pipe node (above). The step floor keeps runs away from it, but tiny steps should be harmless.
- Network (`.json`) and coupled runs keep the fixed rule. Extending the control to them needs a shortest step that such inputs do not name, and a measurement on Exton.

# Culverts: full ends block entry to inlet control, not exit

**Change (spec 6.1).**

- **Within a step:** a culvert under inlet control no longer leaves it because both its ends have filled. It leaves only when its momentum flow falls below the rating, as before.
- **Unchanged:** EPA SWMM's `isFull` exemption still decides where a step starts. A culvert full at both ends at time `n` starts under its momentum equation and does not enter inlet control while full.

**Why.** After PR 84 (`docs/results/culvert-regime-passes.md`), two Exton_2D culverts still cost two extra solves of each step's first pass. Both run full at both ends under inlet control, and not under their momentum equation (links 208 and 307):

- Filling forced each one out.
- Under its momentum equation its flow was 1.39 to 1.83 times the rating and its ends were no longer full, so it re-entered.
- Having left once, it then stayed under inlet control. The exit therefore never changed where a step ended; it only cost a round of pass A and pass B.

## Results

Exton_2D from the snapshot at t = 4,200 s, default settings, one core. "Before" is main at 1224c0f.

| window | build | solves | linear solves | CG iterations | culvert re-solves | pass B |
|---|---|---|---|---|---|---|
| 80 steps | before | 988 | 6,197 | 73,311 | 227 | 489 |
| 80 steps | after | 696 | 4,683 | 55,429 | 81 | 343 |
| 4,200 to 4,800 s | before | 6,422 | 35,955 | 492,304 | 1,174 | 3,135 |
| 4,200 to 4,800 s | after | 5,006 | 29,224 | 402,192 | 466 | 2,427 |

- **Levels:** after 80 steps they agree with main's to 4.1 × 10⁻¹³ m. At 4,800 s they agree to 3.3 × 10⁻⁵ m (99th percentile 10⁻¹³ m).
- **Unchanged:** steps and pressure passes.
- **Quick gate:** 13/13, with every result file byte-identical.
- **Other models:** `culverts.inp` and `roadways.inp` give identical report files.

**Rejected variant: FHWA's rule in full.** The culvert's flow would always be the lesser of inlet and outlet control (Schall et al. 2012), dropping `isFull` also where the step starts and on entry. On the 80 steps that saved 2 more solves (694 against 696), but it moved levels by up to 8.6 cm and a flow by 0.84 m³/s at a culvert that is full at both ends. That changes the culvert law, not just its cost, and would need validating against measured data first.

**Also tried this session and rejected (no change made), on the same 80 steps:**

- *Pressure levels predicted from the previous step* (spec 4.2's first pass): pressure re-solves rose from 178 to 317.
- *Extrapolating the pressure passes per volume* (Aitken, ratio below 0.8): re-solves unchanged at 178, and levels moved by up to 9 × 10⁻⁴ m.

After this change, the pressure passes' tail is a single conduit converging by a factor of about 0.36 per pass, against a tolerance of 3 × 10⁻³ of its full area.

**Test.** `full_culverts_stay_under_inlet_control_in_a_step` builds a culvert that runs full at both ends under inlet control and not under its momentum equation, with a surcharging pipe downstream so the steps take pressure passes. It asserts at most one culvert re-solve per step: the entry. On main before this change, the culvert took 3 re-solves a step.

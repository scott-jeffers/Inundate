# Culvert regimes carry across a step's pressure passes

**Change (spec 6.1).** Each pressure pass of a step (spec 4.2) now starts each culvert in the regime the previous pass ended it in. A culvert that has left inlet control in any pass of the step does not leave it again. Before this change both were reset in every pass, so "leaves inlet control once in a step" held only within each pass.

## How it was found

The counts come from the work-by-cause line (`docs/results/coupled-snapshots.md`) and a diagnostic build (not committed). They were taken over the first 80 steps from the Exton_2D snapshot at t = 4,200 s.

- **Culverts re-solved 724 times in 80 steps.** In passes after a step's first, 96 % of the culvert switches (5,194 of 5,420) moved a culvert back to the regime the previous pass had ended it in. 175 of the 178 later passes ended with the same culvert regimes as the pass before.
- **Carrying the regime alone was not enough.** It cut switches but not rounds of re-solves (548 left). Two culverts drove the rounds: links 208 and 307. Under inlet control each runs full at both ends, so it leaves inlet control. Under its momentum equation it is no longer full, and its flow is 1.39 to 1.83 times the rating, so it re-enters. Once it has left, it cannot leave again in that pass, so it ends under inlet control. Each pass repeated this leave and re-enter, two rounds of pass A and pass B every time.
- **Carrying the "has left" flag** as well ends the repetition after the step's first pass.

## Results

Exton_2D from the snapshot at t = 4,200 s, default settings, one core:

| window | build | solves | linear solves | CG iterations | culvert re-solves | pass B | wall |
|---|---|---|---|---|---|---|---|
| 80 steps | before | 1,982 | 11,121 | 134,741 | 724 | 986 | 86 s |
| 80 steps | after | 988 | 6,197 | 73,311 | 227 | 489 | 58 s |
| 4,200 to 4,800 s (462 steps) | before | 13,328 | 67,806 | 966,713 | 4,627 | 6,588 | 571 s |
| 4,200 to 4,800 s (462 steps) | after | 6,422 | 35,955 | 492,304 | 1,174 | 3,135 | 361 s |

The step sizes, pressure passes (1,383) and regime re-solves (268) are unchanged. Wall times are single runs. The 600 s run after the change shared the machine with the quick gate. The counts are exact.

**Results.**

- Levels after the 80 steps differ from the old build's by at most 1.2 × 10⁻⁶ m (99th percentile 3 × 10⁻¹⁴ m). At 4,800 s they differ by at most 1.3 × 10⁻⁷ m (99th percentile 1.1 × 10⁻¹³ m).
- The largest differences are at volumes 307 to 317, the nodes next to one of the two culverts. That is where a later pass now keeps the regime that the old code re-derived.
- The mass error is unchanged in size: 3.4 × 10⁻⁷ m³ over the 600 s, against 3.3 × 10⁻⁷ m³ before.
- The quick gate passes 13/13, with every result file byte-identical to the base branch's.
- `culverts.inp` and `roadways.inp` give identical report files (roadways: 2 fewer solves).

**Test.** `culverts_leave_inlet_control_once_in_a_step` (since replaced by `full_culverts_stay_under_inlet_control_in_a_step`, `docs/results/culvert-full-exit.md`) built a culvert that runs full at both ends under inlet control and not under its momentum equation. A surcharging pipe downstream gave the steps pressure passes. Every step took at most 3 culvert re-solves; before this change, steps took 6 to 12.

**Still open.** A culvert that ends a step under inlet control should start the next one there (spec 6.1). The code tests this from the stored flow, but after pass B the flow is pass A's rating while the level is pass B's. So about 25 Exton culverts a step start on their momentum equation, at 0.9992 to 0.99999999 of the rating, and switch back in the first round. On this model that costs no extra round, because the two culverts above force that round anyway. A fix would store the regime in the state, which changes the snapshot format, so it is left for a separate change.

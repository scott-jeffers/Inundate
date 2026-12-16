# Ideas from Hydra on the pipe step (2026-12-16)

Hydra (NEER AI, <https://github.com/neeraip/hydra>, read at commit `c2de029`) is a Rust engine for EPA SWMM models. It is AGPL-3.0, so only its published ideas were considered here, re-implemented from EPA SWMM's own method (public domain); no code was read into Inundate. Its performance page claims parity with EPA SWMM 5.2.4 on Bellinge's storm hours with a SWMM-style iteration that skips links whose two ends have settled. This note records what that idea gives in Inundate's nested Newton.

## Method

Decks: `crates/inundate-io/tests/decks/bellinge_small/g71f060_2h.inp` (70 links), `f74f360_1h.inp` (415 links) and `crates/inundate-io/tests/swmm/drexel_campus.inp`. Main at `29eba8d`. Instruction counts from `valgrind --tool=callgrind` (deterministic); wall times best of 7, main and change alternating, idle 4-CPU container.

Baseline (`scripts/bellinge_small/bench.py`, best of 5): g71f060 0.229 s against EPA SWMM's 0.062 s (3.7x, 941 steps); f74f360 1.537 s against 0.383 s (4.0x, 1,011 steps, 1,009 of them Courant-limited). EPA SWMM takes 1,088 steps on f74f360 at 8.86 iterations a step, so the gap is per step: 3.6 network solves a step (pass A and pass B in each of 1.82 pressure passes).

## 1. Geometry kept at an unmoved level (adopted)

A probe counted `VolumeFn::vpq` calls: on f74f360, 8.0 of 16.0 million repeated the same volume's previous call at the same level, bit for bit. Each group's solve now keeps each volume's last `V`, `P`, `Q` and level (spec 5.2.1).

| Deck | main (instructions) | kept geometry | change |
| --- | ---: | ---: | ---: |
| g71f060_2h | 2.150e9 | 2.129e9 | -1.0 % |
| f74f360_1h | 14.523e9 | 14.273e9 | -1.7 % |
| drexel_campus | 9.478e9 | 9.389e9 | -0.9 % |

Results are byte-identical on all three decks. Most repeats are across solves (pass A's last levels start pass B), which a per-solve cache cannot catch; that is why the saving is far below half of the geometry cost.

## 2. Settled groups in pass B (not adopted)

Pass B differs from pass A only where a free structure's water now arrives. A prototype recorded each solve's equations bit for bit (right-hand sides, each link's weight and anchor, clipped outflows, ratings) and re-solved only the groups holding a volume whose row changed; the others kept pass A's levels. A new test held a settled group's levels bit for bit and a changed group equal to a full solve.

- f74f360: outer iterations 33,459 to 23,937, linear solves 53,188 to 50,484, instructions -4.4 % together with section 1. Depths moved by at most 1.6 mm (99th percentile 3.8e-5 m).
- g71f060: -1.1 %; Drexel: +0.2 % (recording the equations costs about what it saves).
- Wall time, best of 7 alternating: g71f060 1.08x, f74f360 1.01x, Drexel 0.96x of main, inside this machine's noise.

Not adopted: no measurable gain, and results change. Groups that receive pass B's transfers are most of the work, so few solves are skipped. The earlier residual-checked version (`/mnt/project-files/drexel-step-error/pass-b-only-changed-groups.patch`) found the same on Bellinge E3 and E6 (4 to 8 %).

## What this says about the gap

Hydra's skip works in an explicit, iterated scheme where a link's update is a few arithmetic operations, so skipping settled links removes most of an iteration. In Inundate each step is several nested Newton solves over groups, and the work that repeats (pass B, pressure re-solves) changes the equations of most groups. Closing the remaining 3.7 to 4x needs fewer solves per step (pass B and the pressure re-solve folded into one iteration), not cheaper repeats.

## 3. Hydra's surface ideas on plane_h10 (none adopted)

Model `crates/inundate-io/tests/decks/small1d2d/plane_h10/inundate` (3,402 cells, rain over the whole plane, 1 h), explicit surface (the `couple` default). Reference: the implicit surface at 0.5 s steps (`--implicit-surface --dt-max 0.5`, 23 s), compared with `scripts/small1d2d/accuracy.py`.

**Dry-cell skip (Hydra's `H_MOVE`, 3 mm by default).** A prototype (`/mnt/project-files/inundate/surface-h-move-prototype.patch`) left a face out of the step when both its cells stood below `h_move`, and gave such a face no stable-step limit. Most cells are a thin film for most of the run: under 3 mm for 98 % of cells at 12 and 48 min, under 1 cm for 89 to 100 % throughout.

| run | face updates | manhole worst RMS (m) | cell depth RMS / max (m) | surface / outflow at end vs reference (m³) |
| :--- | ---: | ---: | ---: | ---: |
| main | 4,170,568 | 0.025 | 0.0002 / 0.008 | -0.75 / +0.79 |
| `h_move` 1 mm | 4,099,411 | 0.025 | 0.0003 / 0.008 | +8.07 / -6.28 |
| `h_move` 3 mm | 3,975,610 | 0.041 | 0.0013 / 0.020 | +100.24 / -96.83 |

At most 4.7 % fewer face updates, while 3 mm holds back 97 m³ of the 2,356 m³ that should leave. A sheet of rain runoff is the flow a threshold stops, so the skip does not suit rain-on-mesh models.

**Rebuilding tiers every fourth macro cycle.** On plane_h10, each advance is one macro cycle (4,864 base steps over 608 coupled steps, 4 tiers), so there is nothing to reuse within an advance. Reuse across advances interacts with the tier-reach change on branch `explicit-tier-reach` (Benchmark1D2D thread) and waits for it.

**Binary `.out` instead of CSV.** The CSV writer is not where the time goes: `run f74f360_1h.inp` executes 14.522e9 instructions without `--out` and 14.523e9 with it. Wall times differed by up to 28 % between repeats on this VM, in both directions, so they are noise. A SWMM `.out` writer would be a compatibility feature, not a speed-up.

## 4. Where the pipe step's extra solves come from (f74f360_1h, for the next design)

On main, f74f360 takes 3,686 solves in 1,011 steps: 1,011 first passes, 832 pressure re-solves (spec 4.2) and 1,843 pass B solves (spec 6.1), so pass B runs in nearly every pass. A probe logged every conduit whose pressure area moved by more than `PRESSURE_TOL` (3e-3 of its full area). The first triggers are mostly near-dry pipes, 3 to 16 mm deep in 150 to 300 mm sections. But leaving conduits below a fraction of their full area out of the test barely helps:

| films left out of the test | pressure re-solves | pass B | linear solves |
| :--- | ---: | ---: | ---: |
| none (main) | 832 | 1,843 | 52,363 |
| under 2 % of full area | 826 | 1,837 | 51,222 |
| under 5 % | 818 | 1,829 | 51,049 |
| under 10 % | 768 | 1,777 | 49,814 |

When the films are left out, deeper conduits trigger the same re-solves: the first pass's predicted levels (spec 4.2) are off by more than the tolerance across the network, not at a few pipes. A quarter-Courant reference (`--courant 0.225`, 3,881 steps) was made for judging the next attempt. The remaining options are method changes for the spec first: a better predictor for the first pass, or the pressure area taken inside the Newton iteration (which loses the convex split of spec 5.2.1 and needs its own proof), and solving free structures' receivers in the same pass (the ordered pass A of `docs/results/bellinge-small.md` already halved pass B's linear solves without a wall gain).

**Predictors for the first pass.** Hydra seeds each trial by extrapolating the last step's level motion at a quarter of its strength. As the first pass's pressure levels (spec 4.2), on f74f360:

| first-pass levels | pressure re-solves | pass B | plain-Newton linear solves |
| :--- | ---: | ---: | ---: |
| explicit Euler step (main) | 832 | 1,843 | 52,363 |
| time-n levels | 1,281 | 2,289 | 63,784 |
| last step's motion, full strength | 846 | 1,857 | 52,292 |
| last step's motion, half strength | 1,230 | 2,241 | 61,960 |
| last step's motion, quarter strength (Hydra's) | 1,246 | 2,256 | 62,640 |
| mean of Euler and full-strength motion | 831 | 1,842 | 52,147 |

No predictor beats main's Euler step: about 0.82 pressure re-solves a step remain whatever the first guess. The fixed point's tolerance, not the guess, sets their number, so fewer solves needs the pressure area inside the iteration or a decision on `PRESSURE_TOL`.

## 5. Pressure tolerance 10⁻² (adopted, 16 Dec 2026, the owner's choice)

`PRESSURE_TOL` (spec 4.2) from 3 × 10⁻³ to 10⁻² of each conduit's full area. Against a quarter-Courant run of f74f360 (`--courant 0.225`, 3,881 steps):

| tolerance | pressure re-solves | instructions f74 / g71 / Drexel | depth error p99 / max (m) | peak error median / p99 (m) |
| :--- | ---: | ---: | ---: | ---: |
| 3e-3 | 832 | 14.69e9 / 2.18e9 / 9.76e9 | 0.0164 / 0.666 | 0.0008 / 0.034 |
| 1e-2 | 373 | 11.96e9 / 1.83e9 / 9.27e9 | 0.0152 / 0.664 | 0.0008 / 0.043 |
| 3e-2 | 235 | | 0.0152 / 0.662 | 0.0008 / 0.043 |
| none (1) | 0 | | 0.0164 / 0.649 | 0.0008 / 0.036 |

The gate's scorecards at 10⁻² match main's, B-EXTRAN-001's volume moving from 2.768 to 2.765 % (still a known failure). Wall time, best of 7 alternating against main at `29eba8d`, two rounds on this noisy VM: g71f060 0.79 and 0.97, f74f360 0.89 and 0.80, Drexel 0.99 and 0.96. Against EPA SWMM 5.2.4's 0.38 s, f74f360 now runs at about 3.7 to 3.8x, from 4.0x.

`full_culverts_stay_under_inlet_control_in_a_step` needed more than 5 steps with pressure passes, and a steady inflow now gives them only in its first steps. Its exercising cases now change their inflow every 10 steps, over 80 steps, and it counts the steps that both enter inlet control and have pressure passes (26 to 44 per case), a stricter count than before.

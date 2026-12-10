# Plain Newton before the nested iteration (spec 5.2.1, step 2a)

**From a warm start, the water-level solver now tries a few steps of plain Newton on `V` itself before the nested iteration. It keeps the result only if it passes the nested iteration's own final test. On the Bellinge fast-loop snapshots this cuts the linear solves by 3.4x at the storm peak, 2.0x on the rising limb and 1.1x in dry weather. Depths agree with main to within 3e-13 m. On the whole July 2021 storm the run is only 4 % faster (452 s against 470 s), because a storm is mostly dry weather, where the solver's linear algebra is not the main cost. Benchmark1D2D passes as before; it exposed a `0 / 0` in the friction of a vanishing film, now fixed.**

- **Inundate:** branch `plain-newton`, on main at `e77d413`. Release build, default settings.
- **Fast loop:** `scripts/fastloop/`, Bellinge event of 2021-07-31 (DTU data, CC BY 4.0, doi:10.11583/DTU.c.5029124); see `docs/results/conduit-courant-speed.md` for the cases.
- **Benchmark1D2D:** `SKIP_SLOW=1 scripts/score_benchmark1d2d.sh`.
- **Machine:** a 4-CPU cloud container. Work counts are exact; timings are not.

## Why

Instrumenting a peak step showed that a pressure re-solve, which starts from levels within millimetres of its answer, cost as much as the first solve: 2 solves of about 4 outer iterations and 4 inner Newton steps each, about 30 linear solves. The nested iteration (Casulli & Zanolli 2012) replaces `Q` by a tangent and solves each tangent problem to full tolerance before it moves the tangent. That is what makes it converge from anywhere, but near the solution it repeats work. From a close start, plain Newton reaches the 10⁻¹² tolerance in about 4 linear solves.

## The change

See spec 5.2.1, step 2a:

- At most `PLAIN_NEWTON_STEPS` (8) plain Newton steps, with `V`'s right derivative on the diagonal.
- A step that would carry a dry volume above its bed stops at the bed. Below its bed a volume's storage slope is zero, so the step knows nothing of the storage it is filling. Without this stop, plain Newton sent empty manholes up to 2 m above their beds, bounced back, and failed in the first solve of every peak step.
- The phase ends as soon as the largest residual ratio fails to fall, or a linear solve fails. The nested iteration then runs exactly as before from the starting levels.
- A plain-Newton result is accepted only by the final test of the nested iteration. The system, tolerance and mass balance are unchanged.

## Solver work, same steps (`inundate bench` work line)

| Case | Water-level solves | Linear solves, main → this | CG iterations, main → this |
| :--- | ---: | :--- | :--- |
| dry (300 s) | 300 | 1,912 → 1,728 (1.11x) | 15,158 → 13,726 (1.10x) |
| rising (60 s) | 140 | 1,332 → 656 (2.03x) | 12,161 → 5,552 (2.19x) |
| peak (60 s) | 272 | 4,126 → 1,221 (3.38x) | 30,760 → 8,801 (3.50x) |

On the same run the fast loop's wall-clock speed-ups were 1.07x, 1.84x and 1.73x. Timing noise on this machine is up to 30 %, so the work counts are the measure. The fast loop's timings also include reading the model, which is most of a 60 s span's run time; the next section measures without it.

In dry weather, plain Newton converges in 4 or 5 linear solves, but so did the nested iteration (about 6). A dry step's cost is elsewhere.

## Whole storm

E6 (2021-07-31, 30 hours), the Inundate-compatible deck, the two builds run side by side:

| Build | Steps | Wall time | Mass error, summed over steps |
| :--- | ---: | ---: | ---: |
| main `e77d413` | 30,534 | 470 s | 1.2e-7 m³ |
| this branch | 30,534 | 452 s | 1.8e-7 m³ |

A callgrind profile of the storm's first 2 hours (dry weather, 1,800 steps, this branch) shows where a step's time goes:

- The water-level solve is 55 % of the run. Conjugate gradients are 13 %.
- Evaluating the volume functions is most of the rest: `volume`, `p`, `q` and their slopes are each evaluated separately, and each evaluation of a circular conduit half takes an `asin` and a `sin` (together 16 % of the run).
- Critical depth, for the conduit advection's node fluxes (spec 4.3), is 13 %.

These are the next targets. Neither changes the method.

## Results

- **Fast loop:** final depths differ from main's by at most 2.7e-13 m (99th percentile). The distance to the fine-step reference is unchanged (2.334e-3, 3.108e-3 and 1.979e-2 m).
- **Unit tests:** all pass.
  - `random_mixed_networks_converge_monotonically` now checks the default solver's residual and, separately, the nested iteration's monotonicity with the plain phase off.
  - A new test, `plain_newton_phase_agrees_with_the_nested_iteration`, solves 300 random networks of manholes, pipes and subgrid cells both ways, from starts near the solution and from dry or far starts. Depths agree to 1e-8 m in every case. From near starts the plain phase takes fewer linear solves in total, and fewer in at least a third of the cases.
- **Benchmark1D2D:** 13/13 expected passes, known failures B-EXTRAN-001 and A1F-010, as on main.
  - A12-012's near-dry surface takes 2,206 steps instead of 2,217. Its discharged volume error goes from −0.001138 % to −0.001148 % (threshold 2 %), and `surface_empty` from 3.961e-4 to 3.989e-4 m³ (threshold 1.8 m³). Its summed mass error goes from 1.5e-9 to 3.0e-9 m³.
  - B-EXTRAN-001 changes by 6e-6 in a metric of 5.23 (a known failure either way).
  - Every other change is below 4e-8 in absolute terms.
  - Linear solves and CG iterations fall or stay level on every case, CG by up to 26 %.

## A defect it exposed: friction on a vanishing film

The first gate run stopped A1F-010 (a wetting front) at 16 s with a NaN conductance. Plain Newton and the nested iteration may end at different levels within the tolerance. The nested iteration's outer iterates rise from the bed, so it leaves a draining cell at its bed. Plain Newton left positive depths of 10⁻²⁴ m, then 10⁻³³ m, and on down to 10⁻²⁴⁵ m. That is correct within the tolerance, but `R^{4/3}` underflowed to zero, and the face friction `g n² |u| / R^{4/3}` gave `0 / 0` for a still film.

Friction is now infinite when `R^{4/3}` underflows (and zero when `n = 0`), the limit as `R → 0`: the film has no conductance and no flow. A moving film already got an infinite rate, so this changes nothing that ran before.

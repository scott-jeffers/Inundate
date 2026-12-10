# The cost of a dry-weather step on Bellinge

**A whole Bellinge storm is mostly dry weather, where the solver's linear algebra is not the main cost of a step. Four changes cut the instructions per simulated dry-weather hour by 19 % against PR 66 and by 12 % against main. Three leave results identical, bit for bit. The fourth, critical depth by Brent's method instead of bisection, finds the same root to within bisection's own tolerance.**

- **Inundate:** branch `fused-volume`, on PR 66 (`plain-newton`). Release build, default settings.
- **Case:** the first 30 minutes of Bellinge event E6 (2021-07-31, DTU data, CC BY 4.0, doi:10.11583/DTU.c.5029124), Inundate-compatible deck: 450 steps of 4 s in dry weather, each with a pressure re-solve and a pass B, so 4 water-level solves per step.
- **Measure:** instructions executed in `simulate_inp_span` (the simulation, without reading the file), by callgrind. They are exact and repeatable, unlike timings on this shared 4-CPU machine.

## Where a dry step's time went (PR 66)

From the callgrind profile:

- The water-level solve was about 55 % of a step and its conjugate gradients 13 %.
- Each Newton iteration evaluated `V`, `P` and `Q` at the same level as three separate calls. Each call computed a circular conduit half's flow area afresh, with an `asin` and a `sin`.
- Critical depth, for the conduit advection's node fluxes and Courant numbers (spec 4.3, 4.4), was 15 % of the simulation. It is a bisection to 1e-13 of the full depth: 45 evaluations of the section's area and width.
- `VolumeFn::bottom`, a search over a manhole's parts, was called in the solver's inner loops; about 5 %.
- Building the sparse matrix sorted its entries again on most calls. Its cache kept one pattern, and a step alternates between the patterns with and without its free structures (spec 6.1).

## The changes

| Change | Results | Instructions, 30 min |
| :--- | :--- | ---: |
| main `e77d413` | — | 16.27 × 10⁹ |
| PR 66 (plain Newton) | within 3e-13 m of main | 17.68 × 10⁹ |
| `VolumeFn::vpq`: `V`, `P` and `Q` in one evaluation, sharing the flow area | identical to PR 66 | 16.29 × 10⁹ |
| Critical depth by Brent's method | root within 1e-13 of the full depth of bisection's | 14.95 × 10⁹ |
| Bottoms computed once per solve; the matrix builder keeps 4 patterns | identical | 14.39 × 10⁹ |

PR 66 alone costs more than main in dry weather. Its plain-Newton iteration evaluates `V`, `P` and `Q` at every step, where the nested inner iteration evaluates only `P`, and in dry weather both need about 5 or 6 linear solves. The fused evaluation removes that cost.

"Identical" means the fast-loop final states (`scripts/fastloop`, dry, rising and peak) and the run's output CSV match byte for byte.

### Critical depth by Brent's method

`critical_depth` solves `q² T = g A³` between just above the invert and just below the crown, as before. It now uses Brent's method (Brent 1973, *Algorithms for Minimization without Derivatives*, ch. 4) on `ln(q² T) − ln(g A³)` in `u = ln h`. Near the invert `A³` and `T` are close to powers of `h`, so in these variables the function is close to linear.

- In a Python model of the circular case (3,000 random diameters from 0.2 to 2 m and flows from 10⁻⁶ to 10 m³/s), it took 11.3 evaluations on average (at most 31) where bisection took 45. On `q² T − g A³` in `h`, it took 20.8.
- The roots agree with bisection's to 5e-14 of the full depth.
- The unit test `critical_depth_agrees_with_bisection` checks 3,000 random circles and trapezoids, open and closed, for flows from 1e-7 to 30 m³/s, against the bisection, to within 1e-13 of the full depth.

On the profile, critical depth fell from 2.65 × 10⁹ to 1.32 × 10⁹ instructions. The rest is its logarithms and the area evaluations that remain.

## Checks

- **Unit tests:** all pass.
- **Fast loop:** final depths within 2.8e-13 m of main (99th percentile). The distance to the fine-step reference is unchanged.
- **Benchmark1D2D:** 13/13 expected passes, as on main. Against PR 66, only A12-011 and A12-012 move. Both changes come from critical depth:
  - A12-011's summed mass error goes from 5.190e-10 to 5.194e-10 m³.
  - A12-012, near-dry, takes 2,197 steps instead of 2,206. Its `surface_empty` goes from 3.989e-4 to 3.917e-4 m³ (threshold 1.8 m³).

## Whole storm

E6 (2021-07-31, 30 hours), the Inundate-compatible deck, this branch and main run side by side:

| Build | Steps | Wall time | Mass error, summed over steps |
| :--- | ---: | ---: | ---: |
| main `e77d413` | 30,534 | 465 s | 1.2e-7 m³ |
| this branch (with PR 66) | 30,534 | 327 s | 1.8e-7 m³ |

That is 1.42x faster. PR 66 alone gave 452 s against 470 s in the same kind of side-by-side run. EPA SWMM 5.2.4 takes 43 s on this storm (`docs/results/bellinge-step-cost.md`).

## Follow-up: time-`n` terms once per step

On the fast-loop snapshots every step makes one pressure re-solve (spec 4.2), and each pass did all its own work from the time-`n` state again. The node momentum fluxes and the conduits' areas at critical depth depend only on that state, so the re-solve now reuses the first pass's values. Results are identical. On the fast loop's dry snapshot (300 s, 75 steps), the step's instructions fall from 6.19 × 10⁹ to 5.89 × 10⁹ (5 %). The 30-minute run above makes no re-solves and is unchanged.

## What remains in a dry step

The water-level solve, now about 60 % of the simulation, does 4 solves per step: two pressure passes (spec 4.2), each with a pass A and a pass B for free structures (spec 6.1). The larger levers are those passes themselves, which are method decisions (`docs/results/bellinge-step-cost.md`).

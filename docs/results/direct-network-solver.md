# A direct solver for network systems (spec 5.1)

The Newton systems of a pipe network are near-trees: on Drexel, groups of about 110 rows with a mean of under 2 off-diagonal entries a row. Conjugate gradients took about 4 iterations each. A sparse `LDLᵀ` with minimum-degree ordering factors these trees with no fill. `inundate_linalg::solve` now tries it first, and falls back to conjugate gradients for denser patterns (2D meshes), for too much fill, for a pivot that is not positive, or for a result that fails the conjugate-gradient stopping rule.

Measured on a 4-core container. Instruction counts are from callgrind and are repeatable; wall times are single runs and vary by about 10 %.

## Drexel campus (`crates/inundate-io/tests/swmm/drexel_campus.inp`)

| | main (75646f7) | direct |
|---|---|---|
| instructions, whole run | 54.5 G | 49.0 G (−10 %) |
| steps / solves / linear solves | 21,600 / 23,542 / 213,612 | same |
| conjugate-gradient iterations | 881,000 | 0 |

Results: node depths differ from main by under 5 µm at the 99th percentile. The largest change is 4.2 mm (MH104, and 6 L/s in C095) at 3,600 s, when the dry pipes first fill; round-off changes alone move depths there by up to 2 cm.

## Bellinge

| | main | direct |
|---|---|---|
| peak snapshot (t = 23,400 s, 60 steps, one thread): instructions in `step` | 3.53 G | 3.28 G (−7 %) |
| of which the linear solve | 0.75 G (`pcg`, 33,280 iterations) | 0.50 G (`solve`, 0 iterations) |
| E3 full event, wall, default threads | 245 s | 224 s |
| E3 full event, wall, one thread | | 241 s |

The first version kept the factorization patterns per thread. A solve's groups run on scoped threads that end with the solve, so the cache was empty every solve and Bellinge E3 ran in 244 s. Callgrind showed `Symbolic::new` as most of the solver's cost. The cache is now shared by all threads.

## Exton_2D, 2 hours, against OpenSWMM 6

Every score matches main's (the PR 101 column of `entrance-energy.md`): node depth mean |diff| 0.053 / 0.034 / 0.036 m, coupled nodes 0.055 / 0.049 / 0.119 m, surface level where both are wet 0.180 / 0.135 / 0.184 m, mass error 5.4 × 10⁻⁵ m³, 5,175 pressure re-solves. Wall time 262 s, against 321 s for main on an earlier day (not run side by side).

## What this leaves

On Bellinge, the linear solve is now 15 % of a step. The rest is Newton's function evaluations (`vpq`, about 30 %), the link solves (about 30 %), and building the matrices. One thread runs a peak snapshot faster than four, and the default 4-thread E3 run spends 34 s in system time, mostly starting threads each solve. A persistent thread pool is the next measurement. Parsing the `.inp` costs 8.8 G instructions on Bellinge (allocation-heavy string handling), about 2 s a run.

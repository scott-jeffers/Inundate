# Multigrid preconditioner for hard linear solves (spec 5.1)

## Why

On Saturday-SWMM's Exton_2D model, Inundate's first 2 hours took 14.0 M conjugate-gradient iterations under the Jacobi preconditioner (`exton2d-short-run.md`). Spec 5.1 has always named aggregation multigrid for large systems.

## What Inundate does

- **Rows that are their own equation** are solved directly. These are rows with nothing off the diagonal, such as a dry cell or an isolated node. CG iterates over the other rows only.
- **On 1,000 coupled rows or more**, a solve still unconverged after 30 Jacobi iterations restarts from where it stands. The preconditioner is then one V-cycle of smoothed-aggregation multigrid (Vaněk, Mandel and Brezina 1996): greedy aggregates, a Jacobi-smoothed prolongation, Galerkin coarse matrices down to 100 unknowns, and forward then backward Gauss–Seidel.
- **A semidefinite system** keeps Jacobi. This is a coupled group with no storage slope, which Newton's plain phase can produce. Its coarsest matrix has a pivot below 1e-12 of its largest diagonal entry.

## Checks

**Captured systems.** Ten systems from the flooded period of Exton_2D, captured from the run (3,130 coupled rows each), compared in Python (SciPy and PyAMG 5.4.1). At the same 1e-10 relative tolerance:

| | Iterations |
| :--- | ---: |
| Jacobi | 93 to 817 |
| Smoothed aggregation | 19 to 59 |
| Plain aggregation (first system) | 25 |

A plain-aggregation V-cycle, the Notay-type alternative before its K-cycle, took 25 iterations on the first system against smoothed aggregation's 15. One captured system had a right-hand side of 4e17 and was singular, and neither preconditioner converged on it. It comes from Newton's plain phase (below).

**Tests.** In `crates/inundate-linalg/tests/amg.rs`:
- An 80 × 60 surface with conductances over four orders of magnitude, plus 500 dry rows, solves to 1e-10 in a fifth or fewer of Jacobi's iterations. The dry rows are solved exactly.
- The V-cycle is symmetric and positive.
- A semidefinite Laplacian is declined by the multigrid and still solved, since its right-hand side is consistent.

**Exton_2D, first 2 hours.** Both builds ran side by side on the same 4-core container (`--dt-max 5`):

| | Before (PR 80) | Multigrid |
| :--- | ---: | ---: |
| Wall time | 5,771 s | 4,563 s |
| CG iterations | 13,969,035 | 9,793,037 |
| Steps, water-level solves, linear solves | 3,487 / 73,826 / 410,443 | 3,487 / 73,826 / 410,442 |
| Mass error | 2.18e-6 m³ | 2.19e-6 m³ |

The multigrid run is 21% faster. Its run started 7 minutes later, and the build before ran its last 20 minutes alone, so the comparison if anything favours the build before. Alone, that build took 4,353 s earlier (`exton2d-short-run.md`).

Every node and cell depth agrees with the earlier 2-hour run within 3.2e-9 m.

The first 80 minutes are almost unchanged: 1.903 M CG iterations either way, because few solves there need more than 30 iterations.

**Where the CG work is.** A counting build of the code before this change shows that 9.4 M of the 14.0 M iterations, in 345,000 of 410,000 linear solves, come from Newton's plain phase (spec 5.2.1, step 2a). 64 of those solves hit the 10,000-iteration cap. That phase, not the preconditioner, is the next target.

**Gate.** `SKIP_SLOW=1` passes 13/13. Every file except two is byte-identical. In A12-011 and A12-012 the multigrid engages, and depths move by at most 9e-6 m. The scorecard metrics that change, all far inside their limits:

| Case | Metric | Before | After | Limit |
| :--- | :--- | ---: | ---: | ---: |
| A12-011 | water_balance | -1.256e-10 | -1.211e-10 | 0.5 |
| A12-012 | discharged_volume | -0.001164 | -0.001163 | 2.0 |
| A12-012 | surface_empty | 0.0004367 | 0.0004405 | 1.8 |
| A12-012 | water_balance | 1.338e-9 | 1.261e-9 | 0.5 |

A12-012's reported velocities differ by up to 3 m/s, but only in films 1e-10 to 1e-6 m deep, where velocity is discharge over a near-zero depth.

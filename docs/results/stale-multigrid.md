# A kept multigrid that no longer fits is rebuilt (2026-12-14)

**On plane_h10, the small coupled 1D/2D model of 2,885 triangles (3,042 cells, `small1d2d.md`), a few linear solves ran over a thousand CG iterations each on a multigrid hierarchy kept from an earlier matrix. Rebuilding the hierarchy when a kept one has not finished within 30 iterations cuts the run from 8.9 s to 5.9 s on one thread. Levels are unchanged to 1 × 10⁻¹¹ m.**

## Finding it

- Profile (callgrind, `--threads 1`, the whole hour, main at `029630a`): linear solves were 69 % of instructions, and the multigrid V-cycle alone 31 %.
- Turning the multigrid off (Jacobi only, in a scratch build) made the run faster: 4.7 s against 8.5 s, best of 3. So the multigrid cost more than it saved.
- Counting each solve's multigrid iterations (scratch build): only 15 linear solves reached the multigrid. The one that built a fresh hierarchy took 13 iterations. The 14 that used a kept hierarchy took 1,100 to 1,170 each.
- A hierarchy is kept within one water-level solve for its later linear solves on the same coupled rows (PR 128, spec 5.1). The rows stay the same when a manhole's exchange changes regime between re-solves, but the matrix changes, and the kept hierarchy no longer fits it. Conjugate gradients still converge to the same tolerance, only very slowly.

## Change

A kept hierarchy gets `KEPT_MULTIGRID_ITERATIONS` = 30 iterations. If the solve has not finished by then, a hierarchy is built for the matrix at hand, finishes the solve, and is kept in its place (`pcg_reusing`, spec 5.1). `Multigrid::stale` counts these rebuilds.

## Measured

One thread, main against this change, on an otherwise idle 4-CPU container:

| run | wall s, main | wall s, new | linear solves | CG iterations, main | CG iterations, new | max \|Δh\| m |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| plane_h20 coupled | 0.79 | 0.89 | 3,773 | 23,048 | 23,048 | 0 |
| plane_h10 coupled | 8.91 | 5.87 | 4,864 | 53,890 | 41,393 | 1.0 × 10⁻¹¹ |
| plane_h10 surface only | 2.61 | 2.52 | 2,455 | 9,099 | 9,099 | 0 |
| plane_h5 coupled | 50.7 | 51.5 | 7,428 | 87,727 | 87,727 | 0 |
| plane_h5 surface only | 16.98 | 17.73 | 3,501 | 21,296 | 21,296 | 0 |

- Where no kept hierarchy went stale, the work counts and results are identical, and the wall times differ only by timing noise (about 10 % on this machine).
- On plane_h5, 1,000 linear solves reached the multigrid. 804 of them built a hierarchy and 196 used a kept one, and none ran past 35 iterations in total. Its coupling overhead (51 s coupled against 17 s for the surface alone) has another cause. The coupled system is one connected group that Jacobi takes about 24 iterations per solve to finish, against 6 for the surface's separate groups.

# Threads no longer slow the small 1D/2D models down (2026-12-14)

On the small coupled models (`small1d2d.md`), `--threads 4` was slower than `--threads 1` at every size. The command line's default is all cores, so every run paid for it.

**Cause.** A solve shares its groups among scoped threads that end with the solve. Each thread's `CSR_BUILDER` (the kept sparsity patterns that let a matrix skip its sort, spec 5.1) was thread-local, so it was lost after every solve, and each group's pattern was sorted again on every Newton iteration. In a callgrind profile of plane_h10's surface (4 threads, the default), `CsrBuilder::build` was 29 % of all instructions and its sort 24 %. On one thread it was 5.4 %. `inundate-linalg`'s direct solver already kept its patterns in a shared cache for this reason (`ldl.rs`).

**Fix.** The kept patterns now outlive the threads. Worker `t` of a threaded solve takes slot `t`'s builder for its run and hands it back (`WORKER_BUILDERS` in `newton.rs`). The groups' assignment to workers is fixed (largest first, each to the least-loaded), so a group usually returns to the slot that kept its pattern. A builder only caches, so the matrices, and the results, are unchanged.

**Results unchanged.** The results files of plane_h20 and plane_h10 coupled and plane_h5's surface alone are byte-identical at 1 and 4 threads, and to main's.

**Speed** (wall s, best of 2, idle 4-CPU container):

| run | main, 1 thread | main, 4 threads | this, 1 thread | this, 4 threads |
| :--- | ---: | ---: | ---: | ---: |
| plane_h10 surface only | 2.47 | 4.44 | 2.51 | 2.95 |
| plane_h10 coupled | 7.30 | 8.84 | 7.78 | 7.26 |
| plane_h5 surface only | 16.98 | 25.51 | 17.04 | 18.10 |

Four threads now cost about the same as one. They still gain nothing on these models. Coupled, the manholes join everything into one group, which runs on one thread. Surface only, one group (the street's flow) carries most of the work. Timing varies about 10 % from run to run on this machine.

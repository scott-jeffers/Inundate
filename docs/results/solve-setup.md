# Less setup per group solve in the water-level Newton (network step)

**The water-level solve now builds its matrix only when a group needs a linear solve, finds its groups once, sizes its lists once, shares a manhole's parts when an outflow term is added to it, and reuses its working vectors from one solve to the next. Results are identical bit for bit. On the small 1D/2D models with the explicit surface, the network step does 27 % fewer instructions and whole runs take 5 to 11 % less time; on the Drexel campus pipes, 3 % and 1 %.**

- **Inundate:** `main` at `e3cfb23` (PR 151) against this branch. Release builds.
- **Models:** `crates/inundate-io/tests/decks/small1d2d/plane_h{20,10,5}/inundate` (`couple --explicit-surface`, one thread unless stated) and `crates/inundate-io/tests/swmm/drexel_campus.inp` (`run`).
- **Machine:** a 4-CPU cloud container, idle. Instruction counts are from callgrind and are repeatable; wall times are the best of 5, the two builds alternating.

## Where the network step's time went

With the explicit surface (spec 4.5) the coupled step is an implicit network step (the pipes, the manholes and an island of surface cells around each) and then the explicit surface. On plane_h20 the network step was 42 % of a run's instructions, on plane_h10 and plane_h5 about 20 %.

That step is small: 82 volumes on plane_h20, 361 on plane_h5. Its water-level solve splits into many small groups (on plane_h5, 50,100 group solves in an hour, most of 2 to 6 rows; islands of 61). 56 % of the group solves (58 % on plane_h20) pass the final test at their starting levels and need no linear solve at all. Yet every group solve built its matrix, found its groups again, grew its lists entry by entry and allocated about 20 working vectors. Allocation alone was about a quarter of the network step on plane_h20.

## The changes

All in `crates/inundate-hydraulics/src/newton.rs` unless noted. None changes an operation on a level or a flow.

| change | why |
|---|---|
| `T`, its diagonal positions, its copy and the multigrid are built at a group's first linear solve | most groups need none |
| A group's own solve (`one_group`) skips the search for groups; a solve finds its groups once (the same `components` result served twice) | the union-find ran twice per group solve |
| The matrix entries, the conducting links, and each group's links and anchors are sized before they are filled; so are the link solve's edges and anchors (`step.rs`) | growth by reallocation |
| The nested iteration's start (`cold`, `eta_m`) and convexity test are made only if plain Newton has not settled the group | as for the matrix |
| `NEWTON_DEBUG` is read once per process | `getenv` on every group solve |
| A solve's working vectors come from a per-thread pool (`Pooled`) and return to it | about 20 allocations per group solve |
| `VolumeFn::Sum` holds its parts as `Arc<[VolumeFn]>` (`inundate-geom`) | an outflow term added to a manhole cloned the manhole's parts on every solve |

## Results

**Identity.** On plane_h20, plane_h10 and plane_h5 with the explicit surface, plane_h20 and plane_h10 with the implicit surface, and the Drexel campus run, the results CSV is byte-identical to main's, and so are the work counts (steps, solves, outer iterations, linear solves). `cargo test --workspace`, `cargo clippy` and `cargo fmt --check` pass.

**Instructions** (callgrind, whole run):

| model | main, whole run | new, whole run | main, `step` | new, `step` | `step` change |
|---|---:|---:|---:|---:|---:|
| plane_h20, explicit | 1.706 G | 1.511 G | 0.716 G | 0.520 G | −27 % |
| plane_h10, explicit | 6.248 G | 5.906 G | 1.251 G | 0.912 G | −27 % |
| Drexel campus | 9.653 G | 9.390 G | 7.741 G | 7.475 G | −3.4 % |

**Wall time** (best of 5, alternating, idle machine):

| model | main | new | ratio |
|---|---:|---:|---:|
| plane_h20, 1 thread | 0.145 s | 0.129 s | 0.89 |
| plane_h10, 1 thread | 0.584 s | 0.536 s | 0.92 |
| plane_h5, 1 thread | 3.415 s | 3.217 s | 0.94 |
| plane_h5, 4 threads | 2.078 s | 1.912 s | 0.92 |
| Drexel campus | 0.845 s | 0.835 s | 0.99 |

The Drexel run gains little: its groups are larger (one group of about 110 rows per solve) and its time is in geometry (`circle_area_width`, critical depth) and the link solve, not in setting up the solve.

## Tried and not adopted: longer network steps through implicit island advection

On plane_h5 the network step is held to about 2.2 s by the advective Courant limit of the island faces (1,080 of 1,143 steps), where its conduits allow 15 to 25 s. A prototype took each island face's own advection term implicitly (backward Euler on the upwind self term, `∂(adv)/∂u` added to the face's denominator), so the islands set no Courant limit. The run fell from 1,143 to 360 steps and from 3.6 s to 2.2 s, but the manhole depths moved away from the 0.5 s implicit reference: worst RMS 0.149 m against 0.024 m on plane_h5 (0.085 against 0.029 m on plane_h10, 0.070 against 0.025 m on plane_h20). At the same 2 s steps the two treatments agree (plane_h5 0.010 against 0.011 m), so the error is the longer coupling step, not the scheme: the Courant limit had been keeping the manhole exchange accurate. Not adopted.

## Commands

```
CARGO_PROFILE_RELEASE_DEBUG=line-tables-only cargo build --release --target-dir /tmp/tdbg
cp -r crates/inundate-io/tests/decks/small1d2d/plane_h20/inundate /tmp/w/h20   # and h10, h5
cd /tmp/w/h20
valgrind --tool=callgrind inundate couple coupling.json --threads 1 --explicit-surface --out /dev/null
NEWTON_DEBUG=1 inundate couple coupling.json --threads 1 --explicit-surface --out /dev/null 2>&1 | grep ^NWT
```

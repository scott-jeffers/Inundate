# Small coupled 1D/2D speed tests: Inundate against OpenSWMM 6 (2026-12-14)

**On three small coupled models, a street on a sloped plane meshed by OpenSWMM's mesher MeshKit at 735, 2,885 and 11,340 triangles, both engines run in seconds. Inundate is 5 to 8 times slower than OpenSWMM 6 on one thread each. Against OpenSWMM on 4 threads it is 10 to 17 times slower, because Inundate gets slower, not faster, with more threads. Coupling doubles Inundate's cost over its surface alone. Its surface alone is still about 3 times slower than OpenSWMM's whole coupled run, because Inundate pays for an implicit solve on every step but its steps are still capped at an advective Courant number of 1.**

> **Later (2026-12-14).** The converter's exchange law was wrong for these decks (weir and orifice instead of OpenSWMM's default orifice alone), which caused the M4/M5 gap below and changed the work. See `small1d2d-exchange-law.md`. The timings here predate that fix.

These models replace Exton and Bellinge as the fast loop for coupled speed work: a full run of the largest takes under a minute.

## The models

`crates/inundate-io/tests/decks/small1d2d/plane_hH/`, made by `scripts/small1d2d/make_models.py` with MeshKit 0.2.0 (`pip install hydrocouple.meshkit`, Apache-2.0). The meshes are deterministic: rerunning the script gives the committed files byte for byte.

- **Ground:** a 400 m × 200 m plane falling 1 % to the east, with a 1 % cross-fall to a street along y = 100 m: z = 100 − 0.01 x + 0.01 |y − 100|. Manning's n 0.03. The street line is a MeshKit constraint, so each manhole sits on a mesh vertex.
- **Mesh:** MeshKit triangles with a maximum edge of H = 20, 10 and 5 m (735, 2,885 and 11,340 triangles). The low east edge is `NORMAL_FLOW` (slope 0.01). The other edges are walls.
- **Network:** manholes M1 to M5 at x = 40, 120, 200, 280 and 360 m on the street. Each is 2 m deep, with its rim at the ground, and joined to the surface by `[2D_VERTEX_NODE_MAP]` (CD 0.65, area 1 m²). Pipes are 0.45 m, then 0.6 m for the last two reaches, at the ground's 1 % slope, to a free outfall at x = 420 m, outside the mesh.
- **Load:** a 0.6 m³/s triangular inflow at M1 (peak at 15 min, gone at 45 min, 810 m³) and 60 mm/h of rain on the surface from 10 to 30 min (1,600 m³, from one gage through `RAINFALL_MODE`). A 0.45 m pipe at 1 % carries about 0.29 m³/s full, so M1 to M3 surcharge, water runs down the street and drains back into the lower manholes, and the rest leaves by the east edge. One hour is simulated.
- **Inundate's inputs** (`inundate/` beside each deck) come from `scripts/openswmm2d.py DECK mesh inundate --cell C --cell-px 1 --runoff inundate`. The square cells are sized so that their number matches the triangles' (722, 3,042 and 11,250 cells inside the mesh), with an odd number of them across the street's width so the street line falls mid-cell. Each cell is one subgrid pixel.

`crates/inundate-io/tests/small1d2d.rs` runs the smallest model through the hour in the test suite (1.5 s). It checks the inflow (2,410 m³, OpenSWMM's figure too), mass error and the volume balance.

## Speed

`scripts/small1d2d/bench.py crates/inundate-io/tests/decks/small1d2d WORK --inundate target/release/inundate --repeat 2`, on an otherwise idle 4-CPU container, with main at `671d13a`. Each figure is the best of 2. OpenSWMM is `openswmm==6.0.0a4.dev3` `engine.run`, timed inside its process, with `THREADS` set in `[OPTIONS]` (its CPU explicit marcher, `FULL_SWE`, 4 local time-step tiers, and `DYNWAVE` pipes). Inundate is `couple` with `--threads`. "Surface only" is the same model with the manholes removed. "Pipes only" is `inundate run network.inp` with the M1 inflow and no rain.

| model | triangles / cells | threads | OpenSWMM s | Inundate coupled s | ratio | Inundate surface only s | Inundate pipes only s | Inundate steps | linear solves coupled / surface | CG iterations coupled / surface |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| plane_h20 | 735 / 722 | 1 | 0.21 | 1.13 | 5.4x | 0.41 | 0.01 | 389 | 5035 / 1926 | 58353 / 4176 |
| plane_h20 | 735 / 722 | 4 | 0.15 | 1.53 | 10.4x | 0.76 | 0.01 | 389 | 5035 / 1926 | 58353 / 4176 |
| plane_h10 | 2,885 / 3,042 | 1 | 0.80 | 6.14 | 7.7x | 2.68 | 0.01 | 542 | 5292 / 2455 | 47821 / 9099 |
| plane_h10 | 2,885 / 3,042 | 4 | 0.48 | 7.03 | 14.6x | 4.37 | 0.01 | 542 | 5292 / 2455 | 47821 / 9099 |
| plane_h5 | 11,340 / 11,250 | 1 | 5.51 | 37.90 | 6.9x | 17.30 | 0.01 | 993 | 7633 / 3501 | 74241 / 21296 |
| plane_h5 | 11,340 / 11,250 | 4 | 2.96 | 50.87 | 17.2x | 26.94 | 0.01 | 993 | 7633 / 3501 | 74241 / 21296 |

OpenSWMM took 2,214, 4,585 and 10,021 internal surface steps (its report's "Internal Steps"). Inundate took 389, 542 and 993 steps.

## Where Inundate's time goes

Instruction counts are from callgrind on plane_h10 with `--threads 1`, over the whole hour.

- **Coupled, 60.4 G instructions; surface only, 24.0 G.** Coupling multiplies the cost by 2.5. The pipes alone cost almost nothing (0.01 s).
- **Why coupling costs so much.** Over the storm (0 to 1,500 s) the two runs take the same steps (216 and 215). The coupled run does 1,968 linear solves against 780, and 31,379 CG iterations against 2,570.
  - The extra solves are the network's re-solves (232 pass B, 131 pressure, 14 regime). The manholes join the pipes and the surface into one group, so each re-solve solves the whole surface again. The pipes-only re-solve being built in the Bellinge thread targets exactly this.
  - Each solve is also 5 times harder: 16 CG iterations against 3.3. The pipe and manhole rows, with their very different scales, slow Jacobi and AMG on the joint system. In the coupled profile, linear solves are 53 % of instructions: CG mat-vecs 26 % and AMG set-up 3 %.
- **The surface step itself.** Surface only, linear solves are 23 % of instructions. The rest of the Newton step (assembly, geometry) is about 45 %. `memcpy`, `memset` and `calloc` on full-size arrays come to 13 %, and the CSV writer to 7 %. No single item dominates. On plane_h5, a surface step costs 19 ms, or 1.7 µs per cell. An OpenSWMM internal step costs 0.55 ms for the whole coupled model.
- **Threads hurt.** At every size `--threads 4` is slower than `--threads 1` (plane_h5: 50.9 s against 37.9 s coupled, 26.9 s against 17.3 s surface only). The solve spawns scoped threads for each solve's groups, and on these models the groups are small (surface only) or one (coupled). OpenSWMM gains 1.4 to 1.9 times from 4 threads.
- **The step is capped.** Inundate's 2D advection is explicit, and the step refuses an advective Courant number above 1 (spec 4.4). `--courant 2` stops at t = 620 s with "advective Courant number 1.980 exceeds 1". So Inundate takes about 10 times fewer steps than OpenSWMM's local time steps (993 against 10,021 on plane_h5), but each costs about 70 times more (38 ms against 0.55 ms).

## Can Inundate reach OpenSWMM's speed?

Not with the present method plus tuning alone. The following figures are estimates from the measurements above, not runs.

1. **Removing coupling's overhead** brings coupled runs at best to the surface-only time: plane_h5 37.9 s → about 17 s, 3 times OpenSWMM's one thread. This needs the pipes-only re-solve (being built in the Bellinge thread) and a preconditioner that treats the network rows apart from the surface (for example the network block by its direct `L D Lᵀ` and the surface by AMG). These models measure both.
2. **Engineering the implicit surface step** could plausibly give another 2 to 3 times: no full-size allocations per solve, cached matrix patterns, a tighter mat-vec, output only at output times, and threads only for large groups. Even then plane_h5 would sit at about 6 to 9 s: level with OpenSWMM on one thread, and 2 to 3 times behind it on four.
3. **Matching or beating OpenSWMM needs a different cost structure on the surface.** As built, Inundate pays implicit costs (Newton, then CG to a relative 10⁻¹³) for explicit-sized steps. There are two ways out:
   - **(a) Implicit advection**, so that steps can go well past Courant 1. This pays only if steps grow about 10 times, and long steps blur fronts on a wetting surface.
   - **(b) An explicit surface scheme like OpenSWMM's:** local-inertial or full shallow water, local time stepping, cells updated in parallel across cores, and the implicit 1D network solved once per surface sync step. At about 0.05 to 0.1 µs per cell update it is roughly 20 times cheaper per cell, and it parallelises. This is the proven route to OpenSWMM's speed. It is a method change (spec 4 and 5.2), so a design comes first. It must pass Benchmark1D2D's convergence-order tests.

## Accuracy, at a glance

This is not a verification. Peak manhole depths (m, rims at 2.0) for M1 to M5:

| model | OpenSWMM | Inundate |
| :--- | :--- | :--- |
| plane_h20 | 2.05, 2.00, 2.00, 0.55, 1.22 | 2.13, 2.07, 1.90, 1.15, 1.07 |
| plane_h10 | 2.11, 2.07, 2.06, 2.00, 1.83 | 2.13, 2.09, 2.08, 1.49, 1.41 |
| plane_h5 | 2.20, 2.07, 2.03, 1.92, 1.72 | 2.11, 2.08, 2.08, 1.15, 1.21 |

Both surcharge M1 to M3 to the rim. They differ at M4 and M5, which fill from water draining in off the street: OpenSWMM brings them to or near the rim, and Inundate 0.3 to 0.8 m lower. OpenSWMM's own peaks move with the mesh (M4 0.55 m at H = 20, 2.00 m at H = 10). These models are small enough to chase that difference quickly.

Later: the gap was mostly the converter's exchange law (`small1d2d-exchange-law.md`), then a 1D node-flux bug (`node-flux-lateral.md`). What remains at M3 to M5 is OpenSWMM capturing far less than its specified orifice (`openswmm-exchange-probe.md`).

`--local-inertial` ran plane_h10 in 4.7 s against 7.5 s (one thread), but it ended with 2 m³ stored against 59 m³. It needs checking before it is used for timing.

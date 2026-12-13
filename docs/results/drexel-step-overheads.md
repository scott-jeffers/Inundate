# Drexel after the direct solver: repeated work, and two ideas not adopted

Measured on main after PR 106 (`a857a26`), on a 4-core container. Instruction counts are from callgrind over the whole Drexel campus run (`crates/inundate-io/tests/swmm/drexel_campus.inp`, 30 h, 21,600 steps of 5 s).

## Repeated work removed (PR 107)

None of these changes any result. The final state of the Drexel run (every level as its 64-bit pattern, `--save-state` at 108,000 s) is identical to main's, and so is the state after 60 steps from the Bellinge rising-limb snapshot (`e6_t22200.state`).

| change | where it came from |
|---|---|
| A solve finds each volume's bottom once and hands it to each group's solve, which no longer finds it again. A manhole's bottom is the lowest of its parts. | `VolumeFn::bottom`, 2.8 % of the run inclusive |
| `inundate_linalg::solve` keeps its working arrays per thread (the diagonal, the coupled rows, the saved levels, the residual) instead of allocating five vectors per linear solve | 213,612 linear solves |
| `series_mean` sums over its cuts without collecting them into a vector | each hydrograph, every step |

Drexel: 48.94 G → 47.43 G instructions (−3.1 %).

Beds that the step passes to `solve_with_beds` are only a lower bound on each volume's bottom (the solve's volumes can differ from the network's), so they are not used for the datum. A first version used them, and Drexel stopped at 42,905 s with an unconverged solve.

## Second round (PR 108), also bit-identical

| change | where it came from |
|---|---|
| An isolated volume's level (`solve_scalar`) is found by Newton steps from the upper end of its bracket, each kept strictly inside the bracket and followed by a test of the neighbouring level, with bisection as the fallback. The answer is unchanged: the lowest representable level whose volume reaches the target, which is what bisection to adjacent levels returned (about 55 volume evaluations). | Drexel's dry manholes with inflow, Exton's unconnected cells |
| Each Newton step's diagonal, right-hand side and correction are refilled in place, not allocated | every plain and inner Newton step |
| `circle_half_area(d)`: a circle's area at half depth without its `asin`, equal bit for bit to `circle_area(d, d/2)` (test `circle_half_area_is_bit_identical`, 25,000 diameters) | conduit volumes above half full |

Drexel: 47.43 G → 46.68 G instructions (−1.6 %). Exton, 30 s from `carry4800.state`: 24.50 G → 24.35 G (−0.6 %). The checks are the same as above: the Drexel final state, three Bellinge snapshots after 60 steps (dry, rising and peak), and an Exton 300 s window (`--final-state`) are each identical to main's.

## Not adopted

**A persistent thread pool.** Each solve starts its threads afresh (`std::thread::scope`). Using a `rayon` pool kept for the run, Bellinge E3 ran in 213 s against 224 s, and system time fell from 34 s to 19 s. The peak snapshot showed no change (1.17 s against 1.22 s for 200 steps, within noise). Four threads used only 1.24 cores on E3 (264 s user over 213 s wall). The threads are not where E3's time goes, and the pool would add the engine's first outside dependency. Not adopted. The code is in this thread's history if a model with many parallel groups needs it.

**Allowing the plain-Newton phase one rise.** The phase stops as soon as its largest residual ratio fails to fall (spec 5.2.1, step 2a). On Drexel, 8,689 of 41,557 plain phases stopped after one step, and the nested iteration then ran. In 87 % of them no volume had been stopped at its bed or carried below it. Allowing one rise, nearly all converge in 5 or 6 steps: linear solves fall from 213,612 to 204,663 (−4.2 %), and depths move by at most 0.9 µm. But instructions fell only 0.3 % (48.94 → 48.81 G), because the extra plain steps cost about what the nested ones did. On the Bellinge snapshots, linear solves fell 0.2 % (dry), 0.3 % (rising) and 2.8 % (peak). Two rises gained nothing more. Not adopted, since it changes results for almost no speed.

## Where Drexel's time goes now

At 47.4 G instructions:

- Evaluating the volume functions (`vpq`, `volume`, `p_slope`, `q_slope`) is about 30 %. Most of that is `asin` in the circle's flow area (12 %), one per pipe half and per Newton step.
- The direct factorization (`solve_in`) is 5.5 %.
- The node fluxes (`node_flux_and_entrances`) are 7.5 %.

Each step takes about 9.9 linear solves: about 4 plain-Newton steps per group, from levels 5 s old, plus the nested iteration wherever the plain phase stops. EPA SWMM 5.2.4 takes 1.31 s on this model (`drexel-circle-geometry.md`), and Inundate 4.4 to 4.9 s (three runs alternating with main, which took 4.5 to 4.7 s; wall time here varies by about 10 %, so the instruction count is the measure). Closing that gap needs fewer Newton steps per time step, or cheaper geometry. The geometry would cost round-off changes, and so would a cheaper `asin`.

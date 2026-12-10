# A conduit's Courant number uses its advective speed (spec 4.4)

**The conduit time-step limit now uses the speed that the conduit's advection actually transports: the flow over the larger of its area and its area at critical depth. Before, it used the flow over its area. On the Bellinge network, the rising limb takes 35 steps where it took 90, and the run is 1.9x less solver work. Depths stay within 4.2 mm of a run with a quarter of the Courant number (99th percentile; 2.1 mm before).** Of the 16 Benchmark1D2D cases, only B-EXTRAN-001 changes, by 3e-5 relative in its one numeric figure, and the gate passes 13/13 as on main.

- **Inundate:** branch `courant-speed`, on PR 61 (`271e1ce`, results identical to `main` at `0adb724`). Release build, default settings.
- **Fast loop:** `scripts/fastloop/`, Bellinge event of 2021-07-31 (DTU data, CC BY 4.0), snapshots at 10,800 s (dry), 22,200 s (rising) and 23,400 s (peak). References from `main` at `0adb724`. Best of 3 for timing.
- **Benchmark1D2D:** `b628764`, through `scripts/score_benchmark1d2d.sh` with `SKIP_SLOW=1`.

## What set the step

Taken at each snapshot, with Courant number 0.9 and the time-`n` state, these were the five tightest conduit limits in the rising limb:

| Limit, s | Length, m | `Q/A`, m/s | Mean depth, m |
| ---: | ---: | ---: | ---: |
| 0.61 | 4.45 | 6.6 | 0.002 |
| 0.67 | 3.61 | 4.8 | 0.039 |
| 0.68 | 3.65 | 4.8 | 0.039 |
| 0.76 | 30.6 | 36.2 | 0.001 |
| 0.81 | 2.51 | 2.8 | 0.133 |

Only 5 of the network's 1,022 conduit segments had a limit under 1 s, and 21 had one under 10 s. The first four carry shallow supercritical flow: a 3.6 m pipe 4 cm deep at 4.8 m/s has a Froude number near 9. The upwind advection (spec 4.3) never transports momentum at those speeds. A conduit's speed in the node fluxes is `Q / max(A, A_c)`, because a conduit passes its flow at no less than critical depth. Only the time-step control used `Q / A`.

## The change

- `stable_dt` and the Courant check in `step` use `Q / max(A(h̄), A_c(Q))` for a conduit. `stable_dt` computes the critical area only where `Q / A` alone would bind.
- EPA SWMM 5 compatibility mode (`--swmm5`) is unchanged. It keeps its own velocity, `Q / A`.

## Fast loop

| Case | Steps, main → new | Work (CG iterations), main / new | Speed-up (timing) | Depth p99 vs fine-step run, main → new | Depth p99 vs main |
| :--- | :--- | ---: | ---: | :--- | ---: |
| dry | 159 → 75 | 0.83x | 1.08x | 1.5 mm → 2.5 mm | 1.2 mm |
| rising | 90 → 35 | 1.88x | 2.05x | 2.1 mm → 4.2 mm | 2.5 mm |
| peak | 72 → 68 | 1.00x | 0.93x | 19.2 mm → 19.5 mm | 1.4 mm |

The fine-step run is main at Courant number 0.225 and steps of at most 0.5 s. Timing on this machine varies by up to about 30 % between runs of the same build (`docs/TESTING.md`), so the work column is the firm figure.

- **Dry weather:** half the steps but more work in total, because each longer step needs more Newton iterations. The time is about the same.
- **Peak:** unchanged. Short subcritical pipes set the step there, and this change does not touch them. That is the next target.

## Benchmark1D2D

`SKIP_SLOW=1`: 13/13 expected passes, known failures B-EXTRAN-001 and A1F-010, as on main. Every scorecard figure is unchanged except B-EXTRAN-001's, 5.22798 → 5.22783. The A1D cases and A12-010 take the same number of steps as on main.

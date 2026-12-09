# The dry-bed dam-break front: a fixed Courant number (spec 4.4)

**With Stelling–Duinmeijer faces and the case's fixed Courant number 0.5, A1F-010 is accurate: the volume front is 2.4 m behind on the finest grid against a 9.8 m limit. Its convergence verdict is inconclusive, so the gate does not yet count it as verified:** the scorer estimates an order of 0.79, and the 90 % interval of 0.72 to 0.86 includes the required 0.8. The lag in `stage2a-stelling-duinmeijer.md` (−52 m) came from the step size, not the scheme. At `u = 0` the advective limit does not bind, and the semi-implicit pressure lets the first steps be long. The case fixes the Courant number across its refinement study (`fixed_courant: 0.5`), which the new opt-in wave limit `--wave-courant C` provides: `Δt (|u| + √(g h)) / L ≤ C` on every wet face.

- **Inundate:** branch `sd-wetting-front`, at the commit that last changed this file. Release build, Courant 0.9, `θ = 1`.
- **Benchmark1D2D:** `f6151cf`, its own scorer, through `scripts/score_benchmark1d2d.sh`. It now passes `--wave-courant 0.5` to A1F-010's runs. `INUNDATE_FLAGS=--stelling-duinmeijer` selects S–D for every run.
- **Tests:** `crates/inundate-mesh/tests/courant.rs`. The limit is off by default. When set, it bounds still water at `C L / √(g h)` under both momentum models, and it adds `|u|` to the wave speed.

## A1F-010 volume-front error, m (gate: |error| ≤ 9.8 on the finest grid)

| Grid dx, m | Damped, C = 0.5 | S–D, no wave limit | S–D, C = 0.9 | S–D, C = 0.5 | S–D, C = 0.25 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 10 | −104.9 | −52 to −72 | −25.0 | −18.8 | −17.2 |
| 5 | −110.2 | | −13.7 | −10.9 | −9.9 |
| 2.5 | −112.9 | | −7.8 | −5.3 | −4.5 |
| 1.25 | −114.5 ❌ | ❌ | −4.1 ✅ | **−2.4 ✅** | −1.7 ✅ |

Under S–D at C = 0.5 the mass error is −9.0e-6 %. The scorer's judgement gives order 0.79 (90 % interval 0.72 to 0.86, verdict inconclusive), and its printed line gives 0.83 from a different fit. The finest pairs converge faster (error ratios 1.7, 2.1, 2.2), so a fifth grid would probably settle it, but the case defines four. The errors shrink by about half with each grid, and only a little with `C`, so what remains is mostly spatial error. The damped scheme does not converge (order 0.01) because it drops advection on the fast, shallow front. The reported (ungated) `front_position`, the tip where the depth first exceeds the case's threshold, is +32 m under S–D against +226 m damped.

Cost: the 1.25 m grid takes 536 steps instead of 228, and the 10 m grid 64 instead of 27.

## The gate

| Run | Expected passes | Known failures that now pass |
| :--- | :--- | :--- |
| Default (damped) | 12/12 ✅ | none |
| `INUNDATE_FLAGS=--stelling-duinmeijer` | 12/12 ✅ | A1F-040 (A1F-010 accurate, convergence inconclusive) |

Other results under the default scheme are unchanged: the limit is off unless set, and only A1F-010's runs set it. Both runs include EA Test 4 (A2C-EA4). It passes under S–D as well: 7,927 steps, expected-state error 7.4e-11 %.

## What follows

The cross terms remain open before S–D can be the default (spec 4.3). Once S–D is the default, A1F-040 leaves `KNOWN_FAILING`, and A1F-010 leaves it once its convergence is verified. Until then the gate keeps both listed, because it runs the default scheme.

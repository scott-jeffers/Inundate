# Pressure re-solves start Newton from the previous pass (spec 4.2)

**A pressure re-solve (spec 4.2) now starts its Newton iteration from the levels of the pass before it, not from time `n`. The system solved is unchanged. On the Bellinge fast-loop snapshots this cuts the linear solves by 17 to 20 % and the conjugate-gradient iterations by 16 to 21 %, and results move by at most 7e-11 m of depth.**

- **Inundate:** branch `resolve-guess`, on PR 62 (`courant-speed`). Release build, default settings.
- **Fast loop:** `scripts/fastloop/`, Bellinge event of 2021-07-31 (DTU data, CC BY 4.0); see `docs/results/conduit-courant-speed.md` for the cases.
- **Benchmark1D2D:** `b628764`, `SKIP_SLOW=1`.

## The change

A step whose conduit pressure areas move with the new levels is solved again, up to 8 times. Each re-solve builds its system from time `n` and, until now, also started Newton from the time-`n` levels. It now starts Newton from the previous pass's levels, in every volume that pass left holding water. An empty volume keeps its time-`n` level, because an isolated empty volume keeps its starting level as its solution (spec 5.2, step 4).

## Solver work, same steps (`inundate bench` work line)

| Case | Water-level solves | Linear solves, before → after | CG iterations, before → after |
| :--- | ---: | :--- | :--- |
| dry (300 s) | 300 | 2,982 → 2,466 (−17 %) | 23,077 → 19,348 (−16 %) |
| rising (60 s) | 140 | 1,940 → 1,544 (−20 %) | 18,692 → 14,682 (−21 %) |
| peak (60 s) | 272 | 4,627 → 3,773 (−18 %) | 38,536 → 30,719 (−20 %) |

Together with PR 62, against main at `0adb724`, the loop reads 0.99x, 2.39x and 1.26x less CG work on the dry, rising and peak cases.

## Results

- **Fast loop:** the final depths differ from PR 62's by at most 7.1e-11 m. The 99th percentile is 1.5e-12 m or less.
- **Benchmark1D2D:** 13/13 expected passes, known failures B-EXTRAN-001 and A1F-010. Figures move only at solver tolerance:
  - A12-011 changes by 3e-12 m in its level metric.
  - A12-012's `surface_empty` goes from 3.741e-4 to 3.588e-4 m³ (expected 0, passes).
  - The mass imbalances move by about 1e-11 m³.
  - B-EXTRAN-001 changes by 2e-11.

## Follow-up: pass B starts from pass A

A step with free structures between volumes solves twice in each pass: pass A, then pass B with the transfers fixed (spec 6.1). On Bellinge every step makes one pressure re-solve, so each step does 2 passes of 2 solves. Pass B, and any one-way re-solve, now starts Newton from the solve before it in the same pass. That solve is closer to the answer than the previous pressure pass.

| Case | Linear solves, before → after | CG iterations, before → after |
| :--- | :--- | :--- |
| dry (300 s) | 2,466 → 1,912 (−22 %) | 19,348 → 15,158 (−22 %) |
| rising (60 s) | 1,544 → 1,332 (−14 %) | 14,682 → 12,161 (−17 %) |
| peak (60 s) | 3,773 → 4,126 (+9 %) | 30,719 → 30,760 (0 %) |

At the peak the outer iterations rise from 936 to 1,060. None of the warm starts hit their 20-step limit, and capping them at 8 or 12 steps changed nothing.

Results move within solver tolerance: at most 7.0e-11 m of depth on the snapshots. Benchmark1D2D (`SKIP_SLOW=1`) passes 13/13. Its figures move at solver tolerance: mass imbalances by up to 4e-10 m³, A12-011's level metric by 1.4e-10 m, and A12-012's `surface_empty` from 3.588e-4 to 3.961e-4 m³ (expected 0, passes).

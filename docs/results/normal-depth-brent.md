# Normal depth by Brent's method

Recorded 2026-12-14 on an idle 4-CPU container, branch `normal-depth-brent` against main
`3ac29ce` (the timing base; later merges touch only shaped sections and culvert ratings).

## Finding

On `dated_series` (8.9x EPA SWMM's time), 17 % of instructions were outfall normal depths
(`Model::update_outfalls` → `normal_depth`): a bisection to `1e-13` of the full depth, about
45 Manning-flow evaluations per call, once per outfall per step. Critical depth moved from
bisection to Brent's method for the same reason (`docs/results/step-overhead.md`).

## Change

`normal_depth` solves `ln Q_Manning(h) = ln q` in `u = ln h` by the same `brent_root` as
`critical_depth`, to `5e-14` of the depth itself, on `[1e-12 d, top of the rising range]`.
In these variables the function is close to linear near the invert (`Q ~ h^(5/3)` to
`h^(8/3)`). A flow too small to lift the depth above `1e-12 d` returns that depth (bisection
went on towards zero). Nothing else changes; the spec asks for exact normal depth and names
no method.

Test `normal_depth_agrees_with_bisection`: 3000 random circles, trapezoids and parabolic
sections, `n` 0.01 to 0.05, slopes 1e-4 to 0.1, flows 1e-7 to 30 m³/s: within `1e-13 d` of a
bisection to `1e-14 d`.

## Checks

- All 37 decks in `crates/inundate-io/tests/swmm` and Drexel_Campus: byte-identical CSV
  (the change is below printed precision).
- Coupled plane models (1 thread): levels differ by at most 1e-12 m (h20, h10 implicit),
  4.3e-11 m (h20 explicit), 3e-12 m (h10 explicit); largest difference in any column 2.1e-8
  (a cell speed). Same solves, outer and linear iteration counts; CG iterations within 5 of
  ~30,000.
- `cargo test --release --workspace`, clippy `-D warnings`, `fmt --check`: clean.

## Cost

| deck | main instr | branch instr | main (s) | branch (s) | branch/main |
|---|---|---|---|---|---|
| dated_series | 518.5 M | 432.7 M | 0.065 | 0.049 | 0.75 |
| culverts | 2513 M | 2327 M | 0.195 | 0.202 | 1.03 (noise) |
| drexel_campus | 9656 M | 9329 M | 0.878 | 0.850 | 0.97 |

Wall times best of 7, alternating.

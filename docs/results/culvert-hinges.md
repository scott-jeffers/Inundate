# Culvert inlet control: build the rating hinges once

Recorded 2026-12-14 on an idle 4-CPU container, branch `culvert-hinges` against main
`3ac29ce` (the timing base; `e33054d` changes only shaped sections, which these decks lack).

## Finding

A sweep of `inundate run` against EPA SWMM 5.2.4 over the small decks in
`crates/inundate-io/tests/swmm` left `culverts` (9x SWMM's time) and `roadways` (8x) as the
largest gaps not explained by conduit splitting (`barrels` is 9.5x only because its 20,000 ft
conduits become 170 segments; with `--max-segment none` it runs in 0.025 s against SWMM's
0.018 s).

Callgrind on `culverts` (no-inline build): 66 % of instructions in
`InletControl::hinges` → `Hinges::new`. Each step under inlet control (spec 6.1) turned the
culvert's rating `Q_ic(d)` (about 1,800 geometric table points from 1e-5 to 1000 full depths)
into hinges of `Δt · Q_ic(η − inlet)`, a fresh build of seven arrays each step, because `Δt`
scales every slope.

## Change

`Hinges` gains a scale factor: `Hinges::scaled(c)` shares the tables and multiplies every
value and slope (`V`, `V'`, `P`, `Q`, `P'`, `Q'`) by `c`. `InletControl` builds its unit-scale
hinges once, on first use, and each step takes `unit.scaled(Δt)`. The function is the same;
only round-off differs (`c (v_k + s_k (η − z_k))` against `v'_k + (c s_k)(η − z_k)`). Depth
pumps' small tables are unchanged.

Tests: a new property test checks that scaled hinges equal hinges built from scaled slopes to
1e-12 for every quantity, and the volume-function property tests now draw scaled hinges too.

## Checks

- Byte-identical output on 36 of the 37 decks in `crates/inundate-io/tests/swmm`
  (`culverts` included), on plane_h20/h10 (implicit and `--explicit-surface`), plane_h5
  (explicit) and Drexel_Campus.
- `roadways`: largest difference 1.0e-9 absolute (relative 1.2e-12) in the CSV, the same
  solver work (4,606 solves, 42,477 linear solves).
- `cargo test --release --workspace`, clippy `-D warnings`, `fmt --check`: clean.

## Cost

| deck | main instr | branch instr | main (s) | branch (s) | branch/main | EPA SWMM (s) |
|---|---|---|---|---|---|---|
| culverts | 2.510 G | 0.754 G | 0.214 | 0.071 | 0.33 | 0.023 |
| roadways | 3.351 G | 1.057 G | 0.261 | 0.091 | 0.35 | 0.035 |

Wall times best of 7, main and branch alternating; EPA SWMM from the same session's sweep.

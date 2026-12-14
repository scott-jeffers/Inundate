# Normal depth on shaped sections: keep the section-factor peak

Recorded 2026-12-14 on an idle 4-CPU container, branch `shape-normal-depth` against main
`3ac29ce`.

## Finding

A sweep of `inundate run` against EPA SWMM 5.2.4 (swmm-toolkit 0.17.0) over the small decks
in `crates/inundate-io/tests/swmm` found two outliers, both with shaped sections:
`shapes_steady` (38x SWMM's time) and `transects` (38x). Callgrind on `shapes_steady`: 76 %
of 44.6 G instructions in `pow` and `hypot`, under `Shape::perimeter` (11.7 M calls in 513
steps).

`normal_depth` (EPA SWMM end classes in `swmm5.rs`, outfall depths) bisects the Manning flow
over the range where it rises. For a shaped section, `rising_limit` found the top of that
range by scanning 2000 depths for the greatest section factor `A R^(2/3)`, **on every call**.
The scan depends only on the shape.

## Change

The scan moves unchanged to `Shape::section_factor_peak`, which runs it once and keeps the
result in the shape (`OnceLock`, ignored by `PartialEq`). Same arithmetic in the same order,
so results are bit-identical.

## Checks

- Byte-identical output on all 37 decks in `crates/inundate-io/tests/swmm` (`inundate run`
  CSV), on plane_h20/h10 (implicit and `--explicit-surface`), plane_h5 (explicit) and
  Drexel_Campus.
- `cargo test --release --workspace`, clippy `-D warnings`, `fmt --check`: clean.

## Timing

`inundate run`, best of 5, main and branch alternating; EPA SWMM best of 5 in the same session.

| deck | main (s) | branch (s) | branch/main | EPA SWMM (s) |
|---|---|---|---|---|
| shapes_steady | 3.486 | 0.163 | 0.047 | 0.094 |
| transects | 1.482 | 0.172 | 0.116 | 0.039 |

Decks without shaped sections are unchanged (identical output; the scan never ran there).

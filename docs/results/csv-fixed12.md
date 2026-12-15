# Coupled CSV writer: exact `{:.12}` without the formatting machinery

Recorded 2026-12-15 on an idle 4-CPU container, branch `csv-writer` against main `3ec97f9`.

## Finding

On plane_h10 with `--explicit-surface` (1 thread), writing the results CSV was 16 % of the
run's instructions (`CoupledModel::labelled_rows`, 1.75 G of 6.1 G in a no-inline build),
and 1.68 G of that was `<f64 as Display>::fmt` for `{:.12}`: the standard library's exact
mode (Grisu, with a Dragon4 bignum fallback) for three numbers on every cell row.

## Change

`fixed::push_fixed12` appends the text of `format!("{x:.12}")` bit for bit. A finite
`x = m 2^e` with `|x| < 2^53` (`e ≤ 0`) is printed from `round(m 10^12 / 2^-e)`, computed
exactly in `u128` (`m < 2^53`, `10^12 < 2^40`) with ties to even and the sign kept, as the
standard library does; other values (infinities, NaN, `|x| ≥ 2^53`) go to the standard
library. The cell, node and link rows of `labelled_rows` use it and push their fixed text
directly. The strip, surface-only and `.inp` writers are unchanged (few rows).

Test `fixed::tests::matches_std_formatting`: equal to `{:.12}` on special values, subnormals,
the fast path's edges, 60,000 exact ties of both signs, and 1.6 M random values (random bit
patterns, values from 1e-15 to 1e16, and values within an ulp of a rounding boundary).
A 1 M-iteration run (8 M values) also passed before the count was cut for test time.

## Checks

- Byte-identical CSV on plane_h20/h10 (implicit and explicit, 1 thread), plane_h5 (explicit),
  plane_h10 explicit at 4 threads (rows formatted across threads), Drexel_Campus and all 37
  decks in `crates/inundate-io/tests/swmm`.
- `cargo test --release --workspace`, clippy `-D warnings`, `fmt --check`: clean.

## Cost

plane_h10 explicit, 1 thread: 5.907 G → 5.342 G instructions (−9.6 %).

| model (explicit, 1 thread) | main (s) | branch (s) | branch/main |
|---|---|---|---|
| plane_h20 | 0.133 | 0.117 | 0.88 |
| plane_h10 | 0.713 | 0.638 | 0.89 |
| plane_h5 | 3.318 | 3.013 | 0.91 |

Best of 5 (h5: best of 3), main and branch alternating.

# Rattle spike: the explicit-outflow limiter

Findings: `docs/results/rattle-limiter-spike.md`. Not part of the build or CI.

- `rattle/`: the limiter in Rattle (`src/lib.rt`), its specs (`specs/`), loop invariants and proofs (`proofs/`), and a timing driver (`bench/`).
  Needs a Rattle checkout with a bootstrapped compiler (`rattle/bootstrap.sh`, hours) and Bazel 9.3.1;
  set the `local_path_override` path in `MODULE.bazel` to it. `bazel run //:limiter.dev` shows open goals;
  `bazel build //:limiter` gives the verdict; `bazel build //bench:bench` builds the driver at O3.
- `rust/`: the same three functions in Rust, in place and in the Rattle code's shape, a check of the
  "sends away no more than it holds" property on real data, and timing (`cargo run --release -- DUMP.bin 200`).
- `dump-limiter.patch`: a throwaway, environment-gated dump of every limiter call in `step.rs`
  (`INUNDATE_DUMP_LIMITER=FILE inundate run ...`); `dump_to_bin.py` turns its text into the binary both drivers read.
- `limiter_round.py`: random search for the rounding excess.

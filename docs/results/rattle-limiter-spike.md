# Rattle on the explicit-outflow limiter (spike, 2026-12-21)

Rattle (<https://github.com/anthropics/rattle>, Apache-2.0, research preview, read at commit `3237c1496`) is a Rust-like language whose functions carry `requires`/`ensures` contracts that are proved, over the compiled program's own semantics, in the AnTT proof assistant. This spike asked whether it could verify one small, critical Inundate kernel, what that costs, what floating point allows, and how fast the result runs. It does not touch the solver. Code: `spikes/rattle-limiter/`.

## The kernel

The first pass of the explicit-outflow limiter (spec 4.2; `step.rs`, `solve_links`): sum each volume's explicit outflow, take a factor `avail / out` where a volume would send away more than it has (else 1), and scale each link's explicit flux by the factor of the volume it leaves. The later Jacobi pass (inflow counted as available) is not ported. The same three functions were written in Rust (`spikes/rattle-limiter/rust/`) for timing and for checks on real data.

Real inputs: a throwaway, environment-gated dump in `step.rs` (`spikes/rattle-limiter/dump-limiter.patch`, not for merge) recorded every limiter call in a Drexel_Campus `run` (main at `d76fa94`): 4,297 calls, 114 volumes, 228 links each; 830 calls limit at least one volume.

## What was proved

Every contract below is proved by `bazel build //:limiter` (Rattle's verdict), with no axioms of our own and no unproved goals:

| Function | Requires | Ensures |
| --- | --- | --- |
| `outflows` | `from`, `to` as long as `e`; no flux is NaN | one entry per volume; every entry ≥ +0 and not NaN (may be +∞) |
| `factors` | lengths match; `avail` and `out` ≥ 0 | one factor per volume; each finite, in [0, 1] |
| `scale` | factor per volume, each in [0, 1]; each flux finite with \|x\| ≤ 2¹⁰²⁰ | each scaled flux keeps its sign and is no larger in size than the original |

Index bounds, integer overflow and the absence of NaN at every f64 operation are proof goals too, and are discharged. Two wrong bodies were refused: `o / a` in place of `a / o` and a factor of 1.5 in place of 1.

Effort: 105 lines of Rattle code took 60 lines of specification, 26 of loop invariants and 541 of proof. Over half of the proof (261 lines, `Floats.antt` and `Products.antt`) is float lemmas built on Rattle's IEEE model, which has few ready-made ones for this: the sign of a rounded sum, a quotient in [0, 1], a product by a unit factor that shrinks. Writing them took a few hours of interactive work by an AI agent: `bazel run //:limiter.dev` shows the open goals in about 6 s per edit.

## What could not be proved, and why

- **"A volume never sends away more than it holds" is false in f64.** After scaling, the limited outflows of a volume, summed in f64, can exceed `avail` by rounding. On the Drexel dump this happens at 26 volume-steps, worst 1.7 × 10⁻¹⁶ of `avail`; in a random search (`spikes/rattle-limiter/limiter_round.py`) at 29,535 of 200,000 limited cases, worst 4.6 × 10⁻¹⁶. The property holds in real arithmetic only. A true f64 statement needs an error bound (sum ≤ avail · (1 + n u)); that was not attempted. The excess is a few ulps of a volume, far below anything the solver resolves, so it is not a defect of the engine. It was found by trying to state the property as a contract on the f64 code and then testing it; a proof of the method over ℚ and ℝ, as `proofs/` does in Lean, cannot see it.
- **An infinite flux times a zero factor is NaN.** Rattle will not prove `scale` without a bound on the flux, so the contract requires finite fluxes (|x| ≤ 2¹⁰²⁰). The Rust engine never checks this; it relies on fluxes being finite.

## Speed

Same algorithm and data, best and median of 7 runs alternating, 200 passes over the 4,297 calls, on the 4-core cloud container (loaded only by these runs; run-to-run noise was ±15 %):

| Build | Best (ns/call) | Median (ns/call) |
| --- | ---: | ---: |
| Rattle, O3 (limiter proved, driver unproved) | 1,606 | 1,912 |
| Rust, same shape as the Rattle code (new `Vec`s, `while` loops) | 2,053 | 2,398 |
| Rust, in place (as in `step.rs`) | 1,497 | 1,569 |

All three give the same checksum bit for bit. Rattle's code is in the same range as Rust's; the differences are within this machine's noise. The limiter is about 7 ms of Drexel's 1.27 s run, so its speed does not matter either way.

## Cost of the tool

- No prebuilt compiler. `bootstrap.sh` builds it from source: about 5 h on this 4-core, 15 GB container (stage 1 alone 4 h, limited to 3 jobs by memory). The clone is about 1 GB, and it needs Bazel 9.3.1.
- The first proved build re-checks Rattle's own library theorems: 22 min. After that, a proved build of the limiter takes 16 s.
- **It cannot sit inside Inundate.** A Rattle library called from Rust has to be built with `proved = False`: a foreign caller is outside the proof, so the contracts become assumptions. The verified limiter could only be used verified by a whole program written in Rattle.

## Recommendation

Do not adopt Rattle for the engine now. The proofs work, and on real f64 code they find things a real-number proof cannot (the rounding excess above), but the kernel cannot be linked into the Rust engine with its proof intact, the toolchain is a research preview with no binary releases, and proof effort is about five lines of proof per line of code even for a 100-line kernel. Keep the Lean proofs of the method in `proofs/`. Worth doing from this spike: record in the spec that the limiter's bound holds to rounding, and that it relies on finite fluxes; revisit Rattle if it gains a way to keep a proof across a Rust call.

# Timing baseline on the small models (2026-12-15)

**On commit `71f8bf4` (main after PR 158), Inundate's explicit surface (`couple --explicit-surface`) runs the three small 1D/2D models in 0.81 to 0.88 times OpenSWMM 6's time on one thread, and 0.95 to 1.06 times on four. The implicit surface takes 3.6 to 6.9 times OpenSWMM's time on one thread, and gains nothing from more threads. On the Drexel_Campus pipes-and-runoff model, `inundate run` takes 0.75 times EPA SWMM 5.2.4's time.**

Other threads are changing the surface code and the manhole inlet law at the same time, so these numbers hold for `71f8bf4` only.

## How it was run

- **Machine:** a 4-CPU cloud container (Intel Xeon @ 2.10 GHz, 15 GB), freshly started, with nothing else running (load average 0.00 before the runs). Each run ran alone, one after the other, because OpenSWMM's OpenMP threads spin-wait and slow down badly when another job holds a core (`openswmm-timing.md`).
- **Builds:** Inundate `cargo build --release` with rustc 1.97.1. OpenSWMM `openswmm==6.0.0a4.dev3` and EPA SWMM 5.2.4 (`swmm-toolkit` 0.17.0) from pip, Python 3.13.
- **Small models:** `python3 scripts/small1d2d/bench.py crates/inundate-io/tests/decks/small1d2d WORK --inundate target/release/inundate --repeat 3 --quick --explicit`. Wall time is the best of 3. OpenSWMM is timed inside its Python child, so Python start-up is not counted. Inundate is timed around the whole process, CSV output included.
- **Drexel:** `crates/inundate-io/tests/swmm/drexel_campus.inp` (30 h). EPA SWMM 5.2.4 `solver.swmm_run` timed inside the Python child; `inundate run DECK --out i.csv` timed around the process. Best of 3, the two engines alternating.

## Small 1D/2D models (plane_h20, h10, h5)

| model | triangles / cells | threads | OpenSWMM s | Inundate implicit s | ratio | Inundate explicit s | ratio |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| plane_h20 | 735 / 722 | 1 | 0.16 | 0.59 | 3.63x | 0.14 | 0.88x |
| plane_h20 | 735 / 722 | 4 | 0.14 | 0.68 | 4.93x | 0.13 | 0.96x |
| plane_h10 | 2,885 / 3,042 | 1 | 0.70 | 4.15 | 5.95x | 0.59 | 0.85x |
| plane_h10 | 2,885 / 3,042 | 4 | 0.42 | 4.45 | 10.61x | 0.40 | 0.95x |
| plane_h5 | 11,340 / 11,250 | 1 | 4.38 | 30.04 | 6.86x | 3.56 | 0.81x |
| plane_h5 | 11,340 / 11,250 | 4 | 2.03 | 30.97 | 15.28x | 2.14 | 1.06x |

Steps: OpenSWMM 2,214 / 4,585 / 10,021; Inundate implicit 398 / 569 / 1,077; Inundate explicit 459 / 632 / 1,147 coupled steps (h20 / h10 / h5).

## Drexel_Campus, pipes and runoff

| engine | runs (s) | best s | ratio |
| :--- | :--- | ---: | ---: |
| EPA SWMM 5.2.4 | 1.562, 1.447, 1.466 | 1.45 | 1.00x |
| Inundate `run` | 1.168, 1.092, 1.084 | 1.08 | 0.75x |

Inundate: 108,000 s in 4,038 steps, 17,966 linear solves, total mass error 5.0e-9 m³.

## Reading the numbers

- Wall times on this kind of VM vary by up to about 15 % between sessions (`explicit-surface.md`), so ratios near 1 (the explicit surface at 4 threads) are a tie, not a win or a loss. Earlier notes quoted Drexel at 0.84 s against SWMM's 1.3 s from a different session; this session was slower for both engines (SWMM 1.45 s), and the ratio is what carries over.
- The implicit surface is slower with 4 threads than with 1 on every model; its time is in the single coupled network-plus-surface group (`small1d2d.md`, `small1d2d-threads.md`).
- No accuracy was checked here: the runs only time the engines. Accuracy is scored by the CI gate.

# OpenSWMM 6's speed: the Exton_2D comparison was wrong (2026-12-14)

**OpenSWMM 6 runs the first 2 hours of Exton_2D in 11 to 14 s on the 4-CPU cloud container when it runs alone. The 553.6 s used in earlier notes was measured with Inundate running on the same machine: the deck asks for 4 OpenMP threads, and they slow down badly when any core is busy. Inundate takes 280 to 283 s for the same 2 hours, so it is 20 to 25 times slower than OpenSWMM, not twice as fast.** Scott's PC agrees: OpenSWMM ran the same storm there in 7 s (2,943 steps, CPU only) and Inundate in 238 s.

## Runs

- **OpenSWMM:** `openswmm==6.0.0a4.dev3` from pip, `openswmm.engine.run(inp, rpt, out)`, the deck's own `THREADS 4`, CPU 2D marcher. Two runs: 14.096 s and 14.106 s wall.
- **Model:** `examples/Exton_2D/Exton_2D.inp` from scott-jeffers/saturday-swmm, `END_TIME` set to 13:00 (2 hours from 11:00). The full 3.5 hours take 39.6 s.
- **A second container, idle** (another thread's runs): `engine.run` 11.1 s wall and 40.8 s CPU; OpenSWMM's Python `Solver.steps()` loop 11.5 s wall and 41.7 s CPU, in 2,935 steps, the step count of the earlier run. So stepping from Python costs almost nothing. `6.0.0a4.dev1` took 4.4 s.
- **The cause:** the same `Solver.steps()` run with one other core kept busy (a shell loop) had not finished after 180 s. The earlier run, 553.6 s wall and 1,635 s CPU (`exton2d-short-run.md`), had Inundate running alongside. OpenSWMM must be timed alone, or with `THREADS` no more than the free cores.
- **Inundate:** 279.5 to 283.4 s, run alone (`steep-entrance.md`).

## Bellinge 1D/2D

The OpenSWMM times in `bellinge-1d2d.md` hold roughly. That deck has no `THREADS` line. Alone on an idle container it took 269.3 s wall and 268.6 s CPU (3,322 steps). The 357 s ran alongside other jobs, and 266 s used `THREADS 3` with one core busy. Stack samples of that run (gdb) are almost all in OpenSWMM's explicit finite-volume 1D solver (`openswmm::fv::ExplicitFvSolver`: face fluxes, friction, active lists), not its 2D surface. Its pipes-only run with the same `FV` routing takes 393 s, against 8.6 s for EPA SWMM 5.2.4's `DYNWAVE` on the converted deck.

## What changed

The README and the notes that quoted 553.6 s (`exton2d-short-run.md`, `time-n-volumes.md`, `separate-groups.md`, `serial-share.md`) now carry this correction. Their own Inundate-to-Inundate comparisons are unaffected.

# OpenSWMM 6's speed: the Exton_2D comparison was wrong (2026-12-14)

**OpenSWMM 6 runs the first 2 hours of Exton_2D in 14.1 s on the 4-CPU cloud container, through its own runner `openswmm.engine.run`. The 553.6 s used in earlier notes came from a run driven step by step from Python. Inundate takes 280 to 283 s for the same 2 hours, so it is about 20 times slower than OpenSWMM, not twice as fast.** Scott's PC agrees: OpenSWMM ran the same storm there in 7 s (2,943 steps, CPU only) and Inundate in 238 s.

## Runs

- **OpenSWMM:** `openswmm==6.0.0a4.dev3` from pip, `openswmm.engine.run(inp, rpt, out)`, the deck's own `THREADS 4`, CPU 2D marcher. Two runs: 14.096 s and 14.106 s wall.
- **Model:** `examples/Exton_2D/Exton_2D.inp` from scott-jeffers/saturday-swmm, `END_TIME` set to 13:00 (2 hours from 11:00). The full 3.5 hours take 39.6 s.
- **Earlier figure:** 553.6 s wall and 1,635 s CPU (`exton2d-short-run.md`), from OpenSWMM's Python `Solver.steps()` loop. Which part of that path costs the time was not traced; it is not how OpenSWMM is normally run.
- **Inundate:** 279.5 to 283.4 s, run alone (`steep-entrance.md`).

## Bellinge 1D/2D

The OpenSWMM times in `bellinge-1d2d.md` (357 s on 1 thread, 266 s with `THREADS 3`) were already made with `openswmm.engine.run`, so they stand. Stack samples of that run (gdb) are almost all in OpenSWMM's explicit finite-volume 1D solver (`openswmm::fv::ExplicitFvSolver`: face fluxes, friction, active lists), not its 2D surface. Its pipes-only run with the same `FV` routing takes 393 s, against 8.6 s for EPA SWMM 5.2.4's `DYNWAVE` on the converted deck.

## What changed

The README and the notes that quoted 553.6 s (`exton2d-short-run.md`, `time-n-volumes.md`, `separate-groups.md`, `serial-share.md`) now carry this correction. Their own Inundate-to-Inundate comparisons are unaffected.

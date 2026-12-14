# Start-of-step volumes, computed once per step

> **Correction (2026-12-14).** The OpenSWMM time here, 553.6 s, was measured while Inundate ran on the same 4-CPU machine. OpenSWMM's 4 OpenMP threads (the deck's `THREADS 4`) slow down badly when any core is busy. Run alone, it takes 11 to 14 s for the same 2 hours. Inundate is about 20 times slower, not 2 times faster. See `openswmm-timing.md`.

## What changed

A step solves the water-level system several times: the first solve, then re-solves for pressure, regime, culvert and pass-B changes (32,954 solves in the 3,296 steps of the 2-hour Exton_2D storm). Each solve, and the limiter and mass terms around it, evaluated every volume's start-of-step water `V_i(η_i^n)` again from its level, over every volume, dry ones included. That water does not change within a step.

`TimeN` now holds `volume`, each volume's water at time n, filled once at the start of `step_once`, and every later use reads it: the face cross-sections, the step's starting total, the explicit limiter's available water, the right-hand side `b`, and pass B's available water. `solve_links` takes it as an argument.

The values are the same numbers from the same function on the same level, so results are unchanged bit for bit. The method is unchanged, so the spec is unchanged.

## Checks

- The 80-step final states from the t = 4,200 s snapshot, at 1 and 4 threads, and the results file, are byte-identical to main's.
- The full 2-hour results file is byte-identical to main's (`run2h-grp.csv`, unchanged since PR 90), with the same mass error, 4.553 × 10⁻⁵ m³, and the same solve counts.
- The verification gate gives the same value for every criterion as main: 13/13 expected passes, known failures B-EXTRAN-001 and A1F-010 as before.
- Workspace tests, clippy and fmt pass.

## Timing

| run (4 threads) | main after PR 92 | this change |
|---|---|---|
| 80 steps from the snapshot, two alternating runs each | 10.19 s, 10.88 s | 7.27 s, 6.67 s |
| full 2-hour Exton_2D storm, wall | 510.8 s | 403.5 s |

Wall time on this machine varies by up to 25 % between runs. For scale only, OpenSWMM 6 took 553.6 s on 4 threads for the same storm on this machine (`docs/results/exton2d-short-run.md`); this is one run each, not a benchmark.

## What is serial next

From the timers in `serial-share.md`, still on one thread: building the rest of the water-level system (edges, anchors, added outflow terms, culvert hinges) over every link, and the time-n face loop in `step_once` (about 0.7 s of 8.4 s over 80 steps).

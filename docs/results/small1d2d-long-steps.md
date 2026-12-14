# Longer steps for the implicit surface: no faster, much less accurate (2026-12-14)

**Question.** Inundate's surface is solved implicitly, but its explicit advection caps the step at an advective Courant number of 1 (spec 4.4). Would lifting the cap let the implicit solver take the long steps that pay for it?

**Set-up.** plane_h20 (`small1d2d.md`, 722 cells), coupled, one thread, main at `fdc0b96`. Each run is compared with a tight run (Courant 0.225, steps of at most 0.5 s): the largest difference in M1 to M5's depth over the hour (1-minute output), and the 99th percentile of the depth difference over cells wetter than 1 cm in either run, at every output time. Full momentum above Courant 1 used a scratch build with the refusal of spec 4.4 switched off. Local inertial has no advection, so it has no advective limit.

| run | steps | wall s | linear solves | CG iterations | worst manhole \|Δh\| m | wet-cell \|Δh\| p99 mm |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| tight reference | 7,200 | 7.06 | | | | |
| fixed 5 s steps (`--dt-max 5`) | 720 | 1.51 | 7,382 | 39,562 | 0.082 | 0.7 |
| default (Courant 0.9, `--dt-max 10`) | 389 | 1.19 | 5,035 | 58,353 | 0.176 | 6.4 |
| Courant 2, `--dt-max 30` | 280 | 1.71 | | | 0.450 | 23.1 |
| Courant 4, `--dt-max 60` | 193 | 2.90 | | | 0.763 | 48.8 |
| Courant 8, `--dt-max 120` | 163 | 1.48 | 21,019 | 65,159 | 0.769 | 60.8 |
| local inertial, `--dt-max 10` | 360 | 2.49 | | | 0.286 | 13.4 |
| local inertial, `--dt-max 20` | 180 | 1.02 | | | 1.236 | 56.6 |
| local inertial, `--dt-max 30` | 120 | 2.88 | | | 1.431 | 97.7 |
| local inertial, `--dt-max 60` | 60 | 6.00 | 11,716 | 570,375 | 1.450 | 149.1 |

OpenSWMM 6 runs this model in 0.21 s.

- **Longer steps are not faster.** Fewer steps need more Newton iterations and harder linear solves. At Courant 8 there are 4 times the default's linear solves, and with 60 s local inertial steps 10 times its CG iterations. No run beats the default by more than run-to-run noise.
- **They are much less accurate.** Manhole filling and spilling, and the front of the water running down the street, need steps of about 5 s. Even the default's 10 s steps put M3's peak 0.16 m above the tight run's. Fixed 5 s steps are within 1 mm of it at every manhole's peak.
- **So on a flooding surface, accuracy, not stability, sets the step.** The implicit solve's strength, stability at long steps, goes unused there. It still pays in the pipes, which are stiff. A cheaper surface step is the route to OpenSWMM's speed, not a longer one.

The tight run's peaks at M1 to M5 are 2.13, 2.06, 1.74, 1.03 and 1.01 m. OpenSWMM's are 2.05, 2.00, 2.00, 0.55 and 1.22 m, so the M3 to M5 differences between the engines are not Inundate's step error.

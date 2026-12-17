# Explicit surface: levels between a cell's steps (17 Dec 2026)

Design: `docs/design/explicit-surface.md` Section 2, "Levels between steps". Spec 4.5.

## The problem

On Benchmark1D2D A2C-EA5 (valley flooding, 50 m cells), the explicit surface ended 0.68 m above the implicit surface at probe 4 (4.229 m against 3.552 m at 30 h) while the other probes agreed. Probe 4 sits in the deepest, stillest water of the reservoir. There the level carried grid-scale noise: at 27 h, 10 % of the wet cells swung more than 0.1 m from one minute to the next. `--lts-levels 1` or `--surface-cfl 0.35` removed it, so the local time steps were the cause.

## A small repro

A pond of 50 x 50 cells, 50 m each, Manning n 0.04, walls all round, bed a plane falling 0.002 in x (so 0 to 5 m), level 6.0 m on the left half and 6.3 m on the right, 4 h, explicit surface at 10 s sync steps. The noise measure is the largest gap between a cell's level and the mean of its neighbours' at 4 h. (`inundate couple pond.json --lts-levels M`, each run about a second.)

| Tiers | main 7d874b8 | this change | updates over their stable step (main / this change) |
|---|---|---|---|
| 1 | 0.0003 m | 0.0003 m | 0 / 0 |
| 2 | 0.520 m | 0.0002 m | 30,029 / 50 |
| 4 | 0.183 m | 0.0002 m | 1,450 / 50 |

A pond of uniform depth (one tier everywhere) stayed smooth on main too: it takes cells of different tiers side by side.

## Cause

Within its step a cell of a higher tier showed the faces of lower tiers beside it its level from the start of its step (Sanders 2008: its transfers settle when its step ends). The lower-tier faces then answered its level late, by up to its whole step. Where friction is weak (deep water, small velocities) nothing damped that delay, and each tier interface pumped energy into cell-to-cell waves.

## The change

A higher-tier cell that a lower tier's face has moved water into or out of now shows the lower tiers, at each of their updates, the level of `V + φ (T_own + S 2^m δ) + T_low`: its volume at the start of its step, plus its own tier's transfers and its source in proportion to the part `φ` of its step gone by, plus the lower tiers' transfers so far. Its volume still settles once, at the end of its step, from exactly the same transfers, so mass is untouched, and in a steady state the level shown is the cell's own.

## Results

- Pond: table above. `crates/inundate-io/tests/explicit_lts.rs` runs a 30 x 30 version for 4 h: one tier 0.0052 m, four tiers 0.0014 m, four tiers held at the step's start (`ExplicitOptions::interpolate_between = false`) 0.165 m. What is left in the first two is the slosh of the step, not noise from cell to cell.
- EA5 explicit, probes at 30 h (m):

  | | P1 | P2 | P3 | P4 | P5 |
  |---|---|---|---|---|---|
  | implicit surface | 0.920 | 0.008 | 1.912 | 3.552 | 4.164 |
  | explicit, main | 0.920 | 0.008 | 1.908 | 4.229 | 4.164 |
  | explicit, this change | 0.920 | 0.008 | 1.912 | 3.552 | 4.164 |

  Mass check passes (−5.0e-12 %).
- plane_h10 (small MeshKit model, 1 thread): 5.765e9 → 5.965e9 instructions (+3.5 %), base steps 4,728 → 4,784, face updates +1.0 %. Manhole peaks equal to the millimetre; manhole depths within 1.1 cm at any output time.
- Benchmark gate (local, pin ee4ac22): see the PR.

## Also tried

Taking a face's stable-step limit at the hydraulic depth of its higher level instead of its upwind depth. Under the upwind face area a face beside a deeper cell could step past that cell's wave limit. Alone it cut the over-limit updates but left the noise; with the interpolation it changed nothing measurable on the pond (0.00022 against 0.00023 m, both 50 over-limit updates), so it was dropped.

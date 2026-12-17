# Benchmark1D2D: every case, what Inundate runs, and what is missing (2026-12-16)

An audit of the whole catalog (benchmark1d2d at the gate's pin `ee4ac22` and at its head `8f21859`). On 17 Dec 2026 the gate's pin moved to `8f21859`: on Inundate a89ee83 (explicit, `SKIP_SLOW`) every scorecard is the same at both versions except the known failure B-EXTRAN-001, whose v3.0.0 reference reports every 30 s (volume +2.77 % → +6.08 %, peak −10.29 % → −10.29 %); 21/21 expected passes at both, with each case Inundate could set up run on both surfaces. The gate (`scripts/score_benchmark1d2d.sh`, `scripts/check_scorecards.py`) runs 15 of the catalog's 46 cases. Inundate `037da2b` (main), plus the fix of `explicit-surface.md` Update 14 where noted.

## In the gate

| Case | Explicit (default) | Implicit | Notes |
| :--- | :--- | :--- | :--- |
| A1D-001 … A1D-005 (pipes) | pass | pass | |
| A1P-001, A1P-010 (pressure pipes) | pass | pass | 1D only (`inundate run`); A1P-010 local inertial |
| A1F-001 (MacDonald M1) | pass, order 1.03 | pass | |
| A1F-040 (SWASHES subcritical bump) | pass | pass | |
| A1F-043 (lake at rest, emerged bump) | pass | pass | |
| A2A-001 (Thacker bowl) | pass | pass | |
| A2A-010 (MacDonald 2D) | pass, order 1.02 | pass | |
| A12-010, A12-011, A12-012 (coupled) | pass | pass | |
| A2C-EA4 (EA test 4) | local only (`SKIP_SLOW`) | pass | 80,000 cells, about 16 min |
| A2C-EA5 (EA test 5, valley flooding) | pass (60 s) | pass, local only (`SKIP_SLOW`, 410 s) | Since 16 Dec 2026: active area and inflow line in `scripts/ea5_inputs.py` (`ea5-valley.md`) |
| A1F-010 (Ritter dry-bed dam break) | **volume front −82.8 m (limit 9.8), order 0.05**; after Update 14: −0.63 m, order 0.77 | −2.4 m, order 0.79 (interval 0.72 to 0.86) | Known failure (convergence), which hid the explicit surface's stalled front |
| B-EXTRAN-001 (EXTRAN vs EPA SWMM 5.2.4) | peak depth −10.3 %, volume +2.8 % (+6.1 % at the benchmark's head) | same | Known failure (`stage1b-extran.md`) |

At the benchmark's head every score is the same except B-EXTRAN-001's volume, +2.77 % → +6.08 %: its v3.0.0 (#23) reports every 30 s so that the volume measures conveyance. #22 (A2A-010's exact outlet depth) moves nothing, because `scripts/a1f_inputs.py` and `scripts/a2a010_inputs.py` already use 0.748324 m.

## Runnable now, never run before

Set up with the strip models of `scripts/a1f_inputs.py` (one cell wide), the case's fixed Courant number passed as `--wave-courant`:

| Case | Explicit | Implicit | What stops it |
| :--- | :--- | :--- | :--- |
| A1F-011 (Stoker wet-bed dam break, 30 s) | accurate (L1 0.0038 m, limit 0.05), order 0.21 | accurate (L1 0.0019 m), order 0.38 | Convergence. The plateau between rarefaction and shock is 0.409 m against the exact 0.396 m on every grid: a consistency error that refinement does not remove. Before Update 14 the explicit plateau also swung ±0.2 m behind the shock. Explicit after Update 16 (tiers by wave reach): L1 0.00085 m, order 0.64. 17 Dec: the plateau error is set by the Courant number (explicit at CFL 0.1 converges to 0.395 m; implicit at 0.1 s steps 0.400 m), and at small Courant numbers the rarefaction's tail corner limits the order to about 0.7 (`dambreak-convergence.md`). |
| A1F-042 (SWASHES bump with a shock) | accurate (L1 0.0027 m, limit 0.005), order 0.54 | accurate (L1 0.0028 m), order 0.56 | Convergence, below 0.8 |
| A1F-041 (SWASHES transcritical bump) | L1 0.135 m (limit 0.005) | L1 0.0049 m, order 0.96: **passes** (16 Dec 2026, gate on the implicit surface) | Was: no free outflow edge, so the held 0.66 m forced a jump at the outlet. Now a held level gives way below the outflow's sequent depth (spec 3.2). The explicit surface still fails: during start-up its jump stops at the toe of the bump and stays there. The cell just past the toe drains to 0.17 m (`u` 8.8 m/s); the face into it takes its area at the upstream level, so nothing holds that cell up, and with it the jump's momentum balance closes at 0.66 m. The implicit surface carries the same jump past the toe and out. Not yet fixed. |

## Need an input or engine feature first

| Case | What is missing |
| :--- | :--- |
| A1F-020 (Bélanger hydraulic jump) | Done (16 Dec 2026): a `supercritical_inflow` edge (spec 3.2), whose inflow enters at its own speed. Both surfaces hold the exact step to round-off (relative L1 3.5e-11 %, limit 1 %) on every grid. At a face the S-D momentum-conservative form is the discrete Rankine–Hugoniot balance, `q (u₁ − u₂) = g h̄ Δh` with `h̄` the mean depth. The scorer then gives no convergence verdict ("errors at round-off on every grid"), so the gate checks its accuracy only. Started half a cell off (x = 50.25 m, 0.5 m cells), the implicit surface settles to a sharp jump at 50.75 m with the exact depths and flow. The explicit surface drains the cell ahead of the jump to 0.09 m, the jump drifts to 48.75 m, and the flow still swings (0.50 to 0.72 m²/s at 200 s). This is the same fault as on A1F-041. Both are cured by `--upwind-face-depth` (spec 3.2). With it, the exact step smears over a few cells and settles within the limits on both surfaces (volume −0.064 %, verified). |
| A2A-020 (oblique hydraulic jump, 2D) | Runs since the supercritical inflow edge (`scripts/a2a020_inputs.py`; the edges hold the normal discharge and the depth, not the flow along them). With the default face area (the higher level) both surfaces fail: the shock sits on a row of nearly drained cells (0.03 to 0.5 m), the depth behind it is 2.0 m against 1.807 m, and the depth error is 0.30 m (limit 0.05). With `--upwind-face-depth` (spec 3.2) both pass and are verified: depth error 0.055/0.026/0.013/0.0062 m on 2/1/0.5/0.25 m cells, volume 0.088 %, order 1.05. The two surfaces agree to 1e-9 m. The default implicit run took 618 s on the 0.5 m grid and failed on the 0.25 m one (its step fell to 4e-10 s). The upwind face depth is the default since spec Section 12 decision 11 (16 Dec 2026); the gate runs the case with it (155 s for the implicit 0.25 m grid). |
| A2C-EA1 (EA test 1, pond behind a sill; 700 cells, 20 h) | Done: a level series at an edge. Pond levels within 5 mm, peak within 5 mm (limits 20 mm). The non-gating volume check reads 6.6 % because the scorer sums depth above each cell's lowest pixel; the engine's own stored volume is 10,136 m³ against 9,954 m³ (+1.8 %) |
| A2C-EA2 (EA test 2, floodplain depressions; 10,000 cells, 48 h) | Done: mass error 5e-12 % (limit 0.1 %); its active area is the whole square. 16 s explicit, 108 s implicit |
| A1P-001 (Darcy–Weisbach pipe), A1P-010 (Hazen–Williams two-loop network) | Done (16 Dec 2026): force-main friction (spec 3.3, `scripts/a1p_inputs.py`). A1P-001 head loss +0.034 % (the case's g); A1P-010 heads within 2.4 cm, flows within 0.0004 % under the case's friction-only physics (`--local-inertial`). Both in the gate (`docs/results/force-mains.md`) |
| A2L-EA6A (EA test 6A, dam break past a building) | Draft case with no reference: the gauge measurements are not in the EA archive (`reference.availability: request_from_authors`), so it cannot be scored. Runs on both surfaces (`scripts/ea6a_inputs.py`, `ea6a-dambreak-building.md`) |
| B-RTC-001 (pump station rules, EPA SWMM parity) | Network only in the benchmark head (not the CI pin). Runs since `[LOSSES]`, ponding and DUMMY links are read (`docs/results/inp-losses.md`, `docs/results/inp-ponding-dummy.md`). Fails its 2 % / 120 s parity tolerances (as the official EPA SWMM binaries do); pump starts and wet-well peaks match. Worst elements sit at a pipe that alternates at default steps (dry-link rule), still open |

## Out of scope for the engine as it is

A1P-020 (water hammer, Joukowsky) and A1P-021 (column separation) need a transient pipe model; A1P-030 (advection–dispersion of a tracer) needs transport; B-EPANET-001 is EPANET parity. A1F-100 (Bellinge measured levels) is a whole-network storm, run by `scripts/bellinge/` (tier 5), not a quick case.

## Cases without inputs in the catalog

Drafts whose inputs are not yet built or not redistributable: A1F-030, A1F-110, A1F-200, A1F-300, A1F-310, A2F-001, A2F-010, A2F-020, A2L-010, A2L-011, A2L-020, A2L-030, A12-001.

## Order of work

1. The explicit surface's dry-bed front (done: `explicit-surface.md` Update 14).
2. A1F-011 and A1F-042 into the gate, with their accuracy checked even while their convergence is open, so that a change like the one Update 14 fixes fails the gate (done: `ACCURATE_ONLY` in `scripts/check_scorecards.py`, with A1F-010 moved there from `KNOWN_FAILING`; both surfaces pass it).
3. Edge conditions: free outflow (A1F-041), supercritical inflow (A1F-020, A2A-020), a level in time (EA1); EA1 and EA2 inputs. Free outflow and supercritical inflow are done (implicit passes A1F-041; A1F-020 exact on both; spec 3.2), and so are the level in time and EA1 and EA2 (`scripts/ea_inputs.py`; both pass on both surfaces and are in the gate). Adding EA1 found an explicit-surface oscillation at held levels (`explicit-surface.md` Update 15), also fixed.
4. The gate's benchmark pin moved to the benchmark's head.
5. Force mains (A1P-001, A1P-010): done, in the gate.

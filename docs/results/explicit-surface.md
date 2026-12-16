# Explicit 2D surface prototype on the small 1D/2D models (2026-12-14)

**The explicit surface (`inundate couple --explicit-surface`, spec 4.5, design `docs/design/explicit-surface.md`) runs the three small MeshKit models in 0.15, 0.69 and 3.11 s on one thread, against 0.80, 5.40 and 27.87 s for the implicit surface and 0.14, 0.58 and 3.77 s for OpenSWMM 6 on one thread. So on one thread it is 5 to 9 times faster than the implicit surface, level with OpenSWMM on the two smaller models (1.07 and 1.20 times its time) and faster on the largest (0.82 times). Its manhole depths are as close to the implicit surface at 0.5 s steps as the implicit surface's own default run: worst root-mean-square difference 0.028, 0.024 and 0.025 m, against 0.035, 0.025 and 0.024 m. The explicit surface does not use threads yet, so against OpenSWMM on four threads it is 1.1 to 1.9 times slower.** The implicit surface stays the default and its results are unchanged (byte-identical output on plane_h20 and plane_h10).

## Symmetric split: tried, not adopted (2026-12-15)

*Correction (Update 12, same day):* the 1.3 m grid's implicit run at 0.5 s steps puts M4 and M5 peaks at 0.970 and 1.090 m. The symmetric split's peaks below (0.98 m) are those; the implicit surface's at its default steps (1.50 m) were off by its own step error. The split adopted instead (surface first, network-step cells held) needs no second network step and matches the 0.5 s reference at 0.5 s steps.

The accuracy check above traced the explicit surface's local depth differences (4 to 8 cm at the upstream edge of manhole islands and at the outflow points) to the network-then-surface split. A symmetric (Strang) split was tried: half the network step, the surface step, then the other half, in as many equal steps as the network's Courant limit asks for after the surface step (branch `explicit-symmetric-split`, option `--symmetric-split`). Same grids, runs and script as the accuracy check; the default explicit output was unchanged.

Against the 0.5 s implicit reference (h20 to h5) and, on the 1.3 m grid, against the implicit surface at its default steps:

| grid | split | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) |
| :--- | :--- | ---: | ---: | ---: |
| h20 | network, then surface | 0.004 | 0.025 / 0.176 | 0.0016 / 0.038 |
| h20 | symmetric | 0.003 | 0.023 / 0.118 | 0.0006 / 0.010 |
| h10 | network, then surface | 0.009 | 0.029 / 0.214 | 0.0015 / 0.050 |
| h10 | symmetric | 0.006 | 0.021 / 0.087 | 0.0003 / 0.010 |
| h5 | network, then surface | 0.039 | 0.024 / 0.176 | 0.0012 / 0.052 |
| h5 | symmetric | 0.010 | 0.011 / 0.085 | 0.0003 / 0.010 |
| 1.3 m | network, then surface | 0.022 | 0.009 / 0.049 | 0.0008 / 0.077 |
| 1.3 m | symmetric | **0.519** | **0.220 / 0.521** | 0.0006 / 0.050 |
| 1.3 m, inlet footprint | network, then surface | 0.007 | 0.014 / 0.098 | 0.0008 / 0.072 |
| 1.3 m, inlet footprint | symmetric | **0.304** | **0.132 / 0.305** | 0.0005 / 0.019 |

On the three coarser grids the symmetric split does what it should: the local cell differences fall from 4 to 5 cm to 1 cm, and the manhole depths come nearer the reference than the implicit surface's own. On the 1.3 m grid it captures less at M4 and M5 (about 0.18 against 0.26 m³/s at t = 1,440 s) and more at M3, and M4's peak falls 0.3 to 0.5 m below the implicit surface's, with the orifice alone and with the grid-stable inlet footprint (`--inlet-footprint`) alike. The split in which the network step comes first stays within 0.014 m RMS of the implicit surface there. The cause is not traced; on fine cells the capture is limited by the water a cell can supply, and the order in which the network step and the surface step see that water matters. A split that is right on coarse cells and wrong on fine ones is not a default, so the network-then-surface split stays, with its local depth differences documented above.

## Accuracy check: explicit against implicit on the small models (2026-12-15)

Can the explicit surface become the default? Main `18b93eb`. The four grids were converted from the small 1D/2D decks with the current converter (`scripts/openswmm2d.py ... --cell 200/k --cell-px 1 --runoff inundate --output-interval 60`): plane_h20, plane_h10 and plane_h5 as in `bench.py` (722, 3,042 and 11,250 cells), and plane_h5's deck at 1.325 m cells (45,602 cells, "h2"). Each grid ran the implicit surface (default steps, 1 thread), the explicit surface (4 threads; its output does not depend on the thread count) and, on the three smaller grids, the implicit surface at 0.5 s steps as the reference. The 1.3 m grid's implicit run took 410 s; its reference at 0.5 s was not run. `scripts/small1d2d/accuracy.py REF RUN..` (new) makes the tables: manhole depths over the 1-minute reports, cell depths over every cell and report where either run is deeper than 1 mm, and the volumes at the end.

**Against the 0.5 s reference, on the same grid:**

| grid | run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) | wet cells diff (most) | surface / network / outflow diff at end (m³) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| h20 | implicit | 0.004 | 0.049 / 0.365 | 0.0006 / 0.009 | 44 of 722 | −1.87 / −0.07 / +1.94 |
| h20 | explicit | 0.004 | 0.025 / 0.176 | 0.0016 / 0.038 | 46 | −2.69 / −0.03 / +2.72 |
| h10 | implicit | 0.000 | 0.029 / 0.193 | 0.0001 / 0.011 | 188 of 3,042 | −0.47 / −0.03 / +0.50 |
| h10 | explicit | 0.009 | 0.029 / 0.214 | 0.0015 / 0.050 | 127 | −0.55 / +0.01 / +0.54 |
| h5 | implicit | 0.024 | 0.024 / 0.176 | 0.0001 / 0.011 | 364 of 11,250 | −0.23 / −0.01 / +0.24 |
| h5 | explicit | 0.039 | 0.024 / 0.176 | 0.0012 / 0.052 | 226 | −0.10 / −0.18 / +0.28 |

The references end with 78.7, 50.0 and 45.2 m³ on the surface and 2,327 to 2,361 m³ of outflow (2,410 m³ in). Both surfaces conserve mass to 1e-7 m³ or better.

**On the 1.3 m grid, explicit against implicit:** manhole peaks within 0.022 m, worst RMS 0.009 m (max 0.049 m); cell depth RMS 0.0008 m, max 0.077 m; at most 496 of 45,602 cells differ in being wet; end volumes within 0.1 m³.

**What this shows.**

1. *Manhole depths and volumes.* The explicit surface is as close to the reference as the implicit surface at its default steps: the same worst manhole RMS on h10 and h5, half on h20, and peaks within 0.04 m. Stored and discharged volumes differ by under 3 m³ of 2,410 m³ for both. The grid matters far more than the method: plane_h5's deck on the 1.3 m grid lowers the M4 and M5 peaks by 0.3 to 0.4 m for both surfaces alike (1.48 and 1.45 m explicit, 1.50 and 1.47 m implicit), the orifice-capture grid dependence of `docs/results/small1d2d-grid-study.md`.
2. *Cell depths.* The explicit surface's cell depths differ from the reference about ten times more than the implicit surface's (RMS 1 to 2 mm against 0.1 to 0.6 mm), and up to 4 to 8 cm at a few cells. Those cells are of two kinds:
   - *The upstream edge of a manhole's island* (x ≈ 268 and 348 m, two cells before M4 and M5) while street flow runs into it: 0.17 m against 0.12 m. Within the surface step the island's inner faces keep the flows the network step gave them, so the street flow arriving over the sync step stays in the edge cell until the next network step moves it on. The excess is about one sync step's inflow over the cell's area, and it is gone at the next network step; the manhole's own depth and capture are not affected (item 1). It is the coupling error of design Section 3, seen at the island's edge rather than its centre.
   - *The street's outlet cells at the downstream edge* (x ≈ 399 m): 0.14 to 0.18 m against 0.09 to 0.10 m on h5 and the 1.3 m grid. These cells hold the deck's outflow points. An outflow point is a structure to a fixed head, so its cell is in the network step (without an island): the outflow drains the cell in the network step, and the street flow refills it in the surface step that follows. The reports, taken after the surface step, see the cell full.
   Both are the same splitting error: the network step and then the surface step (design Section 3), with the reports taken at the end of the second. Neither changes the flooded area much: fewer cells differ in being wet than for the implicit surface at its default steps on h10 and h5.
3. *Speed* (recorded wall times on this VM, not a fair timing): 0.11, 0.31, 1.80 and 12.6 s explicit against 0.48, 3.38, 26.6 and 410 s implicit, h20 to the 1.3 m grid.

**Recommendation.** For coupled 1D/2D runs like these, the explicit surface gives the same manhole depths, peaks and volumes as the implicit surface at a fraction of the time, and it passes the same 13 Benchmark1D2D cases. It can become the default for coupled runs once the splitting error behind the two local depth differences above is reduced. Two ways, to be designed and measured first: a symmetric (Strang) split, half a network step on each side of the surface step, which takes the reports between the two halves of the error at the cost of a second network step (tried since: right on coarse cells, wrong on fine ones; see the section above); or outflow points as explicit faces of the surface (their stable step comes from the rating's slope), which removes the outlet case alone. The implicit surface should stay available behind an option, as the reference and for runs where long steps matter more than speed per step. Not tested here: real terrain, buildings, and the long Exton/Bellinge models.

## Update 10: the advection snapshot is taken in the transfer pass (2026-12-15)

Each base step took the flows and velocities that advection reads (`qs`, `us`) in a third pass over the faces just stepped. They are now set in the transfer pass, where each face's flow takes its final value; the next base step reads them only after its barrier, as before. Output is byte-identical (plane_h20, plane_h10 and plane_h5 at 2 threads against main; plane_h5 at 1 and 4 threads). Callgrind on plane_h10: 5.22e9 → 5.15e9 instructions (−1.3 %).

## Update 9: less bookkeeping per sync step (2026-12-15)

After the network-step and writer work of PRs 152 to 157, the explicit surface is about 70 % of a plane_h10 run's instructions (1 thread), and its per-sync-step bookkeeping outside the stepping was 0.56e9 of 5.35e9. Three changes, with no change in the method: the boundary inflow and outflow are reset and summed only over the faces at a fixed head (no other face carries any); the limiter's factors are reset at the end of a surface step, only where they were set, instead of for every cell at the start; and the unmet sinks are summed and cleared only in a sync step that had one. Output is byte-identical (plane_h20, plane_h10 and plane_h5 at 2 threads against main; plane_h5 at 1, 2 and 4 threads). Callgrind on plane_h10: 5.35e9 → 5.22e9 instructions (−2.4 %). No wall time is claimed for this one.

## Update 8: the surface keeps its state between sync steps (2026-12-14)

The explicit surface recomputed every cell's volume from its level, and every face's stable step and advected velocity from the current state, at the start of every sync step. On these models most faces step once per sync step, so that cost as much as the stepping. Now a cell keeps its volume, and a face its flow, advected velocity and stable step, from the end of the last surface step, unless the network step changed them (design Section 3). This changes results slightly (the method changed, not just its cost):

| model | worst manhole RMS vs implicit at 0.5 s, before → after (m) | largest manhole depth change at a report time (m) |
| :--- | ---: | ---: |
| plane_h20 | 0.024 → 0.025 | 0.020 |
| plane_h10 | 0.032 → 0.029 | 0.091 |
| plane_h5 | 0.024 → 0.024 | not compared |

Manhole peaks move by at most 0.001 m. Benchmark1D2D under `--explicit-surface` still scores 13 of 13. plane_h5 output is byte-identical at 1, 2 and 4 threads.

Callgrind on plane_h10 (explicit, 1 thread): 6.62e9 → 6.25e9 instructions (−5.6 %). Wall time on plane_h5, 1 thread, the two builds alternated five times: best 5.93 → 4.99 s (this VM is noisy; the instruction count is the firm figure). Same-session bench against OpenSWMM 6 (best of 3; this session's machine ran OpenSWMM about 25 % slower than this morning's):

| model | threads | OpenSWMM 6 (s) | explicit (s) | explicit / OpenSWMM |
| :--- | ---: | ---: | ---: | ---: |
| plane_h20 | 1 | 0.23 | 0.19 | 0.84 |
| plane_h20 | 4 | 0.18 | 0.19 | 1.08 |
| plane_h10 | 1 | 0.75 | 0.90 | 1.20 |
| plane_h10 | 4 | 0.56 | 0.71 | 1.26 |
| plane_h5 | 1 | 5.09 | 5.81 | 1.14 |
| plane_h5 | 4 | 2.76 | 3.44 | 1.25 |

## Update 7: a leaner surface step after advection (2026-12-14)

A profile of plane_h10 (explicit, 1 thread) shows why the surface's planning matters: the sync step (5.7 s) is shorter than eight times the smallest stable step (about 1.9 s), so most faces step once per sync, and each cycle's planning (face limits, tiers) costs about as much as the stepping. Two changes, with no change in the method:

1. A cell's tier, `⌊log₂(limit / δ)⌋`, comes from the exponent of the ratio's binary form instead of the library `log2`. That is exact; the library value could only differ within an ulp below a power of two.
2. A face's update reads each cell level once. The levels are atomics (shared between blocks), and the compiler does not merge two loads of one.

Output is byte-identical on plane_h20, plane_h10 and plane_h5 (explicit, 1 thread), and Benchmark1D2D under `--explicit-surface` still scores 13 of 13 (A1F-010's volume front unchanged at −58.8 m). Callgrind on plane_h10: surface blocks 3.79e9 → 3.56e9 instructions (−6 %), whole run 6.87e9 → 6.62e9 (−3.5 %). Wall time on plane_h5, 1 thread, the two binaries alternated five times: best 6.85 → 6.36 s. This VM was slower and noisier this session than earlier in the day (the same build took 4.9 s then), so only the instruction counts are firm.

## Update 6: the results writer formats each cell's fixed text once (2026-12-14)

A cell's row in the results (`t,c{c},cell,x,y,h,u,v,0,z,,`) was formatted whole at every output time, though its coordinates and bed never change. They are now formatted once per run, and the time once per output time. The output is byte-identical (explicit plane_h20, plane_h10 and plane_h5 at 1 thread; implicit plane_h20 and plane_h5 at 2 threads, against the binary of PR 142). Callgrind on plane_h10, explicit surface, 1 thread: 7.58e9 → 6.86e9 instructions (−9.5 %). Wall time on plane_h5, 1 thread, the two binaries alternated five times: best 5.22 → 4.94 s (−5 %). This VM was noisier than usual in this session (the five runs of each spread over 15 to 20 %), so the instruction count is the measure to go by; it applies to the implicit surface's output too.

## Update 5: advection and end-of-step cell updates; Benchmark1D2D 13 of 13 (2026-12-14)

Two changes to the explicit surface (design Sections 1 and 2):

1. **Explicit Stelling–Duinmeijer advection** on every face deeper than the film depth, the same term the implicit surface uses (spec 4.3). A face reads its neighbours' flows from a snapshot taken at the end of the previous base step, so the result does not depend on the order or the thread in which faces are stepped. `--local-inertial` turns it off.
2. **A cell's level changes only at the end of its own step** (Sanders 2008). Face transfers and sources wait in the cell until its tier's step ends. Before, a slow cell beside fast faces moved several times inside one of its own steps, which biased the levels it reported. On A1F-001 the inflow cell sat 3 cm low and the rest of the profile 6 mm low, whatever the cell size; now the run at 10 s sync steps with four tiers matches the implicit surface to 0.1 mm.

Benchmark1D2D under `--explicit-surface` (`COUPLE_FLAGS=--explicit-surface SKIP_SLOW=1`, benchmark pinned at `ee4ac22`): **13 of 13 expected passes**, the same as the implicit default.

| case | before (Update 4) | now |
| :--- | :--- | :--- |
| A2A-010 MacDonald 2D | fail (L1 0.076 m, volume 4.1 %) | pass: L1 1.45e-4 m, volume 0.016 %, order 1.04 |
| A1F-001 MacDonald 1D | fail (volume 0.94 % low) | pass: L1 1.1e-4 m, volume 0.012 %, order 1.05 |
| A1F-040 bump, frictionless | fail (L1 2.5 m) | pass: L1 5.2e-4 m, order 0.98 |
| A12-010 manhole onto street | fail (5.1 mm, limit 3) | pass |
| A1F-010 Ritter dam break (known failure, implicit too) | front 231 m off | front 58.8 m behind |

θ-damping (de Almeida et al. 2012) was not needed: with advection and end-of-step updates the frictionless cases are stable. This CI change adds the explicit run to the Benchmark1D2D job, so the explicit surface is now held to the same 13 cases.

**Cost.** Advection makes the surface step dearer. Callgrind on plane_h10, 1 thread: surface blocks 2.98e9 → 3.79e9 instructions (+27 %), whole run 6.46e9 → 7.58e9 (+17 %). Same-session wall times, best of 3, idle 4-CPU VM:

| model | threads | OpenSWMM 6 (s) | explicit (s) | explicit / OpenSWMM |
| :--- | ---: | ---: | ---: | ---: |
| plane_h20 | 4 | 0.16 | 0.16 | 0.99 |
| plane_h10 | 1 | 0.61 | 0.71 | 1.17 |
| plane_h10 | 4 | 0.38 | 0.54 | 1.44 |
| plane_h5 | 1 | 3.99 | 5.14 | 1.29 |
| plane_h5 | 4 | 2.07 | 2.74 | 1.32 |

So the explicit surface is now 1.0 to 1.4 times OpenSWMM's time, against level or faster before advection (Update 4). The wall times moved more than the instruction counts. This VM is noisy (±15 %), so treat the ratios as rough. The accuracy on the small models barely changed: worst manhole RMS on plane_h10 against the 0.5 s implicit reference is 0.032 m (0.031 m before; implicit default 0.029 m). plane_h5 output is byte-identical at 1, 2 and 4 threads.

## Benchmark1D2D under `--explicit-surface` (2026-12-14)

`COUPLE_FLAGS=--explicit-surface SKIP_SLOW=1 scripts/score_benchmark1d2d.sh BENCH OUT`, main `a1b0748`, benchmark pinned at `ee4ac22`. `COUPLE_FLAGS` is new in this change. It adds options to the `inundate couple` runs only; the 1D cases and A2A-001 (its own example program) run as in the gate. The implicit default passes all 13 expected cases. The explicit surface passes 9:

| case | what it tests | explicit surface |
| :--- | :--- | :--- |
| A12-011 | flood draining into a pipe | pass (final level 0.0037 m, volume −1.5 %) |
| A12-012 | surcharge and return | pass |
| A1F-043 | lake at rest over an emerged bump | pass (exact) |
| A12-010 | manhole surcharge onto a street | **fail**: street depth off by 5.1 mm (limit 3 mm); exchange flow and balance pass |
| A1F-001 | MacDonald 1D backwater, Fr ≈ 0.1 | **fail**: L1 depth passes (8.5 mm), but the stored volume is 0.94 % low (limit 0.1 %) and the error does not fall with the cell size |
| A2A-010 | MacDonald 2D | **fail**: L1 depth 0.076 m (limit 0.01), volume 4.1 % off, no convergence |
| A1F-040 | subcritical flow over a bump, frictionless | **fail**: L1 depth 2.5 m. 465 m³ entered against the 265 m³ prescribed: the outlet's fixed-depth face oscillates (103,358 of 3.4 million updates over their stable step) |
| A1F-010 | Ritter dry-bed dam break, frictionless (known failure for the implicit surface too) | fails worse: front 231 m off |

The 1D cases (A1D-001 to 005) are unaffected and pass.

Two causes, both open items of the design:

1. **No advection.** Local inertial drops `∂(q²/h)/∂x`. MacDonald's steady profiles depend on it: at Fr ≈ 0.1 it shifts the water surface slope by about Fr² ≈ 1 %, the size of A1F-001's volume error. Flow over a bump is Bernoulli flow, which needs it entirely. The error is in the model, not the discretisation, so refinement does not reduce it. That matches the failed convergence tests.
2. **No damping without friction.** With `n = 0`, the friction term that holds the Bates update stable is absent, and the update oscillates at a fixed-head face (A1F-040, A1F-010). de Almeida et al. (2012) add a θ-weighted spatial average of `q` for exactly this.

The explicit surface handles the small 1D/2D models and the coupled cases (A12-011, A12-012) well, and is close on A12-010. It is not yet fit for flows where inertia matters. That rules it out as a default and points to the next step: explicit advection and θ-damping, designed first (design Section 1).

## Update 4: the network step solves its groups directly (2026-12-14)

The explicit surface's network step solves the network with its islands: groups of a few to about 200 rows, 26,500 linear solves per hour on plane_h5. The islands' 2D rows have four neighbours each. That density sent them to Jacobi-preconditioned conjugate gradients, at 155,775 iterations per run. They now go to the direct `LDLᵀ` solver (spec 5.1, `direct_rows` = 2,000 for this step only). Instructions counted by callgrind on one thread, plane_h5:

| | before | after |
| :--- | ---: | ---: |
| network step | 9.77 × 10⁹ | 6.76 × 10⁹ (−31 %) |
| linear solves inside it | 3.52 × 10⁹ | 0.65 × 10⁹ |
| whole run | 37.8 × 10⁹ | 34.8 × 10⁹ (−8 %) |

Manhole depths on plane_h10 are unchanged to the millimetre against the 0.5 s reference (worst RMS 0.031 m before and after). The default implicit output is byte-identical to main (plane_h10, 1 and 4 threads). The network step runs on one thread, so this also shortens the four-thread run's serial part.

## Update 3: a leaner surface step (2026-12-14)

Two changes cut the surface's work. The tier-smoothing sweeps now run in place and visit only the cells that can still fall (design Section 4). The friction term's cube root is now a short, portable routine: a bit-level first guess and three Halley steps, within 4 ulp of the library's `cbrt` across 10⁻³⁰⁰ to 10³⁰⁰ (test `cbrt_pos_matches_the_library`). The library routine had been an eighth of the surface's instructions.

Instructions counted by callgrind on one thread. This count is deterministic, unlike this machine's wall times, which move by ±15 %:

| model | surface before | surface after | whole run before | whole run after |
| :--- | ---: | ---: | ---: | ---: |
| plane_h10 | 3.86 × 10⁹ | 2.98 × 10⁹ (−23 %) | 7.33 × 10⁹ | 6.45 × 10⁹ (−12 %) |
| plane_h5 | 24.9 × 10⁹ | 19.1 × 10⁹ (−23 %) | 43.5 × 10⁹ | 37.9 × 10⁹ (−13 %) |

The tier change leaves results bit-identical. The cube root changes the last bits of the friction term, and on plane_h5 that moves the manhole depths by up to 0.019 m (M4; RMS ≤ 0.004 m) against the previous build. M4 is where the steep surcharge rise is, and the run is that sensitive to round-off there. Results are still bit-identical across thread counts.

## Update 2: multi-core blocks (2026-12-14)

The surface now runs on threads, as blocks of cells (design Section 4). Its results are bit-identical at any thread count: plane_h5's output CSV is byte-identical at 1, 2, 3 and 4 threads, and identical to main `c43da7d`. With more than one thread, the output rows are also formatted on all threads, a few output times at a time. The text is the same, and the default implicit output is byte-identical to main at 1 and 4 threads (checked on plane_h10).

Same-session timing, `bench.py ... --quick --explicit --threads 1,4 --repeat 2`, idle 4-CPU container, best of 2:

| model | threads | OpenSWMM s | Inundate implicit s | Inundate explicit s | explicit / OpenSWMM |
| :--- | ---: | ---: | ---: | ---: | ---: |
| plane_h20 | 1 | 0.14 | 0.56 | 0.16 | 1.13x |
| plane_h20 | 4 | 0.14 | 0.73 | 0.15 | 1.02x |
| plane_h10 | 1 | 0.63 | 5.40 | 0.62 | 0.98x |
| plane_h10 | 4 | 0.43 | 5.79 | 0.44 | 1.02x |
| plane_h5 | 1 | 3.91 | 38.39 | 3.85 | 0.98x |
| plane_h5 | 4 | 2.00 | 39.42 | 2.12 | 1.06x |

The explicit surface is now level with OpenSWMM at four threads as well as at one, within the ±15 % run-to-run noise of this machine. In an earlier run in the same session, plane_h5 on four threads took 2.17 s, against 2.34 s for OpenSWMM. plane_h20 has 722 cells, under one 1,000-cell block, so it stays on one thread.

Where plane_h5's time goes, measured inside the program: on one thread, the surface takes 1.7 s of 3.4 s. On four threads it takes 1.0 to 1.15 s, of which about 0.2 s per thread is spent waiting at barriers. Since the threads were kept alive between sync steps, thread start-up no longer costs about 0.3 s. Before the output change, the serial rest was the network step (about 1 s, 29 % by callgrind on one thread) and the output rows (17 %). The network step is now the largest serial part.

## Update: stability fixes, re-timing and a threads experiment

A second pull request (branch `explicit-surface-fixes`, from main `8e2be46`) makes three changes, design Sections 1, 2 and 4:

- **Friction implicit in |Q|.** The friction term now uses the new discharge's magnitude, Q = 2P / (1 + √(1 + 4c|P|)). With friction lagged on the old discharge, the first update from rest is frictionless, and a 0.17 mm film could reach 1 m/s; 21,714 updates ran at 5.5 times their stable step.
- **A dry-face limit.** A face between dry or nearly dry cells now takes its stable step from the depth its cells can reach within the sync step (current depth plus inflow), not from the current depth.
- **The network step runs on one thread.** It is small; splitting it among threads only cost time.

PR 131 (merged just before PR 132) regenerated the small models with orifice-only manholes, which put main's explicit-against-implicit test at 0.061 m RMS on plane_h20 M5, over its 0.06 m limit. With these fixes it is 0.050 m (M1 to M5: 0.008, 0.009, 0.030, 0.036, 0.050); the limit is unchanged. The accuracy tables below were measured on the weir-plus-orifice decks before PR 131.

Updates over their stable step, at 10 s sync steps: 73, 451 and 1,381 (of 25.1 million on plane_h5). Mass error stays at most 2 × 10⁻⁸ m³. Worst manhole RMS difference from the 0.5 s reference at 10 s: 0.028, 0.024 and 0.025 m on plane_h20, h10 and h5, unchanged from the tables below.

Re-timed in one session, same bench command, idle 4-CPU container, best of 2 (timings vary by about ±15 % between runs):

| model | threads | OpenSWMM s | Inundate implicit s | Inundate explicit s | explicit / OpenSWMM |
| :--- | ---: | ---: | ---: | ---: | ---: |
| plane_h20 | 1 | 0.16 | 0.55 | 0.16 | 0.96x |
| plane_h20 | 4 | 0.18 | 0.72 | 0.15 | 0.83x |
| plane_h10 | 1 | 0.62 | 6.08 | 0.55 | 0.87x |
| plane_h10 | 4 | 0.55 | 7.11 | 0.60 | 1.10x |
| plane_h5 | 1 | 4.02 | 45.85 | 3.53 | 0.88x |
| plane_h5 | 4 | 2.25 | 38.43 | 2.98 | 1.32x |

On one thread the explicit surface is level with or slightly faster than OpenSWMM on all three models. On four threads OpenSWMM is still 1.3 times faster on plane_h5, because the explicit surface passes still run serially.

**Threads tried, not adopted.** Branch `experiment/explicit-threads` runs the face and cell passes on threads, with results bit-identical at 1, 2 and 4 threads. On plane_h5 four threads took 2.81 s against 2.93 s serial; the two smaller models were slower with threads, and the gather form it needs is 20 to 25 % slower on one thread. Per-tier passes are too short to share among threads. The next attempt is a subdomain split (design Section 4).

## Speed (first version, PR 132)

`scripts/small1d2d/bench.py crates/inundate-io/tests/decks/small1d2d WORK --inundate target/release/inundate --quick --explicit --threads 1,4 --repeat 2`, on an otherwise idle 4-CPU container, one run at a time, best of 2. Branch `explicit-surface` from main `fdc0b96`. OpenSWMM is `openswmm==6.0.0a4.dev3` `engine.run`, timed inside its process, with `THREADS` in `[OPTIONS]`. Both Inundate runs are `couple` with the default 10 s maximum (sync) step and `--threads`; the explicit run adds `--explicit-surface` with its defaults (4 tiers, Courant number 0.7, islands of at least two rings and 300 m²). All three write the same one-minute output.

| model | triangles / cells | threads | OpenSWMM s | Inundate implicit s | ratio | Inundate explicit s | ratio |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| plane_h20 | 735 / 722 | 1 | 0.14 | 0.80 | 5.88x | 0.15 | 1.07x |
| plane_h20 | 735 / 722 | 4 | 0.14 | 1.04 | 7.44x | 0.15 | 1.06x |
| plane_h10 | 2,885 / 3,042 | 1 | 0.58 | 5.40 | 9.33x | 0.69 | 1.20x |
| plane_h10 | 2,885 / 3,042 | 4 | 0.42 | 6.22 | 14.91x | 0.52 | 1.25x |
| plane_h5 | 11,340 / 11,250 | 1 | 3.77 | 27.87 | 7.38x | 3.11 | 0.82x |
| plane_h5 | 11,340 / 11,250 | 4 | 2.01 | 36.85 | 18.30x | 3.88 | 1.93x |

These OpenSWMM times are 20 to 30 % below those of `docs/results/small1d2d.md` (0.21, 0.80, 5.51 s on one thread), on a container of the same size: run-to-run machine variation, which is why every ratio here compares runs from the same session.

The explicit surface's 4-thread times differ from its 1-thread times only through the network step, whose solve splits its groups among threads; the surface passes run on one thread. Spreading them across cores is the next step (design Section 4).

**Where the explicit run's time goes** (callgrind, plane_h5 at 5 s sync steps, before the islands): the explicit surface 67 %, writing the one-minute CSV rows 27 %, the network step 4 %. The CSV writer costs the implicit run the same absolute time; it is now a quarter of the explicit run, and a faster writer (or a binary output) is worth doing for both. On plane_h5 the surface made 21.2 million face updates in an hour, against 73.4 million with one tier (a global step): local time steps do a third of the work. A face update costs about 100 ns, everything included.

## Accuracy

Manhole depths M1 to M5 at each minute against the implicit surface at 0.5 s steps (`--dt-max 0.5`, full momentum, the default otherwise), by `scripts/small1d2d/compare.py REF RUN... --openswmm MODEL.out`. Each cell: peak depth (root-mean-square / largest difference from the reference), m. "explicit" is `--explicit-surface --dt-max S`, S the sync step.

**plane_h20 (722 cells of 110 m²).** Reference peaks 2.131, 2.057, 1.739, 1.030, 1.009.

| run | M1 | M2 | M3 | M4 | M5 | worst RMS | worst max |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| implicit, 10 s (default) | 2.132 (0.026/0.176) | 2.066 (0.020/0.105) | 1.902 (0.035/0.166) | 1.153 (0.032/0.127) | 1.071 (0.017/0.062) | 0.035 | 0.176 |
| explicit, 2 s | 2.132 (0.004/0.027) | 2.057 (0.003/0.017) | 1.741 (0.008/0.051) | 1.032 (0.019/0.149) | 1.008 (0.010/0.072) | 0.019 | 0.149 |
| explicit, 5 s | 2.132 (0.014/0.082) | 2.057 (0.010/0.049) | 1.751 (0.010/0.056) | 1.042 (0.015/0.111) | 1.015 (0.010/0.068) | 0.015 | 0.111 |
| explicit, 10 s | 2.132 (0.028/0.176) | 2.058 (0.020/0.105) | 1.778 (0.019/0.071) | 1.078 (0.020/0.065) | 1.045 (0.013/0.038) | 0.028 | 0.176 |
| OpenSWMM 6 | 2.049 (0.307/1.369) | 1.952 (0.321/1.330) | 1.832 (0.188/0.826) | 0.546 (0.207/0.495) | 0.739 (0.124/0.340) | 0.321 | 1.369 |

**plane_h10 (3,042 cells of 27 m²).** Reference peaks 2.127, 2.087, 2.076, 1.492, 1.409.

| run | M1 | M2 | M3 | M4 | M5 | worst RMS | worst max |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| implicit, 10 s (default) | 2.126 (0.025/0.176) | 2.086 (0.017/0.105) | 2.076 (0.011/0.037) | 1.491 (0.007/0.038) | 1.408 (0.005/0.023) | 0.025 | 0.176 |
| explicit, 2 s | 2.126 (0.009/0.065) | 2.085 (0.011/0.067) | 2.074 (0.011/0.065) | 1.442 (0.021/0.053) | 1.373 (0.015/0.038) | 0.021 | 0.067 |
| explicit, 5 s | 2.127 (0.012/0.082) | 2.086 (0.009/0.049) | 2.076 (0.009/0.040) | 1.454 (0.020/0.075) | 1.383 (0.014/0.042) | 0.020 | 0.082 |
| explicit, 10 s | 2.127 (0.024/0.176) | 2.086 (0.016/0.105) | 2.076 (0.010/0.043) | 1.452 (0.021/0.087) | 1.381 (0.014/0.051) | 0.024 | 0.176 |
| OpenSWMM 6 | 2.110 (0.132/0.727) | 2.069 (0.147/0.606) | 2.054 (0.223/0.923) | 1.907 (0.228/0.943) | 1.672 (0.224/0.723) | 0.228 | 0.943 |

**plane_h5 (11,250 cells of 7 m²).** Reference peaks 2.108, 2.082, 2.082, 1.152, 1.208.

| run | M1 | M2 | M3 | M4 | M5 | worst RMS | worst max |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| implicit, 10 s (default) | 2.108 (0.024/0.176) | 2.082 (0.014/0.105) | 2.082 (0.007/0.032) | 1.152 (0.003/0.014) | 1.208 (0.003/0.016) | 0.024 | 0.176 |
| explicit, 2 s | 2.107 (0.004/0.027) | 2.083 (0.004/0.018) | 2.082 (0.004/0.019) | 1.151 (0.002/0.011) | 1.207 (0.002/0.013) | 0.004 | 0.027 |
| explicit, 5 s | 2.107 (0.012/0.082) | 2.083 (0.009/0.049) | 2.083 (0.011/0.068) | 1.150 (0.006/0.031) | 1.206 (0.005/0.019) | 0.012 | 0.082 |
| explicit, 10 s | 2.107 (0.025/0.176) | 2.083 (0.015/0.105) | 2.083 (0.012/0.068) | 1.150 (0.007/0.031) | 1.206 (0.005/0.019) | 0.025 | 0.176 |
| OpenSWMM 6 | 2.195 (0.112/0.727) | 2.065 (0.107/0.569) | 2.026 (0.124/0.534) | 1.195 (0.150/0.733) | 1.349 (0.115/0.510) | 0.150 | 0.733 |

Reading these:

- **The two Inundate surfaces agree.** At its default 10 s, the explicit surface is as close to the 0.5 s reference as the implicit default is, and it converges as the sync step falls (plane_h5: 0.025, 0.012, 0.004 m at 10, 5, 2 s). Both share the largest single error, 0.176 m at M1, which is the manhole's first surcharge sampled at a 10 s step.
- **The explicit surface is local inertial; the reference has full momentum.** The two models give nearly the same manhole depths here, which says advection matters little on this sheet flow. It may matter elsewhere; adding it is open (design Section 1).
- **OpenSWMM differs from both** by 0.15 to 0.32 m RMS, much more than the two Inundate surfaces differ from each other. That is the model difference the small-model thread is chasing (M4/M5 drain-in), not a property of either Inundate surface.
- **Mass.** Every explicit run balances: total absolute step mass error at most 2 × 10⁻⁸ m³ over the hour (the network step's solver tolerance; the surface's transfers are exact).

### Coupling without islands

The first version put only the cells that links touch into the network step (`--island-area 0`). At 5 s sync steps, its worst manhole RMS difference from the reference was 0.019, 0.109 and 0.303 m on plane_h20, h10 and h5: the error grew as the cells shrank, because a surcharging manhole could raise only its own cell within the step (0.3 m³/s over 5 s is 0.2 m on a 7 m² cell). Islands of two or more rings bring it to 0.015, 0.020 and 0.012 m. One ring did not help (0.037 m on plane_h20, 0.095 m on plane_h10). With island areas of 300 and 1,000 m², plane_h10 gave 0.020 and 0.013 m and plane_h5 0.012 and 0.013 m; the default is 300 m². The islands cost time: on plane_h5 at 5 s, 3.0 s with them against 2.0 s without.

## Commands

```
cargo build --release -p inundate-cli
cd crates/inundate-io/tests/decks/small1d2d/plane_h5/inundate   # a copy, outside the repository
inundate couple coupling.json --threads 1 --dt-max 0.5 --out ref05.csv               # reference
inundate couple coupling.json --threads 1 --out implicit.csv
inundate couple coupling.json --threads 1 --explicit-surface --dt-max 5 --out explicit.csv
python3 -c "import openswmm.engine as e; e.run('../plane_h5.inp', '../plane_h5.rpt', '../plane_h5.out')"
python3 scripts/small1d2d/compare.py ref05.csv implicit.csv explicit.csv --openswmm ../plane_h5.out
```

## Next

1. Surface step: bounds checks on shared arrays are about a seventh of the surface's instructions (Update 7's profile); the per-cycle planning still scans every face and cell.
2. The network step (with its islands) is the largest serial part; PR 140 cut it by 31 %.
3. A faster results writer: Update 6 formats the fixed text once; the depths and velocities (`{:.12}`, which falls back to the slow exact algorithm for many values) remain.
4. A1F-010 (dry-bed dam break): the front is 58.8 m behind; the implicit surface fails it too.

## Update 11: the default for coupled runs (2026-12-15)

Scott chose to make the explicit surface the default for `inundate couple` after the accuracy check above (spec Section 12, decision 9). `--implicit-surface` runs the implicit surface, whose results are unchanged; `--explicit-surface` is still accepted. The Benchmark1D2D gate in CI now scores the default (explicit) run in full and the implicit one with `COUPLE_FLAGS=--implicit-surface`. `scripts/small1d2d/bench.py`, `inlet_probe.py` and `exchange_probe.py` pass `--implicit-surface` where they ran the implicit surface before, so their recorded results stand. The library's `CoupledModel` still defaults to the implicit surface, so the Rust tests are unchanged.

## Update 12: the surface step first, with the network step's cells held (2026-12-15)

The accuracy check above traced the explicit surface's 4 to 8 cm cell-depth differences to the order of the split: the network step, then the surface step, with the report after the second. Each sync step now runs the surface step first, with the network step's cells (islands, link cells, outflow-point cells) held at their levels; the water their faces and rain bring them is counted and handed to the network step as a source (design Section 3, spec 4.5). The network step's outflow limiter now counts a negative source against the volume's water (spec 4.2); the implicit surface's output is byte-identical to main's on plane_h10, plane_h5 and plane_h5 with `--inlet-footprint` (4 threads), so no implicit run had one.

Same grids and runs as the accuracy check, branch `explicit-island-bias` against main `bcac580`; `scripts/small1d2d/accuracy.py`. "Before" is main's explicit surface, "after" this change, both at default steps, 4 threads.

**Against the implicit surface at 0.5 s steps (the reference):**

| grid | run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) | wet cells diff (most) |
| :--- | :--- | ---: | ---: | ---: | ---: |
| h20 | before | 0.004 | 0.025 / 0.176 | 0.0016 / 0.038 | 46 of 722 |
| h20 | after | 0.001 | 0.049 / 0.327 | 0.0003 / 0.008 | 46 |
| h10 | before | 0.009 | 0.029 / 0.214 | 0.0015 / 0.050 | 127 of 3,042 |
| h10 | after | 0.000 | 0.024 / 0.176 | 0.0002 / 0.012 | 125 |
| h5 | before | 0.039 | 0.024 / 0.176 | 0.0012 / 0.052 | 226 of 11,250 |
| h5 | after | 0.023 | 0.024 / 0.176 | 0.0001 / 0.012 | 227 |

The largest cell difference falls from 4 to 5 cm to about 1 cm, and the cell RMS to the implicit surface's own at its default steps (0.1 to 0.6 mm, accuracy check). Manhole errors are the same order as before, and as the implicit surface's at its default steps (h20: 0.049 / 0.365). On plane_h5's deck with `--inlet-footprint` (f5), against the implicit surface at default steps: cell max 0.052 → 0.008 m, manhole worst RMS 0.021 → 0.012 m.

**At 0.5 s steps the split matches the reference.** Run at the reference's own steps (`--dt-max 0.5`), the explicit surface sits within 3 to 7 mm RMS of it on manholes (worst max 0.046 m on h20) and within 3 to 6 mm on every cell, on all three grids.

**The 1.3 m grid (h2): default steps are in the wrong regime, for both surfaces.** The implicit surface at 0.5 s steps took 822 s (4 threads). Its M4 and M5 peaks are 0.970 and 1.090 m; at default steps (about 1.3 s, Courant-limited) the implicit surface gives 1.499 and 1.470 m, main's explicit 1.477 and 1.450, this change 1.480 and 1.451. The explicit surface at `--dt-max` 1, 0.5 and 0.25 s gives M4 peaks of 1.480, 0.972 and 0.972 m: a jump between 1 and 0.5 s, not a gradual convergence. In the runs at 1 s, M3's intake runs about 13 % higher from t ≈ 1,140 s, M3 fills to its rim sooner and takes less, more street water reaches M4, and the surcharged pipes downstream back up into M3's outlet pipe (P3 carries 0.38 instead of 0.42 m³/s), which holds M3 full: a feedback with two outcomes, and the step decides which. At 0.5 s steps this change matches the reference to 0.002 m RMS on manholes and 0.003 m on cells. So the 0.3 to 0.5 m that the symmetric split's M4 peak differed from the implicit surface on this grid (section above) was the implicit surface's step error, not the symmetric split's: the symmetric split's peaks (0.980 and 1.097 m) are the reference's. Why a 1 s step tips M3's intake is not yet known; it is the next thing to look at, since it affects both surfaces at default steps. (Found and fixed the same day: the explicit-outflow limiter tripped on M3's nearly dry gully cell; `docs/results/surface-limiter.md`.)

**Speed.** One thread, best of 3, idle 4-CPU VM, same session: plane_h10 0.52 s before, 0.50 s after; plane_h5 3.39 s before, 3.33 s after. No measurable cost.

## Update 13: held cells move within the surface step (2026-12-15)

After Update 12, Benchmark1D2D A12-011 (a flat 30 m yard, 1 m cells, n 0.02, 0.3 m deep at the start, draining through one manhole) passed under the explicit surface, but its yard never settled: grid-scale waves grew from the edge of the manhole's island and the cell depths at 7,200 s ranged 0.043 to 0.066 m, where the implicit surface is flat at 0.0532 m. The final level's error was +0.008 m against a tolerance of 0.01, and the run took 2,174 network steps, nearly all Courant-limited by the waves in the island. Main before Update 12 (`bcac580`) was flat at 0.0534 to 0.0537 m from 1,800 s on. Shorter sync steps calmed it (`--dt-max 1`: 0.053 to 0.054 m at 7,200 s) and longer ones made it worse (`--dt-max 2`; `--local-inertial`, whose sync steps are 10 s), and so did smaller islands (`--island-area` 0 and 100); an island covering the whole yard (1,000 m²) was flat. That is the signature of a Dirichlet–Neumann partitioned coupling: the surface step saw the island's level fixed for a whole sync step that the network step was about to change.

Held cells are now stepped within the surface step, with the network step's own rate of change of their water over the last sync step (their exchange with the node, and their island's inner faces) as an extra source, and put back at its end (design Section 3, spec 4.5). The water counted for the network step leaves out the extra source, so the split conserves mass as before (A12-011 imbalance 3.6e-11 m³ of 270 m³).

**A12-011, cell depth range (m):**

| run | 60 s | 600 s | 1,800 s | 3,600 s | 7,200 s |
| :--- | ---: | ---: | ---: | ---: | ---: |
| main `4111600` (held still) | 0.201–0.426 | 0.137–0.280 | 0.062–0.119 | 0.048–0.084 | 0.043–0.066 |
| held cells move, no extra source | 0.273–0.304 | 0.172–0.211 | 0.085–0.094 | 0.062–0.063 | 0.0534–0.0537 |
| this change | 0.276–0.298 | 0.178–0.187 | 0.085–0.086 | 0.0614–0.0616 | 0.0532–0.0532 |
| implicit surface | 0.281–0.285 | 0.178–0.186 | 0.085–0.086 | 0.0614–0.0615 | 0.0532–0.0532 |

The gate's A12-011 final-level error is now 0.0032 m under both surfaces (the explicit one was 0.0080), and the run takes 882 network steps (329 Courant-limited) instead of 2,174.

**Small models, against the implicit surface at 0.5 s steps** (`scripts/small1d2d/accuracy.py`, default steps, 4 threads; "held still" is main `4111600`):

| grid | run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) |
| :--- | :--- | ---: | ---: | ---: |
| h20 | held still | 0.001 | 0.050 / 0.327 | 0.0003 / 0.008 |
| h20 | moving, no extra source | 0.003 | 0.075 / 0.450 | 0.0009 / 0.028 |
| h20 | this change | 0.001 | 0.048 / 0.338 | 0.0003 / 0.008 |
| h10 | held still | 0.000 | 0.025 / 0.176 | 0.0002 / 0.009 |
| h10 | moving, no extra source | 0.004 | 0.040 / 0.198 | 0.0010 / 0.037 |
| h10 | this change | 0.000 | 0.025 / 0.176 | 0.0002 / 0.008 |
| h5 | held still | 0.001 | 0.024 / 0.176 | 0.0001 / 0.012 |
| h5 | moving, no extra source | 0.022 | 0.024 / 0.176 | 0.0005 / 0.027 |
| h5 | this change | 0.001 | 0.024 / 0.176 | 0.0001 / 0.012 |
| h2 | held still | 0.002 | 0.024 / 0.176 | 0.0001 / 0.013 |
| h2 | moving, no extra source | 0.023 | 0.025 / 0.176 | 0.0004 / 0.020 |
| h2 | this change | 0.007 | 0.024 / 0.176 | 0.0001 / 0.013 |

Moving held cells with the surface step's fluxes alone was stable but left the island too high within the step (no manhole sink), which cost 2 cm of manhole peak on h5 and h2. With the extra source the accuracy is that of the held-still form; the h2 peak differs from the reference by 7 mm instead of 2. Results are the same bit for bit at 1 and 4 threads (h5).

**Also tried, on A12-011, and dropped:** de Almeida et al. (2012) flow smoothing with weight 0.9 (0.048–0.063 m at 7,200 s) and 0.7 (0.049–0.057 m); held levels extrapolated at the network step's last rate (worse than main); one level for a whole island (0.042–0.071 m).

**Gate** (local, benchmark1d2d `ee4ac22`): 13/13 expected passes for both surfaces. **Speed** (1 thread, best of 3, same session, alternating): plane_h10 0.507/0.515 s main, 0.522/0.529 s this change; plane_h5 3.30/3.40 s main, 3.28/3.34 s this change. No measurable cost.

## Update 14: the velocity is the state (2026-12-16)

The Benchmark1D2D audit (`docs/results/benchmark1d2d-audit.md`) found the explicit surface far off on Ritter's dry-bed dam break (A1F-010), hidden because the gate lists that case as a known failure for its convergence verdict. The wet front stalled 200 m short. Cause: each face update took the discharge `Q^k` as the state and divided it by the face's current area. At a front a face deepens quickly, so its old discharge over the new area is a much lower speed, and every update slowed the front again: one tier (`--lts-levels 1`, more updates) put the front at 1,028 m, four tiers at 1,164 m, against the exact 1,376 m. Turning advection off (`--local-inertial`) gave 1,094 m; shorter sync steps or a lower surface CFL changed little.

**Change.** A face's inertia now carries its last velocity, as on the implicit surface (spec 4.3): `P = us A − δt A a_u − g A δt Δη / L`, with `us = Q / A` at the area of the face's last update (the value its neighbours' advection already reads). A face with no velocity yet (a film under `SD_FILM_DEPTH`, or a face just set by the network step or the driver) keeps its discharge. `--local-inertial` is unchanged. The run stays deterministic at any thread count: both blocks of a shared face read the same `us`.

**A1F-010** (finest grid, 1.25 m; benchmark1d2d `ee4ac22`):

| run | front at 60 s (m) | depth at the dam (m, exact 0.4444) | volume-front error (m, limit 9.8) | front-position error (m) | order (90 % interval) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| explicit, main `037da2b` | 1,164 | 0.470 | −82.76 | 193.6 | 0.05 (−0.02 to 0.13) |
| explicit, this change | 1,362 | 0.4448 | −0.63 | 3.85 | 0.77 (0.75 to 0.79) |
| implicit surface | 1,326 | 0.4453 | −2.37 | 32.4 | 0.79 (0.72 to 0.86) |

The exact front is at 1,376 m. A1F-010 stays a known failure under both surfaces: the scorer wants an order whose interval reaches 0.8.

**Every other gate number** (both runs 13/13) moves at round-off or below: A1F-040 L1_Q 5.4e-7 → 9.5e-10 m²/s, L1_h 5.1697e-4 → 5.1706e-4 m; A1F-001 L1_h 1.1396e-4 → 1.1464e-4 m, order 1.036 → 1.034; A2A-010 depth L1 1.4506e-4 → 1.4583e-4 m, order 1.025 → 1.023; A12-011 final level 0.003226 → 0.003230 m, discharged volume −1.3393 → −1.3395 %; A12-012 surface-empty 3.85e-4 → 3.77e-4 m; A12-010 changes in the ninth decimal. The implicit run is byte-identical.

**Small models** (`scripts/small1d2d/accuracy.py`, default steps, against the implicit surface at 0.5 s):

| grid | run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) |
| :--- | :--- | ---: | ---: | ---: |
| h20 | main | 0.001 | 0.048 / 0.338 | 0.0003 / 0.008 |
| h20 | this change | 0.001 | 0.042 / 0.303 | 0.0003 / 0.011 |
| h10 | main | 0.000 | 0.025 / 0.176 | 0.0002 / 0.008 |
| h10 | this change | 0.000 | 0.025 / 0.176 | 0.0002 / 0.008 |

Speed was not timed: the change adds one load and one multiply per face update.

## Update 15: faces to a fixed head take the ghost cell's length for their stable step (2026-12-16)

Found while adding Benchmark1D2D's EA test 1 (A2C-EA1: a level that rises at the west edge, holds for 10 h and falls). On the explicit surface the edge cells swung ±2 cm while the level was held; the implicit surface held them at the level exactly. A flat basin started 1 cm below a held level (`step.json`: EA1's terrain, 10 m cells, sync steps of 10 s) showed it alone: its second column of cells swung with an amplitude that grew over 10 minutes, to 0.042 m (range after 300 s). Main before this change and after Update 14 both did it, so it is not new.

| run | range at x = 15 m after 300 s (m) |
| :--- | ---: |
| default (four tiers) | 0.042 |
| `--local-inertial` | 0.502 |
| `--lts-levels 1` | 0.0024 |
| `--dt-max 1` | 0.0024 |
| `--surface-cfl 0.3` | 0.015 |
| this change | 0.0028 |

A face to a fixed head is half a cell long, so its limit put the edge cells one tier below their neighbours, and that tier interface beside a held level grew the oscillation. Its stable step is now taken over twice its length, the distance to a ghost cell beyond the edge (design Section 2, with the bound that keeps the face itself stable). The face's own length in its momentum equation is unchanged.

**Gate** (benchmark1d2d `ee4ac22`, explicit): 15/15 with EA1 and EA2. Changes from this alone: A1F-001 L1_h 1.14641e-4 → 1.14679e-4 m; A1F-040 L1_Q 9.5e-10 → 1.6e-6 m²/s, L1_h 5.1706e-4 → 5.1741e-4 m; A1F-042 L1_h 0.00275 → 0.00294 m (limit 0.005), order 0.54 → 0.47; A2A-010 depth L1 1.45828e-4 → 1.45830e-4 m. The implicit surface is unchanged.

**EA1** (explicit; implicit in brackets): pond level error at P1 0.0016 m (0.0045), at P2 −0.0003 m (0.0045), peak level 0.0046 m (0.0018), against 0.02 m limits. Range of the edge cell's level during the hold: 0.0032 m (0.0000). 2.8 s wall (6.6 s).

## Update 16: tiers by wave reach; films (2026-12-16)

Found on Stoker's wet-bed dam break (Benchmark1D2D A1F-011, added to the gate in PR 177 for accuracy only). With four tiers the plateau behind the shock stood at 0.438 m ± 0.02 against the exact 0.396 m; one to three tiers, or a short sync step, came close to it, and the error did not fall with the cell size (order 0.01). Each cell took the highest tier its own limit allowed, no more than one above a neighbour, so cells two and three rings ahead of the shock stepped at up to four times the step the shock could cross them in.

**Change.** A cell takes no higher tier than any cell whose wave can reach it within a cycle: within `⌈α 2^{M−1−m}⌉` rings (at most 14) of a cell of tier `m` (design Section 2, with how the sweeps find it). The one-ring smoothing follows. The tiers' sweeps start from the cells below the top tier only, so a dry or slow grid costs little planning.

**Films.** The new tiers put a film's faces in tier 0 often enough to show two faults on A1F-010 (frictionless bed): on a film so thin that `A R^{4/3}` underflowed, friction's `0/0` made a NaN that took the cell's water out of the run (5 % of the volume with `--lts-levels 1`, on main too), and once that was fixed the film's `Q / A` set a speed limit near 0 and the run stopped advancing. A face with `n = 0` now has no friction term, one whose friction term underflows is held at rest, and a film sets no speed limit (design Section 1). With one tier A1F-010 now ends with its 1,250.000000 m³.

**Gate** (benchmark1d2d `ee4ac22`, explicit; 15/15, the implicit run unchanged):

| case | measure | before | this change |
| :--- | :--- | ---: | ---: |
| A1F-011 (1.25 m) | L1 depth (m) | 0.0038 | 0.00085 |
| A1F-011 | order | 0.01 | 0.64 |
| A1F-010 (1.25 m) | volume-front error (m, limit 9.8) | −0.63 | +2.66 |
| A1F-010 | front-position error (m) | 3.85 | 15.1 |
| A1F-010 | order (90 % interval) | 0.77 | 0.87 (0.69 to 1.05) |
| A1F-042 (0.05 m) | L1 depth (m, limit 0.005) / order | 0.00294 / 0.47 | 0.00272 / 0.53 |
| A2C-EA1 | P1 / P2 / peak level error (m, limit 0.02) | 0.0016 / −0.0003 / 0.0046 | 0.0045 / 0.0046 / 0.0019 |
| A12-012 | surface left (m) | 3.77e-4 | 4.06e-4 |

EA1 now reads as the implicit surface does (0.0045 / 0.0045 / 0.0018). A1F-010's order interval now reaches 0.8, but the scorer still calls its convergence inconclusive, so it stays in the gate for accuracy only. A1F-001, A2A-010 and A12-011 move in the fifth significant figure or below.

**Small models** (`scripts/small1d2d/accuracy.py`, default steps, against the implicit surface at 0.5 s):

| grid | run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) |
| :--- | :--- | ---: | ---: | ---: |
| h20 | main | 0.001 | 0.042 / 0.303 | 0.0003 / 0.011 |
| h20 | this change | 0.001 | 0.044 / 0.298 | 0.0003 / 0.008 |
| h10 | main | 0.000 | 0.025 / 0.176 | 0.0002 / 0.008 |
| h10 | this change | 0.000 | 0.024 / 0.176 | 0.0002 / 0.008 |

**Cost** (callgrind instructions, 1 thread, deterministic; wall times on this VM swing ±15 %):

| model | face updates, main → this change | instructions, main → this change |
| :--- | ---: | ---: |
| plane_h20 | 776,003 → 842,465 (+8.6 %) | 1.374e9 → 1.506e9 (+9.6 %) |
| plane_h10 | 4,170,568 → 4,648,788 (+11.5 %) | 5.111e9 → 5.940e9 (+16.2 %) |
| plane_h5 | 27,197,840 → 28,523,270 (+4.9 %) | 31.93e9 → 35.11e9 (+10.0 %) |

Updates over their stable step fell on all three (h5: 176 → 40). A first version visited every cell in every reach sweep, with a loop over the tiers per neighbour: +34 % on h10. Packing the distances four bits a tier with lane-wise minimum and seeding the sweeps from the cells below the top tier brought it to +16 %, of which the extra face updates are most. The two versions give byte-identical output on plane_h10.

# Stage 1b: EPA SWMM's node storage on B-EXTRAN-001 (research)

**Question (owner, 2026-12-09):** before porting EPA SWMM 5's node storage into `--swmm5`, measure how much each part of it closes the remaining B-EXTRAN-001 gap.

**Inputs.**
- Inundate `main` at 51d13ce, run with `--swmm5`, plus the uncommitted experiment patch [`patches/swmm5-node-storage-experiment.diff`](patches/swmm5-node-storage-experiment.diff). The patch switches each variant on with an environment variable and changes only the node volume functions that `inundate-io` builds.
- EPA SWMM 5.2.4 (swmm-toolkit 0.17.0), run on the same file with `REPORT_STEP 0:00:30`.
- The case's own 900 s scoring (Benchmark1D2D `score B-EXTRAN-001`).

## What EPA SWMM does (`dwflow.c`, `findSurfArea`; `dynwave.c`, `setNodeDepth`; public domain)

A node's depth changes by `dV / A_s`. The surface area `A_s` is the node's own (at least `MIN_SURFAREA`) plus a share of each attached conduit's surface. The share is set each step by the conduit's flow class:
- **Subcritical:** `(w₁ + w_mid) L / 4` to the upstream node and `(w_mid + w₂) L / 4` to the downstream one. The widths are taken at the conduit's end and mid depths, not at the node's level.
- **Critical end:** the whole conduit, `(w + w_mid) L / 2`, goes to the other node.

Closed conduits keep the width they have at 96 % of full depth (`CrownCutoff`), so a node does not lose its conduits' surface at their crowns. Above the node's highest crown, EXTRAN surcharge takes over: the depth is found from `Σ dQ/dh`. Up to 1.25 times the crown depth, that is blended with the last free-surface area by `exp(−15 f)`, where `f` is the relative surcharge depth.

## Variants

Each variant is a fixed function of the node's level, so each conserves volume exactly.

| Variant | What the patch does |
| :--- | :--- |
| A | A conduit with a downstream offset gives all its storage to its upstream node (EPA SWMM's critical-end share, held fixed) |
| B | Each closed conduit adds its width at 96 % of full depth times its share of length, from its crown up (crown cutoff, held forever) |
| B + C | As B, with the extra area scaled by `exp(−15 f)` from the node's highest crown up to 1.25 times it, then zero (the surcharge blend) |

## Results

`--swmm5`, B-EXTRAN-001. "30 s" columns compare every node depth and link flow with EPA SWMM at 30 s. The error is the mean absolute difference over the run, as a share of the element's peak.

| Variant | Scored worst peak depth | Scored worst link volume | 30 s mean error, worst element | 30 s mean error, all elements | 30 s worst link volume | 82309 above 10 ft at (EPA SWMM: 1950 s) | Mass error |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| none (`main`) | −2.51 % (81009) | −7.84 % (8060) | 1.70 % (8060) | 0.76 % | 0.71 % (1602) | 1710 s | 2.2e-6 m³ |
| A | −2.51 % (81009) | −5.67 % (8060) | 2.56 % (8060) | 0.85 % | 0.69 % (1602) | 1560 s | — |
| B | −2.51 % (81009) | +17.7 % (8060) | 12.2 % (80608) | 5.48 % | 24.3 % (8060) | 2820 s | — |
| **B + C** | **−2.51 % (81009)** | **−0.53 % (8100)** | **0.87 % (8060)** | **0.35 %** | 1.56 % (8060) | **1950 s** | 2.5e-6 m³ |
| A + B + C | −2.51 % (81009) | −6.64 % (8060) | 1.96 % (8060) | 0.51 % | 1.46 % (8060) | 1770 s | — |

Peaks under B + C, scored at 900 s:
- every node is within 0.25 % of EPA SWMM, except 81009 (−2.51 %) and 81309 (−1.56 %);
- every link is within 0.9 %.

## Findings

1. **The scored volume failure on `main` is mostly sampling.** At 30 s, every link's conveyed volume is within 0.71 % of EPA SWMM's. The case scores volume from 900 s samples. One sample (1800 s) falls inside 82309's surge, which Inundate reaches 240 s early, and that sample makes the −7.8 %.
2. **The crown cutoff with the surcharge blend (B + C) puts the surge on time:** 82309 passes 10 ft at 1950 s in both engines. It halves the 30 s mean error, from 0.76 % to 0.35 %. The scored volume (worst −0.53 %) and every link peak then pass the 1 % gate. Volume is still conserved, because it is a function of level.
   - The crown cutoff alone (B) is wrong. Holding the frozen area at every depth above the crown gives a surcharged node far too much storage.
   - The blend (C) is what limits it, as EPA SWMM's surcharge rule does.
3. **The critical-end share held fixed (A) makes things worse,** alone or with B + C. EPA SWMM gives 8060's whole surface to 80608 only while 82309 is below 8060's offset end, which is the early part of the run. Held for the whole run, it delays nothing that matters and moves the surge earlier. Doing what EPA SWMM does here needs a share that changes with the flow class each step, so the stored volume would no longer be a function of level alone.
4. **The remaining failure, 81009 (−2.5 %) and 81309 (−1.6 %), is at the dry-started head of the 8100 branch,** and no variant moves it.
   - 81009 is 3 to 5 % shallower than in EPA SWMM throughout the rise, with almost the same flow in 8100.
   - That points to more storage at 81009 in Inundate. Inundate stores half of 8100 as a level pool at the node's level (`w(y₁) L/2`). EPA SWMM uses `(w₁ + w_mid) L/4`, with `w_mid` at the mean of the two end depths, which is smaller while 81309 is shallow.
   - Scaling that half-volume by a fixed factor (0.75, 0.6, 0.5) moves the peak (−0.55 %, +0.39 %, +0.99 %) but distorts the rise, so a fixed share is not the mechanism.
   - Matching it needs EPA SWMM's width averaging, which depends on the far end's depth. Like A, that is not a function of the node's level.

## Recommendation

- **Port B + C into `--swmm5`**, as a volume function of level: the 96 % crown width from each closed conduit's crown, faded by EPA SWMM's `exp(−15 f)` up to 1.25 times the node's highest crown. It keeps `--swmm5` exactly conservative. It fixes the surge timing, and on this case it brings the scored volume and every link peak within the gate.
  - It is an approximation of EPA SWMM's surcharge rule, which solves the surcharged depth from `Σ dQ/dh`, not from an area. The spec should say so.
- **Do not port A.**
- **Record EPA SWMM's width-averaged, class-dependent conduit storage as an intended difference.** It is not a function of level, so it cannot conserve volume. It is the only cause found for the 81009 and 81309 peak differences (−2.5 % and −1.6 %). Porting it would mean a non-conservative surface-area update in `--swmm5`. That is a separate decision.
- **Raise with the benchmark:** volume scored from 900 s samples can turn a timing shift of a few minutes into a several-percent volume error. A finer report step, or the solver's own cumulative link volumes, would measure conveyance, which is what the criterion is meant to measure.

## Reproducing

```
git apply docs/results/patches/swmm5-node-storage-experiment.diff
cargo build --release -p inundate-cli
EXP_B=1 EXP_C=1 target/release/inundate run network.inp --swmm5 --out results.csv   # A: EXP_A=1
```

For the 30 s runs, set `REPORT_STEP 0:00:30` in a copy of the file, and run EPA SWMM 5.2.4 on that copy through `swmm.toolkit.solver.swmm_run`.

## Decision (owner, 2026-12-09)

None of the variants is ported. The owner's aim is the strongest engine rather than the closest copy of EPA SWMM. `--swmm5` is frozen as it is in `main`, in its own module, with the differences above recorded in spec 8 as intended. The surge transition at a junction that pressurises is to be tested against an analytic or laboratory reference, not against EPA SWMM.

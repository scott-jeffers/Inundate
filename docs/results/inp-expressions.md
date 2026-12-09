# EPA SWMM named variables, expressions and the remaining premises

Inundate now reads the rest of EPA SWMM 5's control-rule premises (spec 6.2 and 8):
- named variables (`VARIABLE`) and math expressions (`EXPRESSION`);
- node `VOLUME` and `MAXDEPTH`;
- link `DEPTH`;
- conduit `VELOCITY`, `FULLFLOW`, `FULLDEPTH`, `LENGTH` and `SLOPE`.

Only rain gage premises are still refused. This file records how these were checked against EPA SWMM 5.2.4.

- **Inundate:** the `inp-expressions` branch, at the commit that last changed this file; release build.
- **EPA SWMM:** 5.2.4 through swmm-toolkit 0.17.0 (`scripts/swmm_reference.py report`). Its own geometry functions come from the `v5.2.4` source, built with `scripts/swmm_flow_depths.c`.
- **Deck:** `crates/inundate-io/tests/swmm/expressions.inp` runs for 12 hours with 5 s routing steps and no inflow.
  - **Storage units:** SA (100 ft invert, 6 ft deep at the start) and SB (98 ft, 2 ft deep) are cylinders 500 ft across.
  - **Links between the storage units:** C1 runs from SA to SB (`CIRCULAR` 1.5 ft, 400 ft, 1 ft offset at SB). C2 runs from SB to SA (2 ft, 300 ft, adverse, so EPA SWMM reverses it).
  - **SA's other links:** C3 runs to the free outfall O6 (1 ft, 200 ft, 0.5 ft offsets at both ends, so it falls freely). SA also drains through a side orifice OR1, a transverse weir W1 and a head outlet RT.
  - **J1:** C4 runs from SB to junction J1 and C5 from J1 to an outfall. C4 enters J1 1 ft up, so J1's full depth is raised from 1 ft to C4's crown, 2.5 ft.
  - **Named variables:**
    - SA's and J1's volume;
    - the simulation time;
    - C2's slope, full depth and full flow;
    - J1's and O2's full depth;
    - C1's length.
  - **Six expressions:**
    - `SQRT(VS)/10`
    - `SL2*1000`
    - `MDJ + MDO`
    - `LEN1/100 + FD2 + FF2/10`
    - `VJ + 0.5*STEP(T - 0.125)`
    - `ABS(SIN(T*24*3.14159265/12))`
  - **Probes:** 17 probes read one premise each. Probe `k` is a 4,000 ft cylinder that starts 4 ft deep and drains through outlet `Rk` (`10 h^0.5` cfs) to its own outfall. Rule `Ak` sets `Rk` by a curve of the premise, mapped linearly onto settings from 0.2 to 1. The premise's value at `t` is then `R`'s flow over `10 √h`, mapped back through that curve.
  - **Rule B** compares SA's depth with a named variable (J1's full depth) to set W1 to 0.5 or 1. So W1's depth, which a probe reads, is that of a weir that rules have set.
- **Tests:** these are in `crates/inundate-io/tests/inp_swmm.rs`.
  - `premises_read_epa_swmm_state_as_epa_swmm_does` gives Inundate's controls EPA SWMM's own state and compares the settings (below). It reads `expressions.state.csv`.
  - `expressions_run_as_in_epa_swmm` checks a full run. It reads `expressions.report.csv`.
  - The parser is tested in `crates/inundate-io/src/mathexpr.rs` (`grammar_and_quirks_follow_epa_swmm`). The refusals, the prefix rule and a pump curve above 1 are tested in `crates/inundate-io/src/controls.rs`.

## Premises on EPA SWMM's own state

The two engines' hydraulics differ on this deck: SA by up to 0.13 ft and C2 by up to 3.1 cfs of 31.5 (see the full run below). So a probe's flow in a full run tests the premise and the hydraulics together. The test separates them.

EPA SWMM evaluates the rules for the step that ends at `t` on its state at the end of the step before, `t − 5 s` (`routing.c`). A run of the deck that reports every 5 s gives that state: SA's, SB's and J1's depths and C1 to C5's flows. It also gives each probe's flow and depth at `t`, and so the setting EPA SWMM applied.

`expressions.state.csv` keeps these values at every 600 s. The test sets Inundate's state to EPA SWMM's at `t − 5 s`. It then applies Inundate's controls at `t − 5 s` and compares each probe outlet's setting with EPA SWMM's. Before the first sample, the controls are applied once at the start. That sets W1 by rule B, as EPA SWMM's first step does.

Over the 71 times from 600 s to 42,600 s, the worst difference is:

| Probe | Premise | Setting | In the premise's units |
| :--- | :--- | :--- | :--- |
| 1 | `SQRT(SA volume)/10`, a named variable in an expression | 2.1e-7 | 5.3e-5 |
| 5 | C1 `FULLFLOW` | 1.1e-7 | 2.8e-6 cfs |
| 6 | `C2 SLOPE × 1000` (adverse, reversed) | 3.0e-7 | 3.8e-6 |
| 7 | J1 `MAXDEPTH` + O2 `MAXDEPTH` | 1.9e-7 | 2.3e-6 ft |
| 8 | C1 `LENGTH`/100 + C2 `FULLDEPTH` + C2 `FULLFLOW`/10 | 3.9e-7 | 4.8e-6 |
| 9 | W1 `DEPTH`, at the setting rule B gave it | 7.6e-8 | 3.8e-7 ft |
| 10 | OR1 `DEPTH` | 5.5e-7 | 6.9e-7 ft |
| 11 | RT `DEPTH` | 1.8e-7 | 2.2e-6 ft |
| 12 | J1 `VOLUME` + `0.5 STEP(T − 0.125)` | 2.0e-7 | 2.6e-7 |
| 13 | `ABS(SIN(T·24·π/12))` | 5.2e-7 | 6.5e-7 |
| 16 | C2 `DEPTH` (both ends wet) | 5.6e-7 | 1.4e-6 ft |
| 17 | SB `VOLUME` | 3.2e-7 | 0.40 ft³ of 400,000 |
| 2 | C1 `DEPTH` | 4.9e-4 | 9.2e-4 ft |
| 3 | C1 `VELOCITY` | 2.8e-4 | 0.0035 ft/s |
| 4 | C2 `VELOCITY` | 6.6e-5 | 0.0016 ft/s |
| 14 | C3 `DEPTH` (free fall into O6) | 0.025 | 0.031 ft |
| 15 | C3 `VELOCITY` | 0.0030 | 0.074 ft/s |

The first twelve agree to EPA SWMM's single-precision results (1e-6 or better in the setting). The test holds them to 1e-6.

The last five differ, and the difference is in geometry, not in the premises. EPA SWMM computes critical depth, normal depth and a circle's area its own way, and Inundate uses exact ones (spec 3.3):
- **Critical depth:** EPA SWMM interpolates linearly over 25 increments of the full depth (`xsect.c`, `getYcritEnum`).
- **Normal depth:** above a conduit's largest Manning flow, EPA SWMM's normal depth is the full depth (`link_getYnorm`, `xsect_getAofS`). Inundate's is the depth that carries that largest flow, 0.938 of a circle's diameter.
- **Circle area:** EPA SWMM's comes from its 51-entry table.

`scripts/check_conduit_premises.py` recomputes the five premises from the same EPA SWMM state with EPA SWMM's formula. It does this twice: once with EPA SWMM's own functions (built from its source by `scripts/swmm_flow_depths.c`), and once with exact ones:

| Conduit | EPA SWMM's functions: depth, velocity | Exact functions: depth, velocity |
| :--- | :--- | :--- |
| C1 | 6.5e-6 ft, 1.2e-5 ft/s | 8.3e-4 ft, 0.0032 ft/s |
| C2 | 1.3e-6 ft, 1.3e-5 ft/s | 1.3e-6 ft, 0.0016 ft/s |
| C3 | 0.018 ft (at 1,200 s only; elsewhere 1.0e-5), 0.035 ft/s | 0.031 ft, 0.074 ft/s |

With EPA SWMM's functions, the formula reproduces EPA SWMM's values. With exact ones, it gives the differences the test finds. The single C3 exception is at 1,200 s:
- C3 carries 6.22 cfs there.
- EPA SWMM's critical depth for this 1 ft pipe jumps from 0.959 ft to 1 ft between 6.15 and 6.2 cfs.
- EPA SWMM takes the depth with its previous iteration's flow, which its results do not record.

The test bounds these five probes at their measured differences: 1e-3, 5e-4, 1e-4, 0.03 and 4e-3 in the setting.

**End time.** The 43,200 s sample is left out. EPA SWMM's results at its end time do not follow the setting its last step applied. For the time probe, the implied value is 1.6e-4 against 3.6e-4 from the formula. Run to 43,210 s, EPA SWMM's 43,200 s results follow the formula (3.63566e-4 against 3.63541e-4), and its 43,210 s results do not. So the effect belongs to the last report, not to the time.

Commands:

```
sed 's/^REPORT_STEP 00:05:00/REPORT_STEP 00:00:05/' crates/inundate-io/tests/swmm/expressions.inp > fine.inp
python scripts/swmm_reference.py report fine.inp fine.csv
awk -F, 'NR==1 || (($1%600==0) && $2 ~ /^(R[0-9]+|P[0-9]+)$/) || (($1%600==595) && $2 ~ /^(SA|SB|J1|C[1-5])$/)' fine.csv > expressions.state.csv
# S = the src/solver folder of EPA SWMM v5.2.4
gcc -O2 -I$S -I$S/include -o swmm_flow_depths scripts/swmm_flow_depths.c $S/*.c -lm
python scripts/check_conduit_premises.py fine.csv ./swmm_flow_depths
```

## Full run

Command: `inundate run expressions.inp --dt-max 5`.
- **Inundate:** 8,640 steps. The sum of the steps' absolute mass errors was 5.4e-5 m³, against 269,848 m³ that left the storage units.
- **EPA SWMM:** its flow routing continuity error is −0.000 %.
- **Comparison:** both engines' probe flows were compared at every five-minute report time. `expressions.report.csv` keeps EPA SWMM's.

Six probes read premises that do not depend on the flow: 5, 6, 7 and 8 (full flow, slope, full depths and length), 12 (J1's volume is 0 in both engines; the `STEP` turns on at 3 h) and 13 (the time). Their flows agree with EPA SWMM's within 2e-5 cfs at every report time but the last; the test holds them to 5e-5 cfs. The other probes follow each engine's own hydraulics. Those differ on this deck:

| Element | Worst difference | Peak, Inundate / EPA SWMM |
| :--- | :--- | :--- |
| SA, SB | 0.13, 0.16 ft | 5.876 / 5.878, 3.446 / 3.592 ft |
| C1, C2 | 0.79, 3.1 cfs | 12.57 / 12.61, 31.52 / 31.53 cfs |
| C3 (free outfall, 0.5 ft offset) | 2.3 cfs | 7.06 / 6.36 cfs |
| OR1, W1, RT | 0.25, 0.15, 0.60 cfs | 9.58 / 9.59, 16.57 / 16.59, 4.42 / 4.42 cfs |

These are differences in conduit hydraulics between the two engines, which other result notes treat. They are not differences in the controls, which the test above checks on EPA SWMM's own state.

## What the work found

- **A prefix match hides an expression.** EPA SWMM finds a premise's expression or variable by `match`, which is true when the word *starts with* the name. Ignoring that, a first version of the deck named an expression `EVJ` after one named `EV`. Its probe then read `EV` in both engines; this was confirmed to 7e-7. Inundate keeps the rule, and the deck now uses `XVJ`.
- **Junction volume is 0.** Under dynamic wave routing, EPA SWMM gives a junction no full volume, so `NODE J1 VOLUME` is always 0, and Inundate gives the same.
- **Curve settings an ulp above 1.** A curve that ends at a setting of 1 can interpolate to 1 + 2e-16. EPA SWMM passes that on; Inundate's hydraulics refused it and stopped the run at 3,205 s. Interpolation now stays between the two points' values. A curve or time series that would set an orifice, weir or outlet outside 0 to 1 is now refused when the file is read.

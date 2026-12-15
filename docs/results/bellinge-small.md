# Small Bellinge decks: the pipe speed gap, measured without long runs (2026-12-15)

**On a storm hour of the 2012 Bellinge model, `inundate run` now takes 5.8 times as long as EPA SWMM 5.2.4 on the whole network, and 4.2 to 4.9 times as long on sub-networks of 70 and 415 links. Inundate takes between 22 % fewer and 9 % more steps than EPA SWMM, so the gap is the cost of a step. The CUSTOM sections' pressure area, which was integrated by adaptive quadrature, is now in closed form: 6 to 10 % off the wall time, with results changed only by round-off.** The 8x and 50x gaps measured before PRs 152 to 157 no longer hold on these decks.

- **Inundate:** `main` at `bcac580` (PR 168), release build, against this branch.
- **EPA SWMM:** 5.2.4 through `swmm-toolkit` (`swmm_run`: read, route, report and binary output).
- **Data:** DTU Bellinge (CC BY 4.0, doi:10.11583/DTU.c.5029124). The deck is OpenSWMM's 2012 Bellinge example (`bellinge_2012.inp`, rain 28 to 30 June 2012), made Inundate-compatible by `scripts/bellinge/bellinge_decks.py` and `compat.py`: EPA SWMM's own runoff and dry-weather flow as direct node inflows, flap gates on 1 weir and 2 conduits removed, falling outlet ratings replaced by their running maximum. 1,015 conduits (953 circular, 63 `CUSTOM`), 13 weirs, 6 pumps, 7 outlets, 3 orifices, 16 storage units.
- **Machine:** a 4-CPU cloud container, otherwise idle. Each engine ran alone, best of 3 (`scripts/bellinge_small/bench.py`).

## The decks

`scripts/bellinge_small/make_decks.py` cuts a real Bellinge sub-network (a node and everything upstream of it) and a time window out of the compatible deck. Every link that leaves the sub-network keeps its geometry and discharges to a free outfall of its own at its old downstream invert; control rules that name only kept objects are kept. Both engines start with empty pipes. The windows hold the storm's peak (06:20, 5.2 m³/s of total inflow); in EPA SWMM's own run of the whole 6 h deck, 492 conduits surcharge and 58 % of its steps do not converge.

| Deck | Links | Window | EPA SWMM | Inundate (`main`) | Ratio | Steps: Inundate, EPA SWMM |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| `g71f060_2h.inp` (upstream of G71F060) | 70 | 05:30 to 07:30 | 0.050 s | 0.209 s | 4.2x | 941, 1,204 |
| `f74f360_1h.inp` (upstream of outfall F74F360) | 415 | 05:45 to 06:45 | 0.320 s | 1.579 s | 4.9x | 1,011, 1,088 |
| whole network (`ALL`) | 1,044 | 05:45 to 06:45 | 1.096 s | 6.394 s | 5.8x | 1,338, 1,233 |

The two sub-network decks are in `crates/inundate-io/tests/decks/bellinge_small/`; the whole-network hour is made with root `ALL` and is not committed (1.7 MB). EPA SWMM's steps are the window over its mean step. Other sub-networks gave the same ratio: 4.4 to 4.7x upstream of G60U02F (199 links) and G70F030 (145 links).

**Depths.** Against EPA SWMM, the median node's RMS difference is 0.016 m (70 links), 0.024 m (415 links) and 0.042 m (whole network). The largest peak differences (1.4 to 2.9 m) are single 60 s report steps in which EPA SWMM's depth jumps and falls back, for example G71F392: 0.10, 1.48, 0.18 m at 06:19 to 06:21, where Inundate holds 0.08, 0.01, 0.00 m and the two agree to 1 cm on either side.

## Where a step's time goes

A callgrind profile of `f74f360_1h.inp` (non-inlined build, 18.5 × 10⁹ instructions on `main`):

- **Each step solves the network 3.6 times:** 1.82 passes for the pressure area (spec 4.2), each with pass A and, for 65 % of passes, pass B for the free structures (spec 6.1). 593 of the 1,011 steps need a pressure re-solve. A re-solve is triggered by 2.5 conduits on average, mostly small pipes (150 to 300 mm) with a nearly dry upstream end, whose upwind weight `ρ` flips between 1 and about 0.5 from step to step. 23 steps run all 8 passes without meeting the test, on a chain of nearly empty pipes.
- **The Newton iterations are short:** 33,314 group solves took 53,188 linear solves, 1.6 each. The levels solve is 52 % of the run; evaluating volume functions is most of it (circular areas, `CUSTOM` areas), the linear solves 10 %.
- **`CUSTOM` mean areas were 13 % of the run.** `Section::mean_area` integrated a `CUSTOM` section's area by adaptive Gauss–Legendre, which evaluated the polyline's area hundreds of times per call. It is now the exact sum of cubic pieces (spec 3.3), as `IRREGULAR` transects already were.

## Result of the closed form

| Deck | `main` | this branch | Change |
| :--- | ---: | ---: | ---: |
| `g71f060_2h.inp` | 0.209 s | 0.197 s | −6 % |
| `f74f360_1h.inp` | 1.579 s | 1.423 s | −10 % |
| whole network, 1 h | 6.394 s | 5.967 s | −7 % |

Instructions on `f74f360_1h.inp`: 18.50 × 10⁹ → 16.54 × 10⁹ (−11 %). Against `main`, depths and flows move by round-off amplified through the run: 10 cells of 48,900 differ on `f74f360_1h` (at most 1 × 10⁻⁹) and 6 of 16,440 on `g71f060_2h` (3 × 10⁻⁹ m); on the whole network 1,421 of 123,840 differ, the largest by 3.7 × 10⁻⁵ m³/s in one flow. The scores against EPA SWMM above are unchanged to the printed digits. The test `custom_area_integral_matches_quadrature` checks the closed form against adaptive quadrature on three curves (a ledge, a curve that starts above the invert, widening and narrowing pieces) to 10⁻¹² of the full area per metre.

## Tried and not adopted

| Idea | Result |
| :--- | :--- |
| In a pressure re-solve, keep the previous pass's area for every conduit whose area did not move past the tolerance, so groups with no moved conduit pass the Newton test at once | Linear solves −8 %, wall time −2 %, depths up to 0.18 m from `main` on the whole network. Rejected. |
| Predict the first pass's levels by extrapolating the last step's change, in place of the explicit Euler step | Re-solves 593 → 616. Rejected. |
| Judge a conduit by the flow change its area change makes, `θ Δt g ΔĀ Δη / L`, against `3 × 10⁻³ A_full √(g D)` | Counted only: steps needing a re-solve 593 → 416. The drop along a steep pipe makes `Δη` large, so steep shallow pipes still trigger. Not pursued. |

## After the closed form: what the pressure passes cost (2026-12-15, later)

On `main` at `1cb8600` (PR 169), `f74f360_1h.inp`, best of 3. The reference is the same build with the pressure tolerance at 10⁻⁶ of full area and up to 60 passes; depths are compared at every 60 s report.

| Pressure passes | Wall | Node RMS vs reference: median, p99, max | Largest difference |
| :--- | ---: | :--- | ---: |
| up to 8 (spec 4.2, `main`) | 1.44 s | 1.4 × 10⁻⁵, 9.6 × 10⁻⁴, 3.2 × 10⁻³ m | 0.025 m |
| up to 2 | 1.31 s | 1.2 × 10⁻⁴, 9.4 × 10⁻², 0.40 m | 1.21 m |
| 1 (no re-solve) | 0.96 s | 1.1 × 10⁻⁴, 6.4 × 10⁻³, 0.071 m | 0.36 m |

Dropping the re-solve would take a third off the run, but the depths move 7 times as far from the converged solution at the 99th percentile (100 times with two passes), and the pressurization-front test fails (`bellinge-step-cost.md`). It stays. The largest differences are at the G70F11P pump station, whose pumps switch a step earlier or later.

| Also tried | Result |
| :--- | :--- |
| From the second re-solve on, take the pressure levels halfway between the last two passes (damping the 23 steps that cycle to the 8-pass cap) | Re-solves −19 % (`f74f360_1h`) and −7 % (whole network); wall time −6 % and 0 %, within the ±4 % spread of identical builds. The converged solution it reaches differs from the undamped one by 0.65 m at the G70F11P wet well (pump timing). Rejected. |
| Reuse a row's `(V, P, Q)` within a plain Newton solve when its level has not changed (51 % of evaluations repeat the volume's last level, 18 % within one solve) | Bit-identical, wall time +0.4 %, +1.5 %, −0.6 %: no gain. Rejected. |

## Structures in the water-level solve: ordered pass A (2026-12-15, later)

Spec 6.1 solves free structures and depth pumps in two passes: pass A puts each structure's clipped outflow into its source volume's function, and pass B solves again with the volume found in pass A moved as a fixed transfer. Folding the structure laws into one nonlinear solve would make the system non-symmetric and need a new convergence argument, so we first tried a cheaper form. On `f74f360_1h` every pass B transfer (mostly pumps) runs between different solve groups, and the groups form chains. Solving the groups in upstream-to-downstream waves, each wave receiving the flows the waves above it have just found, makes pass B mostly redundant: chains were present in 62 % of passes, and a pass B group whose start already satisfies the residual (pumped wet wells below their beds) is now accepted without iterating.

| `f74f360_1h` | Main (`1cb8600`) | Ordered pass A |
| :--- | ---: | ---: |
| Pass B linear solves | 11,946 | 5,672 |
| Pass A linear solves | ~37,900 | ~37,900 |
| Node depth RMS vs converged reference, median / p99 | 1.43e-5 / 9.58e-4 m | 1.42e-5 / 9.58e-4 m |

Pass A still holds two thirds of the linear solves, so halving pass B saves little. Two alternating best-of-5 timings on an idle 4-CPU container, ordered pass A over main:

| Deck | First | Second |
| :--- | ---: | ---: |
| `g71f060_2h` | 0.969 | 0.968 |
| `f74f360_1h` | 0.996 | 1.026 |
| whole network, 1 h | 0.986 | 1.037 |

Both are within the ±4 % spread of identical builds. Depths moved by at most 6 mm (`g71f060_2h`) from main's. With no measurable gain, the change to the method was not adopted and spec 6.1 is unchanged. The prototype patch is kept outside the repository with the project files.

## Where a step's wall time goes, and exact savings (2026-12-15, later)

Wall-clock timers around each phase (`f74f360_1h`, 1.47 s, one thread), and doubling each volume-function evaluation in the Newton loop to price it:

| Part of the run | Share of wall time |
| :--- | ---: |
| Group solves (plain Newton per connected group) | 41 % |
| of which volume-function geometry (`vpq`, `p`, `q` slopes) | 19 % |
| of which linear solves | 8 % |
| Conduit momentum terms, structures and pass set-up per pass | 17 % |
| Node fluxes at time `n` (critical depth for each conduit) | 12 % |
| Splitting each solve into groups and merging | 10 % |
| Outside the step (time-step control, output, parsing) | 12 % |

No part is large enough to close the gap to EPA SWMM by itself. Two probes bounded the method-level levers: re-solving only the regions whose pressure areas moved would still touch 60 to 84 % of the volumes downstream through structures (100 % when structure flows depend on both ends), and starting each step's Newton iteration from levels extrapolated from the last step saved 9 % of linear solves but 2 to 4 % of group-solve time. Scott chose to stack exact savings instead (2026-12-15):

- A part's `p` and `q` slopes are read together (`VolumeFn::pq_slope`; a shaped conduit or storage unit finds its piece once), a storage unit's `(V, P, Q)` likewise, and each volume's bottom and full plan area are found once per step instead of on every solve (`solve_with_known`). Bit-identical.
- A circle's critical depth by Newton on `ln(q² T) − ln(g A³)` from Straub's (1978) fit: 4.8 evaluations of the circle per call where Newton on `q² T − g A³` took 10.9 (330,991 calls on `f74f360_1h`). The bracket's ends are read only when the iteration reaches them. The root moves by rounding.
- A pressure re-solve reuses each conduit's time-`n` momentum terms (depth weight, friction, advection, Courant number, entrance) from the step's first pass, and the pressure areas the pass test already found at the new levels. Bit-identical (checked by `debug_assert` against recomputing).
- A call that splits into groups no longer lists its whole matrix's entries.

| Deck | Main (`9e48957`) | This | Ratio |
| :--- | ---: | ---: | ---: |
| `g71f060_2h` | 0.199 s | 0.186 s | 0.94 |
| `f74f360_1h` | 1.427 s | 1.349 s | 0.95 |
| whole network, 1 h | 6.055 s | 5.742 s | 0.95 |

Best of 7, alternating, idle 4-CPU container. Depths: `g71f060_2h` and `f74f360_1h` within 2 × 10⁻⁹ m of main at every node and report time (`f74f360_1h` RMS against the converged reference unchanged, median 1.43 × 10⁻⁵ m, p99 9.58 × 10⁻⁴ m); the whole network within 1.7 mm (median node RMS 7 × 10⁻⁹ m), where the critical depth's rounding shifts a pump's switching step. The remaining exact savings found in the profile are each 1 to 3 % (the matrix pattern per group, pass B's unchanged groups, the general section's critical depth).

## What is left

The remaining gap is the work per step: about 3.6 network solves to a 10⁻¹² tolerance with exact geometry, against EPA SWMM's few cheap Picard sweeps over tabulated geometry. The levers are the ones `docs/results/bellinge-step-cost.md` named: the pressure re-solve (a third of the run, measured above, and needed for accuracy), pass B (ordered pass A removes half of it, measured above, without a wall-time gain), and the Newton tolerance. Pass A itself, plain Newton over small groups, is now the bulk of the work. Each is a change to the method.

## Reproduce

```sh
python3 -I scripts/bellinge_small/make_decks.py B2012_compat.inp G71F060 05:30 07:30 g71f060_2h.inp
python3 -I scripts/bellinge_small/make_decks.py B2012_compat.inp F74F360 05:45 06:45 f74f360_1h.inp
python3 -I scripts/bellinge_small/make_decks.py B2012_compat.inp ALL 05:45 06:45 all_1h.inp
python3 -I scripts/bellinge_small/bench.py target/release/inundate work g71f060_2h.inp f74f360_1h.inp all_1h.inp
```

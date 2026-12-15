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

## What is left

The remaining gap is the work per step: about 3.6 network solves to a 10⁻¹² tolerance with exact geometry, against EPA SWMM's few cheap Picard sweeps over tabulated geometry. The levers are the ones `docs/results/bellinge-step-cost.md` named: the pressure re-solve test (now known to be driven by nearly dry small pipes whose weight flips), pass B (structure laws inside the nonlinear solve), and the Newton tolerance. Each is a change to the method.

## Reproduce

```sh
python3 -I scripts/bellinge_small/make_decks.py B2012_compat.inp G71F060 05:30 07:30 g71f060_2h.inp
python3 -I scripts/bellinge_small/make_decks.py B2012_compat.inp F74F360 05:45 06:45 f74f360_1h.inp
python3 -I scripts/bellinge_small/make_decks.py B2012_compat.inp ALL 05:45 06:45 all_1h.inp
python3 -I scripts/bellinge_small/bench.py target/release/inundate work g71f060_2h.inp f74f360_1h.inp all_1h.inp
```

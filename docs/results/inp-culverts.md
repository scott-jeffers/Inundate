# Culvert inlet control (spec 6.1)

## Why

Saturday-SWMM's Exton_2D demo model has 118 culverts with an inlet-control code (all code 9, 3 × 5 ft boxes with 30–75° wingwalls), and Inundate refused them. Inlet control is also the physics behind the remaining Bellinge gap at G70F190, where a steep pipe drains its manhole faster than its inlet could take the water.

## What Inundate does

The FHWA HDS-5 inlet-control law is ported from EPA SWMM 5.2.4 `culvert.c`, for all 57 of its codes. It is tabulated once per culvert as a rising rating of the headwater depth. Each step a culvert's flow is the lesser of its momentum equation's and the rating:
- A culvert whose momentum flow comes out above the rating at the new headwater is switched to inlet control, and the step is solved again.
- Under inlet control, it is solved exactly and fully implicitly, as a depth pump is. The headwater the step finds is the one at which the rating passes the step's water.
- It returns to its momentum equation when that gives less than the rating, or when the culvert is full at both ends (EPA SWMM's `isFull`).

Full rules: spec 6.1, "Culvert inlet control".

**Differences from EPA SWMM:**
- **Mitered inlets** (codes 5, 37, 46): EPA SWMM's slope correction is `−7 S`, ten times FHWA's `0.7 S` (HDS-5: "for mitered inlets use +0.7S instead of −0.5S"). Inundate uses FHWA's.
- **Form 1** is solved to round-off. EPA SWMM stops at 0.001 ft and uses its last trial.
- **No-root case for mitered inlets.** At low heads a mitered inlet's form 1 has no root in EPA SWMM's bracket. EPA SWMM then takes the critical flow at the headwater, so its law falls as the headwater rises. Inundate continues the root, which reaches zero flow.

## Checks

**Table against law.** Every code, on a 0.9 m circle and a 1.5 × 0.9 m box, at slopes 0, 0.01, 0.05 and 0.4. The table is within 5.6 × 10⁻⁵ of the law (`culvert.rs`, `tables_follow_the_law_and_rise`). Hand values of forms 1 and 2 and the submerged form are checked in feet (`hand_values_in_feet`).

**Deck.** `crates/inundate-io/tests/swmm/culverts.inp`, with the EPA SWMM 5.2.4 reference `culverts.report.csv`, run by the test `culverts_pass_their_inlet_rating`.
- Three 200 ft culverts at 2 %, each fed from a 2000 ft² pond.
- CB is a 3 × 5 ft box, code 9; CC is a 3 ft corrugated pipe, code 4; CN is the same box as CB with no code.
- The inflow peaks at 1 h (250 cfs to the boxes, 80 cfs to the pipe), falls to 150 and 50 cfs at 2 h, and then holds.

Results are pond depths in ft and culvert flows in cfs. Inundate was run with `--dt-max 5 --courant 0.9`.

| Time | | Inundate | Inundate `--swmm5` | EPA SWMM |
| :--- | :--- | ---: | ---: | ---: |
| 1 h | PB (box, code 9) | 11.280 (239.96 cfs) | 11.280 (239.96 cfs) | 11.117 (237.58 cfs) |
| 1 h | PC (pipe, code 4) | 6.444 (73.50 cfs) | 7.835 (69.35 cfs) | 7.641 (68.65 cfs) |
| 1 h | PN (box, no code) | 3.505 | 2.590 | 2.611 |
| 6 h | PB | 5.870020 | 5.870020 | 5.869994 |
| 6 h | PC | 3.936335 | 3.936335 | 3.936326 |
| 6 h | PN | 2.258 | 1.597 | 1.825 |

**Steady state (6 h):**
- Each culvert headwater is the inverse of its rating at the inflow, to 10⁻⁶ ft.
- It matches EPA SWMM's to 3 × 10⁻⁵ ft.
- The box without a code stands at less than half the depth of the coded box. Its flow is limited only by its momentum equation, and those results differ between engines as for any conduit.

**At the peak:**
- Both engines put the box on its rating. The headwater differs by 0.16 ft (1.5 %), and the flow by 1 %.
- The pipe is submerged at its inlet and under outlet control in both engines. Its flow (68.6 cfs in EPA SWMM) is below the rating (85.9 cfs at 7.64 ft), so the difference at that point is the momentum equation's. Under `--swmm5`, which routes each conduit as one link with EPA SWMM's momentum terms, Inundate is within 0.2 ft of EPA SWMM.

**Cap holds.** At every reported time, each coded culvert's flow is at most its rating at the headwater.

**Mitered inlet.** The same deck with the pipe given code 5 (corrugated metal, mitered to the slope), at 50 cfs:

| | Headwater |
| :--- | ---: |
| EPA SWMM (its `−7 S`) | 4.987 ft |
| Inundate (FHWA's `0.7 S`) | 4.609 ft |
| Hand calculation, submerged form, `s = −0.014` | 4.609 ft |
| Hand calculation, submerged form, `s = −0.14` | 4.987 ft |

**Exton_2D.** The 1D deck now reads past every culvert. The next refusal is the roadway weirs (`RD_CULV_…`) that carry flow over the culverts' roads.

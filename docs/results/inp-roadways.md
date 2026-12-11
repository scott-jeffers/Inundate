# Roadway weirs (spec 6.1)

## Why

Saturday-SWMM's Exton_2D demo model has 118 roadway weirs, one over the road above each culvert. They were the last section of its 1D network that Inundate refused.

## What Inundate does

The weir is EPA SWMM 5.2.4's `roadway.c`: `Q = C L u^{3/2}` over the road. With a road width and a surface, `C` is HDS-5's `C_r k_t`, from EPA SWMM's tables in feet (FHWA/RD-86/108, Figure 10). Otherwise `C` is the file's coefficient.

There are two regularizations, both aimed at keeping the law continuous and monotone (spec 6.1):
- **The 0.15 switch.** EPA SWMM switches `C_r` tables at `u/W = 0.15` with a jump; on gravel this is a fall from 3.05 to 2.95. Inundate blends the two tables over `0.15 ≤ u/W ≤ 0.1575`.
- **Equal levels.** At equal levels, EPA SWMM's flow does not reach zero: `k_t` is 0.40 on paved roads, and a fixed coefficient ignores the tailwater. Inundate applies the weirs' 1 mm ramp to zero.

## Checks

**Weir law.** In `crates/inundate-hydraulics/tests/structures.rs`, `roadway_weir_follows_epa_swmm_and_is_monotone`:
- hand values for free and submerged paved flow, gravel above `u/W = 0.15`, and a fixed coefficient;
- 40,000 random weirs, checked for antisymmetry, zero flow below the road, and a law that rises in the upstream level, falls in the downstream one, and is continuous.

**Test deck.** `crates/inundate-io/tests/swmm/roadways.inp`, with the EPA SWMM 5.2.4 reference `roadways.report.csv` and the test `roadway_weirs_pass_their_hds5_flow`:
- Four 2000 ft² ponds. Each drains through a 3 × 5 ft box culvert (code 9) and over a road 6 ft up, 200 ft long and 50 ft wide.
- The road differs per system: A paved, B gravel, C a fixed coefficient of 3.0, and D paved with a fixed outfall stage 0.8 ft over the road.
- The inflow peaks at 900 cfs at 1 h, then holds at 600 cfs from 2 h.

Pond depths in ft (run with `--dt-max 5 --courant 0.9`):

| Pond | Inundate, 1 h | EPA SWMM, 1 h | Inundate, 6 h | EPA SWMM, 6 h |
| :--- | ---: | ---: | ---: | ---: |
| PA (paved) | 7.1255 | 7.1250 | 6.7969 | 6.7969 |
| PB (gravel) | 7.1761 | 7.1756 | 6.8451 | 6.8451 |
| PC (fixed C) | 7.1334 | 7.1330 | 6.8021 | 6.8021 |
| PD (paved, tailwater) | 7.2287 | 7.2262 | 6.9555 | 6.9524 |

Steady flows (6 h), culvert plus road, in cfs:

| | Inundate | EPA SWMM |
| :--- | ---: | ---: |
| A | 168.85 + 431.15 | 168.85 + 431.15 |
| D | 44.38 + 555.62 | 45.40 + 554.60 |

- **Every system** carries the 600 cfs inflow.
- **Under tailwater (D)**, the submergence ratio is between 0.80 and 0.85. The flow over the road equals HDS-5's `C_r k_t L u^{3/2}` at the levels found, to 10⁻⁶.

**Higher tailwater.** With the stage at 1.6 ft over the road, EPA SWMM's run ends with 1239 cfs leaving a pond that receives 600 cfs, with a 7.3 % continuity error at the downstream node. That stage was therefore not used as a reference. Inundate's run with it conserves mass to 3 × 10⁻⁷ m³.

**Exton_2D.** Its 1D network, with the 2D and hydrology sections stripped, now reads in full and runs its 3.5 h in 21 s (2520 steps of 5 s). Its only inflow is a small base flow, so the run checks only that the deck reads and runs. A meaningful 1D run needs the runoff the converter will produce.

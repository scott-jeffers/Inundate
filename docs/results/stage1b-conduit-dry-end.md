# Conduit advection at a nearly dry end: critical depth as the floor (spec 4.3)

**Conduit advection now takes an end's area at critical depth wherever the end is shallower than that. A storage that backflow could not fill now fills, and EXTRAN's distance from EPA SWMM 5.2.4 falls from 55 % to 25 % (worst peak depth) and from −12 % to −5.4 % (worst link volume).** Other results move by less than their scores' precision. The case still fails its 1 % gate.

- **Inundate:** branch `conduit-advection-dry-end`, at the commit that last changed this file, on `main` at `0a54532`. Release build, default settings.
- **Benchmark1D2D:** `f6151cf`, its own scorer, through `scripts/score_benchmark1d2d.sh` with `SKIP_SLOW=1`. The gate passes 12/12.
- **Found by** the `.inp` storage work, on the deck `conduit-advection-dry-end.inp` (CFS units). In it, six storage units with floors at 100 ft each drain through a 1.5 ft pipe to an outfall at a fixed 101 ft.

## The defect

The Stage 1a conduit advection is `Δt σ Q² (1/A_to − 1/A_from) / L`, with each end's area taken at that end's depth. As an end's depth goes to zero, `Q²/A` there grows without bound. On the deck, the 800 ft² unit started dry with the outfall 1 ft above its floor. After one step its end of the pipe was 3 mm deep, and the momentum flux there turned the flow around and held it out of the unit, uphill into the higher outfall. The unit stayed at 0.003 ft for 45 minutes, until its own inflow overcame it. EPA SWMM fills it.

## The fix

A flow cannot pass an end shallower than its critical depth (`Q² T ≥ g A³`) in any way other than at critical depth: a free overfall where it leaves, or inlet control where it enters. So that end's area is taken at critical depth for `|Q|`, and the momentum flux there is at most `Q²/A_c`. EPA SWMM 5 sets the same critical-depth ends (`UP_CRITICAL`, `DN_CRITICAL` in `dwflow.c`), but only where the conduit is offset above the node. Its own advection term, `v² (A₂ − A₁)` with `v` at mid-length, is bounded anyway.

## Evidence

**Test** (`crates/inundate-hydraulics/tests/step.rs`, `backflow_fills_a_nearly_dry_storage`). A 75 m² storage 1 mm deep, joined by a 0.457 m pipe to a fixed head 0.305 m above its floor, must fill without the flow ever leaving it while it is below the head. On `main` the test fails: flow 0.015 m³/s out of the storage, uphill.

**The deck,** with the storage branch (unit SU_FUN, ft):

| Time | Before | After |
| :--- | :--- | :--- |
| 5 min | 0.003 | 0.95 |
| 30 min | 0.003 | 1.97 |
| 45 min | 0.020 | 3.18 |

**Gate** (12/12 before and after). Under 1D, the A1D-001, -002 and -005 errors change only at the 1e-10 level, and A1D-003 and -004 are identical. A12-010's exchange error goes from −1.8e-3 % to +4.2e-3 % (limit 1 %), A12-011's yard level from 3.116 to 3.115 mm, and A12-012's volume from −7.5e-4 % to −7.4e-4 %. The 2D faces are untouched.

**EXTRAN (B-EXTRAN-001),** worst element against EPA SWMM 5.2.4:

| Run | Before: peak depth, link volume | After: peak depth, link volume |
| :--- | :--- | :--- |
| default (150 m segments) | +55.2 % (10208), −12.2 % (1030) | **+24.6 % (10208), −5.4 % (1030)** |
| `--max-segment none` (one link per conduit) | +155.6 %, −59.1 % | **+27.3 % (81309), −5.9 % (8040)** |

The file runs with `INERTIAL_DAMPING NONE`, so its free outfall 10208 had unbounded advection at a shallow end: this was the "full advection is unstable at the free outfall" finding of `stage1b-extran.md`. With one link per conduit, the error is now close to the split default's, which reopens the question of what that default should be (`stage1b-extran.md`, finding 1).

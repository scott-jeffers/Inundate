# Natural channels on `[TRANSECTS]` (`IRREGULAR`; spec 3.3)

## Why

Saturday-SWMM's Exton_2D demo model has 460 natural-channel conduits on `[TRANSECTS]`, and Inundate refused the section. Any stream model needs it.

## What Inundate does

A transect is read in EPA SWMM's HEC-2 layout (`transect.c`):
- `NC` gives the Manning's n values. A zero keeps the value before it.
- `X1` gives the banks, the meander factor, the station multiplier and the elevation offset.
- `GR` gives the station-elevation pairs.

As in EPA SWMM:
- Vertical walls rise to the highest point at both ends.
- The section is open and full at that height.
- The conduit's n is the channel's n times √meander.

**Geometry.** Area, top width and wetted length are exact for the polyline at any depth. EPA SWMM instead tabulates them at 51 depths and interpolates.

**Conveyance.** The flow is split into subsections. A subsection ends at a station at or above the water, or at a bank where n changes. Each subsection contributes `(1/n) A R^(2/3)`. The section's hydraulic radius is the one that gives the summed conveyance with the conduit's n, as in EPA SWMM.

**Two intended differences from EPA SWMM:**
- **Banks between stations.** A bank that falls between two stations becomes a station on the polyline. EPA SWMM splits only at a station exactly equal to the bank. Otherwise it gives the whole run the n of its last slice. For example, the right overbank's n is then applied to the entire channel.
- **Zone n.** Each slice takes the n of the zone it lies in.

## Checks

The deck is `crates/inundate-io/tests/swmm/transects.inp`, with EPA SWMM 5.2.4 results in `transects.report.csv` and the test `transects_carry_steady_flow_at_normal_depth`. All reaches are at 0.1 % and carry a steady inflow; the depths below are upstream depths after 6 h.

| channel | Inundate | normal depth | EPA SWMM 5.2.4 |
|---|---|---|---|
| `TZ`: trapezoid transect, 1,000 ft, 150 cfs | 3.4325 ft | 3.626 ft (drawdown to the free outfall below it) | 3.8708 ft |
| `TR`: the same as a `TRAPEZOIDAL` conduit | 3.4325 ft | | 3.8660 ft |
| `CP`: compound channel, 20,000 ft, 900 cfs | 6.0950 ft | 6.0949 ft | 7.6160 ft |
| `ME`: `CP` with meander factor 1.4 | 6.2372 ft | 6.2371 ft | 7.8719 ft |
| `NA`: natural profile, 1,000 ft, 300 cfs | 5.1152 ft | | 5.6553 ft |

What the table shows:
- **The trapezoid transect is the trapezoid.** In Inundate, `TZ` and `TR` agree to 1e-9 ft.
- **EPA SWMM's transect tables are close for this shape.** Its two trapezoids differ by 0.12 %.
- **The engines differ by the same 0.44 ft on both trapezoids.** That gap comes from the hydraulics (as on `shapes_steady.inp`), not from the transect.
- **Compound channels reach normal depth.** With and without the meander factor, Inundate's upstream depth is the normal depth of the summed subsection conveyances, to 1e-4 ft. That normal depth comes from an independent bisection in the test.
- **EPA SWMM stands 1.5 ft above that normal depth on the compound channels.** It keeps these 20,000 ft reaches as single links. We did not investigate further.

The unit tests in `inundate-geom` (`transect_*`) check three more things:
- the trapezoid's area, width, perimeter, radius and volume function at six depths;
- the sum of three subsections' conveyances on a compound channel, and the jump in width at its ledges;
- the split at a dry hump, and banks between stations acting as stations.

`transects_are_read_as_epa_swmm_reads_them` checks the reader's n carry-over, factors, units and refusals.

**Gate:** 13/13, with no metric changed. No gate case uses a transect.

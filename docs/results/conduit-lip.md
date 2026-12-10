# A conduit passes water only over its higher end (spec 4.2)

## The defect

A conduit's flow is driven by the level difference of its two nodes. Nothing stopped that flow when the conduit's higher end sat above both levels. A pipe rising to a lip (an outlet offset, or a downstream invert above the upstream level) then carried water up and out over the lip that no level reached.

Found while auditing the nodes whose peaks differ most from EPA SWMM's on Bellinge E6. G72R580, G72UD11, G72R570 and G72R560 peaked at 1.2 to 1.7 m in Inundate and stayed dry in EPA SWMM.

- **The overflow pipe.** Basin G72R83B (invert 28.70 m) overflows to G72UD11 through a 0.6 m pipe whose outlet is 1.76 m up, at 30.48 m.
- **What Inundate did.** It drained the basin through that pipe from the start of the rain. It filled G72UD11 and the chain behind it (G72R580, G72R570, G72R560, G72R540) to about 30.4 m.
- **What EPA SWMM did.** The basin peaked at 30.45 m and never overflowed.

`scripts/bellinge/uphill_flow.py` sums, at each one-minute report time, the flow of every conduit whose upstream node level is below the invert of the end it flows out of.

| event | main | this change | EPA SWMM 5.2.4 |
|---|---|---|---|
| E3 | 1,127 m³, 14 conduits | 146 m³, 11 | 0.006 m³ |
| E6 | 345 m³, 11 conduits | 63 m³, 7 | |
| E7 | 406 m³, 15 conduits | 109 m³, 10 | |

What remains is not this defect:
- **G72R83B → G72UD11:** the basin now stands at its lip (30.480 m) and overflows. The script flags it because the reported level rounds just under the lip.
- **G71F05R → G71F04R:** a 2.2 m, 520 m pipe that Inundate splits into four segments. The backflow into G71F05R comes through a segment node, whose level the report does not show.

## The change

In a step whose time-`n` levels are both at or below the invert of the conduit's higher end (node invert plus offset), the conduit is dry: no conductance and no flow. This is the existing dry-link rule (an upwind end with no area) extended from the upwind end to the higher end.

## Tests

- **New unit test** `a_rising_pipe_passes_nothing_below_its_lip`. A 10 m² basin 1 m deep sits beside an empty manhole. A 0.6 m pipe rises 1.5 m from the basin floor to a lip at the manhole. Over 600 one-second steps, main filled the manhole to 1.47 m. With this change it stays empty and the basin keeps its 1 m.
- **All workspace tests pass.**
- **Gate:** 13/13, with no metric changed beyond 1e-6 of its value.

## Bellinge, whole storms (4 s default)

Against main f649ade (`_fs_4`):

| event | nodes over 0.5 m from EPA SWMM's peak | p99 of |peak difference| | median level NSE |
|---|---|---|---|
| E3 | 12 → 10 | 0.514 → 0.492 m | 0.776 → 0.776 |
| E6 | 18 → 13 | 0.718 → 0.539 m | −1.957 → −1.961 |
| E7 | 33 → 31 | 0.811 → 0.742 m | −0.855 → −0.854 |

The sensors are not at the affected nodes. Their scores moved by less than 0.01 in NSE except G71F05R_inlet on E3 (−2.596 to −2.610) and G71F68Y_PS on E6 (−5.559 to −5.592). NSE was better at 12 sensor-storms and worse at 13, out of 36.

## Speed

Fast loop (`scripts/fastloop/fastloop.sh`, against main e77d413), CG work ratio:
- main f649ade: dry 1.15, rising 2.13, peak 2.98
- this change: dry 1.16, rising 2.13, peak 2.99

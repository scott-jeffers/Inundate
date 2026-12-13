# Entrance energy at conduit inlets

Spec 3.1, *Entrance energy*. **Off by default** (`--entrance` turns it on) until it is implicit: see *The cost* below. With it off, every result is PR 101's, bit for bit. Design note: `docs/design/entrance-energy.md`. Follows `docs/results/steep-entrance.md` (PR 101).

Still water entering a conduit (from a pond, a storage unit, or a manhole fed from the surface or by a structure) loses its velocity head across the entrance. The conduit's upstream end now stands at the entrance depth `y_e`, whose specific energy for the flow is the node's depth, and the entrance passes at most the critical flow for that energy.

## Exact cases (independent bisection, not the solver)

| case | exact | before | now |
|---|---|---|---|
| pond → steep pipe (1 m, 5 %), 0.1 m³/s | critical entrance energy 0.23482 m | 0.1756 m (−25 %) | within 1e-10 m |
| same, 0.3 / 0.6 m³/s | 0.4166 / 0.6057 m | −29 / −31 % | within 1e-10 m |
| pond → mild pipe (A1D-001's, 0.2 %), 0.15 / 0.5 / 1.0 m³/s | `y_n + u_n²/2g` | `y_n` | within 1e-6 m |
| A1D-001 inflow manhole | `y_n + u_n²/2g` | `y_n` | within 1e-6 m |
| steep chain (5 %) inflow junction | critical entrance energy (`y_n` + 0.1746 m at 0.15 m³/s) | `y_n` | within 1e-5 m |
| A1D-002 inflow manhole (all pipes full) | grade line + full pipe's `u²/2g` (57.4 mm) | grade line | within 1e-7 m |
| A1D-005 inflow manhole | profile depth + `u²/2g` (59.1 mm) | profile depth | within 0.6 mm (the case's bound) |
| 5 × 3 ft box, 150 cfs from a pond, no culvert code (`culverts.inp`) | `3 + (Q/A)²/2g` = 4.554 ft (entrance just full) | 2.22 ft (EPA SWMM 1.82 ft) | 4.554 ft (0.04 mm off); the HDS-5 rating with losses: 5.87 ft |

Every interior node is unchanged. The A1D-005 interior errors stay at or below 0.6 mm; the surcharged-reach inlet is 0.71 mm from its energy, the reach's worst point as before (0.82 mm from its depth).

## Two pass-test bugs, found on Exton

The first Exton run took 705 s against 321 s with entrance off, with 2.8 times the solves.

1. The pass test (spec 4.2) compared the pressure area at the new levels without the entrance's drop against the area used, which had it, so every step with an entrance re-solved to the limit. The drop is now part of the area weight, as the upwind weight is (the same class of bug as PR 97's). Test: a steady step of the steep pond takes no pressure re-solve; it fails without the fix.
2. A conduit held at its entrance capacity has no pressure term, but its area was still tested. It is no longer.

## Gate (`SKIP_SLOW=1`, local)

Default (entrance off): 13 of 13. With the entrance on: 11 of 13. A1D-002 (57.4 mm) and A1D-005 (59.5 mm) fail only at their inflow manholes, by the velocity head; every other node and pipe passes. A1D-001 passes because its reference leaves the inflow manhole unscored ("its depth depends on how an engine treats a chain's ends"), and because a conduit now reports the depth it uses: with the mean of its node depths its first pipe read 61 mm high. Benchmark1D2D change needed: leave the inflow manholes of A1D-002 and A1D-005 unscored, as A1D-001 does.

## Exton_2D, 2 hours, against OpenSWMM 6

| | PR 101 (= entrance off, bit-identical) | entrance |
|---|---|---|
| node depth, mean \|diff\| over 1,782 nodes (m), 1 h / 1.5 h / 1 h 55 min | 0.053 / 0.034 / 0.036 | 0.058 / 0.036 / 0.036 |
| coupled nodes (236), mean \|diff\| (m) | 0.055 / 0.049 / 0.119 | 0.060 / 0.050 / 0.119 |
| surface level where both wet, mean \|diff\| (m) | 0.180 / 0.135 / 0.184 | 0.175 / 0.134 / 0.184 |
| T35-009 at 4,500 / 5,400 s (OpenSWMM ≈ 0.42 / 0.385 m) | 0.167 / 0.139 | 0.169 / 0.138 |
| total \|mass error\| (m³) | 5.4 × 10⁻⁵ | 3.7 × 10⁻⁵ |
| wall time, run alone (s) | 321 | 452 |
| pressure re-solves | 5,175 | 11,819 |

OpenSWMM has no entrance energy, so its surface-fed manholes stand a velocity head lower; the node difference grows by 5 mm at 1 h and not after. T35-009 is fed by a conduit, so it has no entrance under this rule: its gap is not closed.

## Bellinge E3 against the DTU level sensors

The real network, scored against measured levels (14 sensors, first 4 h left out; `scripts/bellinge`).

| sensor | EPA SWMM (compat deck) NSE / peak error | Inundate entrance off | Inundate, entrance |
|---|---|---|---|
| G71F04R L1 | 0.728 / −0.074 m | 0.793 / −0.063 | 0.794 / −0.063 |
| G71F04R L2 | 0.685 / −0.193 | 0.781 / −0.182 | 0.782 / −0.182 |
| G71F06R inlet | 0.521 / 0.059 | 0.683 / 0.024 | 0.684 / 0.024 |
| G71F68Y PS | 0.828 / −0.040 | 0.692 / −0.042 | 0.703 / −0.042 |
| G73F010 | 0.743 / −0.101 | 0.759 / −0.097 | 0.761 / −0.097 |
| G80F11B L1 | 0.818 / −0.359 | 0.807 / −0.362 | 0.808 / −0.313 |
| G80F11B L2 | 0.816 / −0.360 | 0.804 / −0.363 | 0.805 / −0.314 |
| G80F13P PS | −0.247 / −1.525 | −0.214 / −1.522 | −0.220 / −1.524 |
| G80F66Y L1 | 0.884 / −0.313 | 0.882 / −0.289 | 0.883 / −0.250 |
| G80F66Y L2 | 0.884 / −0.307 | 0.883 / −0.283 | 0.883 / −0.244 |

The entrance is as good or better at every level sensor but G80F13P (NSE −0.006), and it cuts the peak error by 4 to 5 cm at G80F11B and G80F66Y. Wall time: 245 s without, 419 s with (1.7×); pressure re-solves 39,598 against 66,919.

## The cost

The entrance costs 1.4× on Exton and 1.7× on Bellinge, after the two fixes above, in pressure re-solves and pass B (spec 4.2) on conduits that have no entrance. Not yet explained: whether it is the changed flow (more surcharge where heads rise) or the capacity tangent's stiffness. That is the next measurement.

### Where the cost comes from (Bellinge E3)

| run | wall (s) | pressure re-solves | linear solves |
|---|---|---|---|
| entrance off | 245 | 39,598 | 7.81 M |
| entrance, capacity never applied | 351 | 43,935 | 8.58 M |
| entrance, drops under 1 mm ignored | 372 | 50,860 | 8.41 M |
| entrance | 419 | 66,919 | 10.90 M |

No third bug. About 40 % of the cost is the capacity: whether a conduit is held at `Q_c(E)` is decided once per step from time-`n` levels, and 28 % of those decisions flip from the step before, mostly on trickles (millimetre depths, 1e-5 m³/s) at the network's upstream ends. The rest is the drop itself, which is also fixed from time `n` while the node's level moves within the step. Both are explicit couplings in an otherwise implicit step. Ignoring drops under 1 mm recovers only a fifth of the cost and adds a switch of its own, so it is not adopted. The principled fix is to make the entrance implicit: the drop and the capacity evaluated at the new levels inside the Newton iteration (spec 5.2), with the capacity a smooth part of the flow law rather than a switch.

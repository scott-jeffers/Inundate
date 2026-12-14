# The M4/M5 gap on the small 1D/2D models: the exchange law (2026-12-14)

**On the small coupled models (`small1d2d.md`), Inundate's lower manholes M4 and M5, which fill from water draining in off the street, peaked 0.4 to 0.8 m below OpenSWMM 6's. The cause was the converter, not the engines. OpenSWMM's default exchange law is the orifice alone, while `scripts/openswmm2d.py` gave every manhole the lesser of a weir and the orifice. With the law matched, the gap at M4 and M5 is 0.1 to 0.3 m on the 2,885- and 11,340-triangle meshes.**

## Finding it

- **Not step error.** On plane_h20 a tight run (Courant 0.225, steps of at most 0.5 s) gave M3 to M5 1.74, 1.03 and 1.01 m, against OpenSWMM's 2.00, 0.55 and 1.22 m (`small1d2d-long-steps.md`).
- **Not the water drained.** Over the hour Inundate drained 210 to 280 m³ into M4 and 240 to 270 m³ into M5. OpenSWMM's net lateral inflows there were 200 to 270 m³ and 290 to 380 m³ (plane_h10 and plane_h5). The peak rates differed most: OpenSWMM's peak drain into M5 was 0.444 m³/s on plane_h20, Inundate's 0.144 m³/s.
- **The law.** OpenSWMM 6 has `[2D_OPTIONS] COUPLING_LAW`, with `ORIFICE` (its GUI labels it "Orifice (legacy)", and it is used when the option is absent) or `WEIR_ORIFICE` ("Weir / orifice (regime-aware)"; HydroCouple/hydrocouple.github.io, `openswmm/options2d.mjs`). The decks set none. The converter gave each manhole `cw = 0.5` as well. With a 1 m² opening, the weir's 3.5 m perimeter passes `0.5 × 3.54 × √(2g) h^{3/2}` = 0.029 m³/s at 2.4 cm of street water, where the orifice alone passes `0.65 × 1 × √(2g h)` = 0.44 m³/s.
- **Both ways round,** on plane_h10 with 5 s steps:

| run | M1 | M2 | M3 | M4 | M5 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| OpenSWMM, default law (orifice) | 2.11 | 2.07 | 2.06 | 2.00 | 1.83 |
| Inundate, orifice alone | 2.12 | 2.09 | 2.09 | 2.10 | 2.06 |
| OpenSWMM, `COUPLING_LAW WEIR_ORIFICE` | 2.09 | 2.03 | 2.01 | 0.44 | 0.57 |
| Inundate, weir and orifice (`cw` 0.5) | 2.13 | 2.09 | 2.08 | 1.49 | 1.41 |

Each pair of matching laws now agrees much better. OpenSWMM's `WEIR_ORIFICE` is a different weir law again (its regime handling and coefficients are not documented, and its GUI offers Rubinato et al. 2017 coefficients). The converter keeps `cw` 0.5 for it, as an approximation, and says so.

## The change

- **Engine** (spec 7): a manhole in `coupling.json` without `cw` (absent or null) takes the orifice alone. Its weir coefficient is infinite, so the lesser of the two laws is always the orifice, and the free, submerged and chord rules are unchanged.
- **Converter:** follows `COUPLING_LAW`. `ORIFICE` (the default) writes no `cw`, and `WEIR_ORIFICE` writes `cw` 0.5. The committed small models' `coupling.json` files are regenerated, and lose their `cw`.

## After, peak manhole depths (m, rims at 2.0)

Inundate at its default steps, OpenSWMM as in `small1d2d.md`:

| model | Inundate | OpenSWMM | difference |
| :--- | :--- | :--- | :--- |
| plane_h20 | 2.10, 2.07, 2.05, 2.10, 2.04 | 2.05, 2.00, 2.00, 0.55, 1.22 | +0.05, +0.07, +0.05, +1.55, +0.82 |
| plane_h10 | 2.12, 2.09, 2.08, 2.09, 2.06 | 2.11, 2.07, 2.06, 2.00, 1.83 | +0.01, +0.02, +0.02, +0.09, +0.23 |
| plane_h5 | 2.10, 2.08, 2.10, 2.05, 1.98 | 2.20, 2.07, 2.03, 1.92, 1.72 | −0.10, +0.01, +0.07, +0.13, +0.26 |

- **plane_h20 is OpenSWMM's outlier.** Its own M4 peak moves from 0.55 m to 2.00 m between the 735- and 2,885-triangle meshes. At 20 m, the triangles around a street vertex average a 1 % cross-fall over about 10 m. Inundate's cells are centred on the street, and its peaks change by at most 0.08 m from mesh to mesh.
- **Default steps now match 5 s steps** to 0.01 m at every manhole, and plane_h20's default run matches its tight run to 0.01 m.
- **Speed.** With more water exchanged, the runs do more work: plane_h10 7.3 s → 8.6 s and plane_h5 38 s → 48 s on one thread. The bench in `small1d2d.md` predates this change.

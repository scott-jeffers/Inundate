# Automatic inlet capture: each manhole's HEC-22 curve from its own street

Recorded 2026-12-15 on branch `auto-capture` (Inundate main after PR 163, `inundate couple --threads 1`). Opt-in tooling only; the engine is unchanged.

## What it does

`scripts/auto_capture.py coupling.json OUT.json --inundate BIN` gives every manhole a `capture` curve and a `capture_radius` (2 m) with no hand fitting:

1. **Street.** From the model's bed around each manhole it estimates the longitudinal slope SL and the cross slope Sx. It first takes the mean gradient over a 5 m window (at least 2.5 pixels). It then fits SL and Sx together by least squares of z = a + g·o + Sx |t|, where t is the distance from the street line through the manhole. Pixels within 3/4 of a pixel of that line are left out, because they average the V's bottom. Ground that rises away from the manhole on both sides is a two-sided (V) street. A manhole with no valley keeps its law, with a note. `--sl`, `--sx` and `--sides 1` override the estimate, which is how a one-sided curb street is given, since a bed rarely shows the curb.
2. **Roughness and grate.** The tool reads Manning's n at the manhole from the model. The grate is a square of the manhole's opening, or `--grate-length` and `--grate-width`, of type `--grate` (default P_BAR-50).
3. **Fit.** It fits the curve on the inlet probe (`scripts/small1d2d/calibrate_capture.py`, 0.64 m cells) so that the probe's steady capture matches HEC-22 at 0.005 to 0.4 m³/s. HEC-22 is EPA SWMM 5.2.4 `inlet.c`, ported in `scripts/hec22_capture.py`. Each fit takes about 7 minutes. Streets within 5 % in SL and Sx (`--tol`) share one fit, and fits are kept in `--work` and reused by later runs, on the same model or on another.

## The street estimate on plane_h5

The true street is SL 0.01 and Sx 0.01, with n 0.03 on the street.

| cells | M1 | M2 | M3 | M4 | M5 |
| ---: | :--- | :--- | :--- | :--- | :--- |
| 10.5 m | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0100 / **0.0060** | 0.0100 / 0.0100 | 0.0100 / 0.0100 |
| 5.1 m | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0100 / 0.0100 |
| 2.6 m | 0.0101 / 0.0099 | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0100 / 0.0100 |
| 1.3 m | **0.0112 / 0.0090** | 0.0100 / 0.0100 | 0.0100 / 0.0100 | 0.0101 / 0.0096 | 0.0098 / 0.0096 |

Each entry is SL / Sx. The bed is the converter's cell average of the MeshKit triangles, so some cells read the V less sharply. The first estimate, from mean edge slopes alone, read Sx 0.0084 to 0.0107 and SL 0.0071 to 0.0131. That is why the least-squares step was added. Every manhole read n 0.03. The two outliers in bold got their own fits, both within 2.5 % of HEC-22.

## plane_h5 with the automatic curves

Every other manhole shared the fit for SL 0.01, Sx 0.0099 and n 0.03, which is within 2.3 % of HEC-22 on the probe. Peak depths are in m (rims at 2.0), P5's peak flow is in m³/s, and the intake is M4 and M5's water taken in over the hour, in m³:

| cells | M1 | M2 | M3 | M4 | M5 | P5 | intake M4 / M5 | wall (s) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10.5 m | 2.112 | 2.069 | 2.046 | 1.484 | 1.364 | 0.875 | 298 / 203 | 0.8 |
| 5.1 m | 2.097 | 2.087 | 2.087 | 1.657 | 1.571 | 0.929 | 334 / 320 | 4.5 |
| 2.6 m | 2.097 | 2.095 | 2.101 | 1.619 | 1.556 | 0.924 | 315 / 332 | 35 |
| 1.3 m | 2.098 | 2.096 | 2.104 | 1.621 | 1.556 | 0.924 | 321 / 330 | 309 |

The RMS difference from the 1.3 m run over the hour, for M1 to M5, is:

- 2.6 m cells: 0.007 to 0.014 m.
- 5.1 m cells: 0.016 to 0.049 m.
- 10.5 m cells: 0.17 to 0.24 m. These cells are wider than the 2 m disc, as in PR 163.

The wall times are on a shared machine, with a probe check running beside them, so they are not speed figures.

**Correction to PR 163.** That hand fit used n 0.05 for plane_h5. The street cells are n 0.03: `scripts/small1d2d/make_models.py` sets 0.03 on every triangle, and 0.05 is only the converter's fill for cells outside the mesh. With the correct n, M4 and M5 peak 0.11 and 0.08 m lower than PR 163's 1.728 and 1.635 m on 2.6 m cells. HEC-22's capture at a given depth is set by the street's conveyance, so a smoother street with the same inflow is shallower.

## A one-sided street on the probe

A curb street with SL 0.02, Sx 0.02 and n 0.015 (`--sides 1`) was fitted once on 0.64 m cells. Its capture as a share of the inflow:

| inflow (m³/s) | HEC-22 | 1.3 m | 0.64 m | 0.32 m |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | 98.9 % | 87.6 % (−11 %) | 95.7 % (−3 %) | 95.7 % (−3 %) |
| 0.05 | 82.5 % | 88.0 % (+7 %) | 81.9 % (−1 %) | 81.4 % (−1 %) |
| 0.2 | 60.4 % | 63.7 % (+6 %) | 63.8 % (+6 %) | 63.6 % (+5 %) |

## Limits

- **Streets the probe can draw.** The probe is a straight street of constant SL and Sx, with a V or a curb. Crowns, gutters with a depressed section, bends and intersections are not modelled.
- **One-sided streets need `--sides 1`.** A bed coarser than the curb cannot show the curb.
- **On-grade grates only**, as in PR 163. A manhole with no valley around it, in a sag or a pond, keeps its law.
- **Cost.** Each distinct street costs about 7 minutes of probe runs, once. On a large model, `--tol` and the shared `--work` folder keep the number of fits down.
- **Cells wider than the disc** (10.5 m here) read low, as before.

## Commands

```
python scripts/auto_capture.py coupling.json auto.json --inundate BIN --work FITS
inundate couple auto.json --threads 1 --out out.csv
# a one-sided street, fitted and checked on the probe:
python scripts/small1d2d/calibrate_capture.py WORK --inundate BIN --sl 0.02 --sx 0.02 --n 0.015 --sides 1
python scripts/small1d2d/inlet_probe.py WORK2 --inundate BIN --capture WORK/capture.json --capture-radius 2.0 --sl 0.02 --sx 0.02 --n 0.015 --sides 1 --q 0.05 --cells 1.3 0.64 0.32
```

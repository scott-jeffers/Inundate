"""Capture curve of an on-grade grate inlet in a street gutter (HEC-22), for coupling.json.

Port of EPA SWMM 5.2.4 `inlet.c` (public domain): `getGrateInletCapture` for a
conventional gutter (no depression), Izzard's spread (`getFlowSpread`, HEC-22 Eq 4-2)
and the splash-over velocities of HEC-22 Chart 5B (`getSplashOverVelocity`). SWMM's
formulas are in US customary units, and so are the computations here; the inputs and the
curve are SI.

The curve is the flow the grate captures against the gutter depth at the inlet, which is
the head over its rim when the rim lies at the gutter invert. For `--sides 2` (a V street,
the gutter line at the centre, the grate centred on it) each side carries half the flow and
sees half the grate's width.

    python scripts/hec22_capture.py --sx 0.01 --sl 0.01 --n 0.015 --length 1.0 --width 1.0 \
        [--grate P_BAR-50 | --splash V] [--sides 2] [--depths 0.002:0.30:0.002] [--json | --table-json]

Prints the curve as `[[head, flow], ...]` (m, m³/s) for a manhole's `capture` key, or a
table of depth, gutter flow, capture and efficiency without `--json`.
"""
import argparse, json

FT = 0.3048
# HEC-22 Chart 5B splash-over velocity coefficients (EPA SWMM 5.2.4 inlet.c, SplashCoeffs):
# Vo = c0 + c1 L - c2 L^2 + c3 L^3, L in ft, Vo in ft/s.
SPLASH = {
    "P_BAR-50": (2.22, 4.03, 0.65, 0.06),
    "P_BAR-50x100": (0.74, 2.44, 0.27, 0.02),
    "P_BAR-30": (1.76, 3.12, 0.45, 0.03),
    "CURVED_VANE": (0.30, 4.85, 1.31, 0.15),
    "TILT_BAR-45": (0.99, 2.64, 0.36, 0.03),
    "TILT_BAR-30": (0.51, 2.34, 0.2, 0.01),
    "RETICULINE": (0.28, 2.28, 0.18, 0.01),
}


def side_capture(d, sx, sl, n, lg, wg, vo):
    """One gutter side, US units: gutter depth d (ft) -> (gutter flow, captured flow) (cfs)."""
    if d <= 0.0:
        return 0.0, 0.0
    t = d / sx  # spread
    q = (0.56 / n) * sl ** 0.5 * sx ** 1.67 * t ** 2.67  # HEC-22 Eq 4-2 (Izzard)
    a = t * t * sx / 2.0
    eo = 1.0 if t <= wg else 1.0 - (1.0 - wg / t) ** 2.67  # HEC-22 Eq 4-16
    v = q / a
    rf = 1.0 - 0.09 * (v - vo) if v > vo else 1.0  # HEC-22 Eq 4-18
    rs = 1.0 / (1.0 + 0.15 * v ** 1.8 / sx / lg ** 2.3) if eo < 1.0 else 0.0  # Eq 4-19
    return q, q * (rf * eo + rs * (1.0 - eo))  # Eq 4-21


def curve(a):
    lg, wg = a.length / FT, a.width / FT / a.sides
    if a.splash is not None:
        vo = a.splash / FT
    else:
        c = SPLASH[a.grate]
        vo = c[0] + c[1] * lg - c[2] * lg * lg + c[3] * lg ** 3
    lo, hi, step = (float(x) for x in a.depths.split(":"))
    out = [(0.0, 0.0, 0.0)]
    k = 1
    while lo + (k - 1) * step <= hi + 1e-12:
        d = lo + (k - 1) * step
        q, qc = side_capture(d / FT, a.sx, a.sl, a.n, lg, wg, vo)
        out.append((d, a.sides * q * FT ** 3, a.sides * qc * FT ** 3))
        k += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sx", type=float, required=True, help="cross slope (m/m)")
    ap.add_argument("--sl", type=float, required=True, help="longitudinal slope (m/m)")
    ap.add_argument("--n", type=float, required=True, help="Manning's n of the street")
    ap.add_argument("--length", type=float, required=True, help="grate length along the flow (m)")
    ap.add_argument("--width", type=float, required=True, help="grate width across the flow (m)")
    ap.add_argument("--grate", default="P_BAR-50", choices=sorted(SPLASH))
    ap.add_argument("--splash", type=float, default=None, help="splash-over velocity (m/s)")
    ap.add_argument("--sides", type=int, default=1, choices=[1, 2])
    ap.add_argument("--depths", default="0.002:0.30:0.002", help="first:last:step (m)")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--table-json", action="store_true",
                    help="print [[depth, gutter flow, captured], ...] instead")
    a = ap.parse_args()
    c = curve(a)
    if a.table_json:
        print(json.dumps([[round(d, 6), round(q, 9), round(qc, 9)] for d, q, qc in c]))
        return
    if a.json:
        print(json.dumps([[round(d, 6), round(qc, 9)] for d, _, qc in c]))
        return
    print("| depth (m) | gutter flow (m³/s) | captured (m³/s) | efficiency |")
    print("| ---: | ---: | ---: | ---: |")
    for d, q, qc in c[1:]:
        print(f"| {d:.3f} | {q:.5f} | {qc:.5f} | {qc / q:.3f} |")


if __name__ == "__main__":
    main()

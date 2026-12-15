"""Fit an inlet's capture curve to HEC-22 on Inundate's surface (spec 7).

HEC-22 gives a grate's capture against the depth of the gutter flow approaching it
(`scripts/hec22_capture.py`). Inundate reads a capture curve at the depth of the cells its
links reach (`capture_radius`), which the capture draws down and which, beside the street
line, hold shallower water. This finds the curve on those cells that captures what HEC-22
gives, on the inlet probe (`inlet_probe.py`) built with the street's slopes, roughness and
sides: for each steady inflow it runs the probe and scales the curve at the street line's
depth by HEC-22's capture over the probe's, until every capture is within --tol.

    python scripts/small1d2d/calibrate_capture.py WORK --inundate BIN
        [--sl 0.01] [--sx 0.01] [--n 0.015] [--sides 2] [--length 1.0] [--width 1.0]
        [--grate P_BAR-50] [--radius 2.0] [--cell 0.64]
        [--flows 0.005 0.01 0.02 0.05 0.1 0.2 0.4]

Writes WORK/capture.json, the curve for the manhole's `capture` key. `fit()` is the same
for other scripts (`scripts/auto_capture.py`).
"""
import argparse, json, os, sys
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import inlet_probe  # noqa: E402
import hec22_capture  # noqa: E402

FLOWS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4]


def interp(c, h):
    """The curve's flow at depth h: linear, along the last segment beyond it."""
    for (h0, q0), (h1, q1) in zip(c, c[1:]):
        if h <= h1:
            return q0 + (q1 - q0) * (h - h0) / (h1 - h0)
    (h0, q0), (h1, q1) = c[-2], c[-1]
    return q1 + (q1 - q0) * (h - h1) / (h1 - h0)


def hec_table(sl, sx, n, sides, length, width, grate="P_BAR-50", top=1.0):
    """HEC-22's [[depth, gutter flow, captured], ...] to depth `top` (m), 1 mm steps."""
    a = SimpleNamespace(sx=sx, sl=sl, n=n, length=length, width=width, grate=grate,
                        splash=None, sides=sides, depths=f"0.001:{top}:0.001")
    return [list(r) for r in hec22_capture.curve(a)]


def fit(work, inundate, sl, sx, n, sides, length=1.0, width=1.0, grate="P_BAR-50",
        radius=2.0, cell=0.64, flows=FLOWS, iterations=12, tol=0.01, log=print):
    """The fitted curve [[depth, flow], ...] and the last probe results (inflow, HEC-22
    capture, probe capture, street-line depth)."""
    table = hec_table(sl, sx, n, sides, length, width, grate)

    def goal(q):
        for (d0, g0, c0), (d1, g1, c1) in zip(table, table[1:]):
            if q <= g1:
                return c0 + (q - g0) / (g1 - g0) * (c1 - c0)
        raise SystemExit(f"inflow {q} is beyond the HEC-22 table")

    goals = [goal(q) for q in flows]
    curve = [[d, c] for d, _, c in table[:301]]  # start from HEC-22 on depth, to 0.3 m
    os.makedirs(work, exist_ok=True)
    path = os.path.join(work, "capture.json")
    for it in range(iterations):
        json.dump(curve, open(path, "w"))
        res = []
        for q in flows:
            ns = SimpleNamespace(inundate=inundate, q=q, cw=None, capture=path, x=20.0,
                                 footprint=False, duration=1200.0, length=40.0, width=20.0,
                                 area=length * width, capture_radius=radius, n=n, sl=sl,
                                 sx=sx, sides=sides)
            _, qc, _, h, _ = inlet_probe.case(os.path.join(work, f"q{q}"), cell, ns)
            res.append((h, qc))
        worst = max(abs(qc - g) / g for (_, qc), g in zip(res, goals))
        log(f"iteration {it}: worst capture {worst:.2%} from HEC-22")
        if worst <= tol:
            break
        # The links read every cell in the disc, most of them shallower than the street
        # line, so the curve is scaled at each inflow's street-line depth by how far the
        # probe fell short: the capture is linear in the curve's scale.
        pts = sorted((h, interp(curve, h) * g / qc) for (h, qc), g in zip(res, goals))
        new = [[0.0, 0.0]]
        for h, c in pts:
            if h > new[-1][0] + 1e-5 and c > new[-1][1]:
                new.append([h, c])
        curve = new
    json.dump(curve, open(path, "w"))
    return curve, [(q, g, qc, h) for q, g, (h, qc) in zip(flows, goals, res)], worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--inundate", required=True)
    ap.add_argument("--sl", type=float, default=0.01)
    ap.add_argument("--sx", type=float, default=0.01)
    ap.add_argument("--n", type=float, default=0.015)
    ap.add_argument("--sides", type=int, default=2, choices=[1, 2])
    ap.add_argument("--length", type=float, default=1.0, help="grate length (m)")
    ap.add_argument("--width", type=float, default=1.0, help="grate width (m)")
    ap.add_argument("--grate", default="P_BAR-50", choices=sorted(hec22_capture.SPLASH))
    ap.add_argument("--radius", type=float, default=2.0)
    ap.add_argument("--cell", type=float, default=0.64)
    ap.add_argument("--flows", type=float, nargs="+", default=FLOWS)
    ap.add_argument("--iterations", type=int, default=12)
    ap.add_argument("--tol", type=float, default=0.01)
    a = ap.parse_args()
    curve, res, _ = fit(a.work, a.inundate, a.sl, a.sx, a.n, a.sides, a.length, a.width,
                        a.grate, a.radius, a.cell, a.flows, a.iterations, a.tol)
    print("| inflow (m³/s) | HEC-22 capture | probe capture | street-line depth (m) |")
    print("| ---: | ---: | ---: | ---: |")
    for q, g, qc, h in res:
        print(f"| {q} | {g:.5f} | {qc:.5f} | {h:.4f} |")
    print(json.dumps(curve))


if __name__ == "__main__":
    main()

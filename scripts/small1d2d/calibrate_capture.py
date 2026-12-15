"""Fit an inlet's capture curve to HEC-22 on Inundate's surface (spec 7).

HEC-22 gives a grate's capture against the depth of the gutter flow approaching it
(`scripts/hec22_capture.py --table-json`). Inundate reads a capture curve at the depth of
the cells its links reach (`capture_radius`), which the capture draws down. This finds the
curve on those cells' depth that captures what HEC-22 gives, on the inlet probe
(`inlet_probe.py`, the same street slopes and roughness): for each steady inflow it runs the
probe and scales the curve at the street line's depth there by HEC-22's capture over the
probe's, until
every capture is within --tol of HEC-22's.

    python scripts/small1d2d/calibrate_capture.py WORK --inundate BIN --hec TABLE.json
        [--radius 2.0] [--n 0.015] [--cell 0.64] [--flows 0.005 0.01 0.02 0.05 0.1 0.2 0.4]

Writes WORK/capture.json, the curve for the manhole's `capture` key.
"""
import argparse, json, os, sys
from types import SimpleNamespace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import inlet_probe  # noqa: E402


def interp(c, h):
    """The curve's flow at depth h: linear, along the last segment beyond it."""
    for (h0, q0), (h1, q1) in zip(c, c[1:]):
        if h <= h1:
            return q0 + (q1 - q0) * (h - h0) / (h1 - h0)
    (h0, q0), (h1, q1) = c[-2], c[-1]
    return q1 + (q1 - q0) * (h - h1) / (h1 - h0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--inundate", required=True)
    ap.add_argument("--hec", required=True)
    ap.add_argument("--radius", type=float, default=2.0)
    ap.add_argument("--n", type=float, default=0.015, help="Manning's n, as in the HEC-22 table")
    ap.add_argument("--cell", type=float, default=0.64)
    ap.add_argument("--flows", type=float, nargs="+",
                    default=[0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4])
    ap.add_argument("--iterations", type=int, default=12)
    ap.add_argument("--tol", type=float, default=0.01)
    a = ap.parse_args()
    table = json.load(open(a.hec))  # [[depth, gutter flow, captured], ...]

    def goal(q):
        for (d0, g0, c0), (d1, g1, c1) in zip(table, table[1:]):
            if q <= g1:
                return c0 + (q - g0) / (g1 - g0) * (c1 - c0)
        raise SystemExit(f"inflow {q} is beyond the HEC-22 table")

    goals = [goal(q) for q in a.flows]
    curve = [[d, c] for d, _, c in table]  # start from HEC-22 on depth
    os.makedirs(a.work, exist_ok=True)
    path = os.path.join(a.work, "capture.json")
    for it in range(a.iterations):
        json.dump(curve, open(path, "w"))
        res = []
        for q in a.flows:
            ns = SimpleNamespace(inundate=a.inundate, q=q, cw=None, capture=path, x=20.0,
                                 footprint=False, duration=1200.0, length=40.0, width=20.0,
                                 area=1.0, capture_radius=a.radius, n=a.n)
            _, qc, _, h, _ = inlet_probe.case(os.path.join(a.work, f"q{q}"), a.cell, ns)
            res.append((h, qc))
        worst = max(abs(qc - g) / g for (_, qc), g in zip(res, goals))
        print(f"iteration {it}: worst capture {worst:.2%} from HEC-22", flush=True)
        if worst <= a.tol:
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
    print("| inflow (m³/s) | HEC-22 capture | probe capture | street-line depth (m) |")
    print("| ---: | ---: | ---: | ---: |")
    for q, g, (h, qc) in zip(a.flows, goals, res):
        print(f"| {q} | {g:.5f} | {qc:.5f} | {h:.4f} |")
    print(json.dumps(curve))


if __name__ == "__main__":
    main()

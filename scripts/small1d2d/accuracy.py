#!/usr/bin/env python3
"""Compare ``inundate couple`` results on a small 1D/2D model (``make_models.py``) with a reference.

usage: accuracy.py REF RUN [RUN ...] [--names A,B,..] [--wet 0.001]

REF and each RUN are ``inundate couple`` results CSVs of the same grid and output times. For
each run it prints one Markdown table row:

- manholes: the largest peak difference and the worst root-mean-square and largest depth
  difference over the output times, over the five manholes;
- cells: the root-mean-square and largest depth difference over every cell and output time
  where either run is wetter than ``--wet``, and the largest difference in wet area;
- volumes: the surface and network storage and the outflow at the end, as differences from REF
  in m³.

Written for docs/results/explicit-surface.md (accuracy check, 2026-12-15).
"""

import argparse
import csv
import math
import os
import sys


def load(path):
    cells, nodes, acc = {}, {}, {}
    with open(path) as f:
        for row in csv.DictReader(f):
            kind, t = row["element_type"], round(float(row["t"]))
            if kind == "cell":
                cells.setdefault(t, {})[row["element_id"]] = float(row["h"])
            elif kind == "node":
                nodes.setdefault(row["element_id"], {})[t] = float(row["h"])
            elif kind == "account":
                acc.setdefault(t, {})[row["element_id"]] = float(row["V"])
    return cells, nodes, acc


def compare(ref, run, wet):
    rc, rn, ra = ref
    c, n, a = run
    out = {}
    peak, rms, mx = 0.0, 0.0, 0.0
    for m in sorted(rn):
        if not m.startswith("M"):
            continue
        times = sorted(set(rn[m]) & set(n[m]))
        d = [n[m][t] - rn[m][t] for t in times]
        peak = max(peak, abs(max(n[m].values()) - max(rn[m].values())))
        rms = max(rms, math.sqrt(sum(x * x for x in d) / len(d)))
        mx = max(mx, max(abs(x) for x in d))
    out["mh"] = (peak, rms, mx)
    s, k, cmx, area = 0.0, 0, 0.0, 0
    for t in sorted(set(rc) & set(c)):
        wet_ref = wet_run = 0
        for i, h0 in rc[t].items():
            h1 = c[t][i]
            wet_ref += h0 > wet
            wet_run += h1 > wet
            if h0 > wet or h1 > wet:
                s += (h1 - h0) ** 2
                k += 1
                cmx = max(cmx, abs(h1 - h0))
        area = max(area, abs(wet_run - wet_ref))
    out["cells"] = (math.sqrt(s / max(k, 1)), cmx, area)
    tl = max(ra)
    out["vol"] = tuple(a[tl][x] - ra[tl][x] for x in ("surface", "network", "outflow"))
    out["ref_vol"] = tuple(ra[tl][x] for x in ("surface", "network", "outflow"))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--names")
    ap.add_argument("--wet", type=float, default=0.001)
    a = ap.parse_args()
    names = a.names.split(",") if a.names else [os.path.basename(r) for r in a.runs]
    ref = load(a.ref)
    sv, nv, ov = compare(ref, ref, a.wet)["ref_vol"]
    print(f"reference {os.path.basename(a.ref)}: at the end surface {sv:.2f} m³, network "
          f"{nv:.2f} m³, outflow {ov:.2f} m³")
    print("| run | manhole peak diff (m) | manhole worst RMS / max (m) | cell depth RMS / max (m) "
          "| wet cells diff (most) | surface / network / outflow diff at end (m³) |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for name, path in zip(names, a.runs):
        r = compare(ref, load(path), a.wet)
        p, rms, mx = r["mh"]
        crms, cmx, area = r["cells"]
        ds, dn, do = r["vol"]
        print(f"| {name} | {p:.3f} | {rms:.3f} / {mx:.3f} | {crms:.4f} / {cmx:.3f} | {area} "
              f"| {ds:+.2f} / {dn:+.2f} / {do:+.2f} |")
    sys.stdout.flush()


if __name__ == "__main__":
    main()

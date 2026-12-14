#!/usr/bin/env python3
"""Compare manhole depths of Inundate coupled runs on a small 1D/2D model (``make_models.py``).

usage: compare.py REF RUN [RUN ...] [--openswmm MODEL.out] [--nodes M1,M2,M3,M4,M5]

REF and each RUN are ``inundate couple`` results CSVs (one-minute rows). For each run and node
it prints the peak depth and the root-mean-square and largest difference from REF over the
report times. With ``--openswmm`` the OpenSWMM 6 ``.out`` of the same deck is compared too
(its report times are the end of each minute, as Inundate's rows after t = 0).
"""

import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                                "tools", "qaqc"))


def inundate(path, nodes):
    series = {n: {} for n in nodes}
    with open(path) as f:
        for row in csv.DictReader(f):
            if row["element_type"] == "node" and row["element_id"] in series:
                series[row["element_id"]][round(float(row["t"]))] = float(row["h"])
    return {n: s for n, s in series.items()}


def openswmm(path, nodes):
    from qaqc import swmmout

    o = swmmout.read(path)
    t = np.round((o.dates - o.dates[0]) * 86400.0 + 60.0).astype(int)
    return {n: dict(zip(t.tolist(), o.node["depth"][:, o.node_ids.index(n)].tolist()))
            for n in nodes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--openswmm")
    ap.add_argument("--nodes", default="M1,M2,M3,M4,M5")
    a = ap.parse_args()
    nodes = a.nodes.split(",")
    ref = inundate(a.ref, nodes)
    runs = [(p, inundate(p, nodes)) for p in a.runs]
    if a.openswmm:
        runs.append((a.openswmm, openswmm(a.openswmm, nodes)))
    print(f"reference {a.ref}: peaks " + ", ".join(f"{max(ref[n].values()):.3f}" for n in nodes))
    print("| run | " + " | ".join(nodes) + " | worst RMS | worst max |")
    print("| :--- |" + " ---: |" * (len(nodes) + 2))
    for p, s in runs:
        cells, rms_all, max_all = [], 0.0, 0.0
        for n in nodes:
            ts = sorted(set(s[n]) & set(ref[n]))
            d = np.array([s[n][t] - ref[n][t] for t in ts])
            rms, mx = float(np.sqrt(np.mean(d * d))), float(np.max(np.abs(d)))
            rms_all, max_all = max(rms_all, rms), max(max_all, mx)
            cells.append(f"{max(s[n].values()):.3f} ({rms:.3f}/{mx:.3f})")
        print(f"| {os.path.basename(p)} | " + " | ".join(cells)
              + f" | {rms_all:.3f} | {max_all:.3f} |")


if __name__ == "__main__":
    main()

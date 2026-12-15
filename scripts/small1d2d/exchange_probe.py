#!/usr/bin/env python3
"""Probe a manhole's surface-to-pipe exchange on a flat pond, in OpenSWMM 6 and in Inundate.

usage: exchange_probe.py WORK --inundate BIN [--rates 100,300,900] [--sizes 5]

A flat 60 m x 60 m square at z = 100 m (walls all round, n = 0.03), meshed with MeshKit, has one
manhole M1 at its centre (a mesh vertex, the vertex node map's CD 0.65 and AREA 1 m², rim at
the ground, invert 2 m below it). M1 drains through a 1.0 m pipe, 100 m long at 1 %, to a
free outfall. Rain at RATE mm/h falls for 40 minutes, so the exchange must reach the rain's
flow, RATE / 3.6e6 x 3,600 m² m³/s, with M1 well below its rim. The orifice the deck
asks for passes `0.65 x 1 x sqrt(2 g h)` at a surface depth h. The probe prints each engine's
exchange and its surface depth at M1 at 10, 20, 30 and 35 minutes.

OpenSWMM runs through `openswmm.engine.run`; its surface depth is the vertex depth of its 2D
output. Inundate runs the deck converted by `scripts/openswmm2d.py` (5 m cells), and its depth
is the cell holding M1. Every run is a few seconds.
"""

import argparse
import math
import os
import subprocess
import sys

import h5py
import meshkit
import numpy as np
from swmm.toolkit import output, shared_enum as se

HERE = os.path.dirname(os.path.abspath(__file__))
L = 60.0

DECK = """;; UNITS: SI (m)
[OPTIONS]
FLOW_UNITS CMS
INFILTRATION HORTON
FLOW_ROUTING DYNWAVE
LINK_OFFSETS DEPTH
ALLOW_PONDING NO
START_DATE 01/01/2024
START_TIME 00:00:00
REPORT_START_DATE 01/01/2024
REPORT_START_TIME 00:00:00
END_DATE 01/01/2024
END_TIME 00:45:00
REPORT_STEP 00:01:00
ROUTING_STEP 0:00:05
VARIABLE_STEP 0.75
MIN_SURFAREA 1.167

[RAINGAGES]
RG1 VOLUME 0:05 1.0 FILE "rain.dat" RG1 MM

[JUNCTIONS]
M1 98.0 2.0 0 0 0

[OUTFALLS]
OF1 97.0 FREE NO

[CONDUITS]
P1 M1 OF1 100.0 0.013 0 0 0 0

[XSECTIONS]
P1 CIRCULAR 1.0 0 0 0 1

[REPORT]
NODES ALL
LINKS ALL

[2D_OPTIONS]
MAX_TIMESTEP 10
DRY_DEPTH 0.0001
COUPLING_CD 0.65
RAINFALL_MODE NATURAL_NEIGHBOUR
REPORT_2D YES
INTEGRATOR EXPLICIT
CFL_NUMBER 0.7
LTS_TIERS 4
FROUDE_MAX 1.5
COUPLING_AREA AUTO
OUTPUT_FILE flat.2d.h5

[2D_MESH_FILE]
FILE flat.2dm

[COORDINATES]
M1 30.0 30.0
OF1 130.0 30.0

[SYMBOLS]
RG1 30 30
"""

TIMES = (10, 20, 30, 35)  # minutes


def write_case(d, rate, h):
    os.makedirs(d, exist_ok=True)
    pts = np.array([[0, 0], [L, 0], [L, L], [0, L], [L / 2, L / 2]])
    r = meshkit.run({"points": pts,
                     "paths": [{"kind": "outer", "vertices": [0, 1, 2, 3], "closed": True}],
                     "options": {"cells": "triangles", "maximum_size": h,
                                 "minimum_angle_degrees": 25.0}})
    v = np.array(r.vertices, copy=True)[:, :2]
    c = np.array(r.cells, copy=True)[:, :3].astype(int)
    j = int(np.argmin(np.hypot(v[:, 0] - L / 2, v[:, 1] - L / 2)))
    assert np.hypot(*(v[j] - L / 2)) < 1e-9
    with open(os.path.join(d, "flat.2dm"), "w") as f:
        f.write(";; UNITS: SI (m)\n[2D_VERTICES]\n")
        for x, y in v:
            f.write(f"{float(x)!r} {float(y)!r} 100.0\n")
        f.write("\n[2D_TRIANGLES]\n")
        for a, b, e in c:
            f.write(f"{a} {b} {e} 0.03\n")
        f.write(f"\n[2D_VERTEX_NODE_MAP]\n{j} M1 0.65 1\n")
    with open(os.path.join(d, "rain.dat"), "w") as f:
        for m in range(0, 60, 5):
            f.write(f"RG1 2024 1 1 0 {m} {rate / 12 if m < 40 else 0}\n")
    with open(os.path.join(d, "flat.inp"), "w") as f:
        f.write(DECK)
    return len(c)


def openswmm(d):
    subprocess.run([sys.executable, "-c", "import openswmm.engine as e; "
                    "e.run('flat.inp', 'flat.rpt', 'flat.out')"],
                   cwd=d, check=True, capture_output=True)
    f = h5py.File(os.path.join(d, "flat.2d.h5"), "r")
    v = int(np.argmin((f["Mesh2_node_x"][:] - L / 2) ** 2 + (f["Mesh2_node_y"][:] - L / 2) ** 2))
    h = output.init()
    output.open(h, os.path.join(d, "flat.out"))
    n = output.get_times(h, se.Time.NUM_PERIODS)
    lat = output.get_node_series(h, 0, se.NodeAttribute.LATERAL_INFLOW, 0, n - 1)
    out = [(lat[m - 1], float(f["Mesh2_node_depth"][m - 1, v])) for m in TIMES]
    output.close(h)
    return out


def inundate(d, binary):
    conv = os.path.join(d, "inundate")
    subprocess.run([sys.executable, os.path.join(HERE, "..", "openswmm2d.py"),
                    os.path.join(d, "flat.inp"), "mesh", conv, "--cell", "5", "--cell-px", "1",
                    "--runoff", "inundate"], check=True, capture_output=True)
    subprocess.run([binary, "couple", "coupling.json", "--threads", "1",
                    # the surface its recorded results used
                    "--implicit-surface", "--out", "out.csv"],
                   cwd=conv, check=True, capture_output=True)
    ex, depth = {}, {}
    with open(os.path.join(conv, "out.csv")) as f:
        head = f.readline().strip().split(",")
        col = {k: i for i, k in enumerate(head)}
        for line in f:
            r = line.rstrip("\n").split(",")
            t = float(r[col["t"]])
            if r[col["element_type"]] == "exchange":
                ex[t] = -float(r[col["Q"]])
            elif (r[col["element_type"]] == "cell" and abs(float(r[col["x"]]) - L / 2) < 2.6
                  and abs(float(r[col["y"]]) - L / 2) < 2.6):
                depth[t] = float(r[col["h"]])
    return [(ex.get(60.0 * m, math.nan), depth.get(60.0 * m, math.nan)) for m in TIMES]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--inundate", required=True)
    ap.add_argument("--rates", default="100,300,900")
    ap.add_argument("--sizes", default="5")
    a = ap.parse_args()
    print("| mesh (m) | rain (mm/h) | rain flow (m³/s) | minute | OpenSWMM Q | OpenSWMM h | "
          "orifice at OpenSWMM's h | Inundate Q | Inundate h |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for size in [float(s) for s in a.sizes.split(",")]:
        for rate in [float(s) for s in a.rates.split(",")]:
            d = os.path.join(a.work, f"h{size:g}_r{rate:g}")
            write_case(d, rate, size)
            o, i = openswmm(d), inundate(d, os.path.abspath(a.inundate))
            for m, (qo, ho), (qi, hi) in zip(TIMES, o, i):
                orf = 0.65 * math.sqrt(2 * 9.81 * max(ho, 0.0))
                print(f"| {size:g} | {rate:g} | {rate / 3.6e6 * L * L:.3f} | {m} | {qo:.3f} | "
                      f"{ho:.4f} | {orf:.3f} | {qi:.3f} | {hi:.4f} |")


if __name__ == "__main__":
    main()

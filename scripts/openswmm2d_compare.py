#!/usr/bin/env python3
"""Compare an Inundate coupled run of a converted OpenSWMM 6 model with OpenSWMM's own run.

usage: openswmm2d_compare.py COUPLING.json RESULTS.csv OPENSWMM.out OPENSWMM.2d.h5 TERRAIN T [T ...]

TERRAIN: the lidar the model was converted with (``openswmm2d.py``), or ``mesh`` for a
model converted from the mesh's own levels, whose surface is in the file's own coordinates.

T: seconds after the start, at report times both runs wrote. Printed per time:

- water stored on the surface and in the network, m³ (OpenSWMM's surface from its face
  depths times face areas; its network from its nodes' and links' volumes);
- the network's node depths: mean and largest absolute difference over all nodes, and over
  the nodes joined to the surface;
- the surface: area wetter than 3 cm in each, the share of it both agree is wet, and the
  water level difference at each triangle's centroid, over triangles wet in both.
"""

import csv
import json
import sys
from collections import defaultdict

import h5py
import numpy as np
import rasterio
from swmm.toolkit import output, shared_enum

FT = 0.3048
WET = 0.03  # m


def main():
    cj, res, out, h5, lidar = sys.argv[1:6]
    times = [float(t) for t in sys.argv[6:]]
    c = json.load(open(cj))
    sf = c["surface"]
    dx = sf["cell_size"]
    nx = round((sf["x1"] - sf["x0"]) / dx)
    coupled = {m["id"] for m in c["manholes"]}
    if lidar == "mesh":
        lx0 = ly0 = 0.0
    else:
        with rasterio.open(lidar) as src:
            lx0, ly0 = src.transform.c, src.transform.f - src.height * src.transform.a

    ours = defaultdict(dict)
    acc = defaultdict(dict)
    want = {f"{t:g}" for t in times}
    for r in csv.DictReader(open(res)):
        if r["t"] not in want:
            continue
        t = float(r["t"])
        if r["element_type"] == "node":
            ours[t][r["element_id"]] = float(r["h"])
        elif r["element_type"] == "cell":
            ours[t]["cell", int(r["element_id"][1:])] = (float(r["h"]), float(r["z"]))
        elif r["element_type"] == "account":
            acc[t][r["element_id"]] = float(r["V"])

    h = output.init()
    output.open(h, out)
    # The .out file's unit system: 0 US (feet), 1 SI. A surface converted from the mesh is in
    # the file's own coordinates, so the face centres need no shift.
    U = FT if output.get_units(h)[0] == 0 else 1.0
    if lidar == "mesh" and U != 1.0:
        sys.exit("a model converted from the mesh is compared in SI only")
    step = output.get_times(h, shared_enum.Time.REPORT_STEP)
    n_periods = output.get_times(h, shared_enum.Time.NUM_PERIODS)
    n_nodes = output.get_proj_size(h)[1]
    names = [output.get_elem_name(h, shared_enum.ElementType.NODE, i) for i in range(n_nodes)]
    f = h5py.File(h5)
    start = output.get_start_date(h)
    h5t = np.round((f["time"][:] - start) * 86400.0)
    fx = (f["Mesh2_face_x"][:] - lx0) * U if lidar == "mesh" else f["Mesh2_face_x"][:] - lx0 * FT
    fy = (f["Mesh2_face_y"][:] - ly0) * U if lidar == "mesh" else f["Mesh2_face_y"][:] - ly0 * FT
    area = f["Mesh2_face_area"][:]
    ci = np.floor((fx - sf["x0"]) / dx).astype(int)
    cj_ = np.floor((fy - sf["y0"]) / dx).astype(int)
    for t in times:
        # Periods end at the run's end, one report step apart (whatever the report start).
        k = n_periods - 1 - int(round((c["duration_s"] - t) / step))
        d = output.get_node_attribute(h, k, shared_enum.NodeAttribute.INVERT_DEPTH)
        theirs = {n: d[i] * U for i, n in enumerate(names)}
        sys_v = output.get_system_attribute(h, k, shared_enum.SystemAttribute.VOLUME_STORED)[0]
        kk = int(np.nonzero(h5t == t)[0][0])
        depth = f["Mesh2_face_depth"][kk]
        head = f["Mesh2_face_head"][kk]
        o = ours[t]
        d_all = [abs(o[n] - theirs[n]) for n in theirs if n in o]
        d_cpl = [abs(o[n] - theirs[n]) for n in coupled if n in o]
        cell = [o["cell", j * nx + i] for i, j in zip(ci, cj_)]
        our_h = np.array([v[0] for v in cell])
        our_level = np.array([v[0] + v[1] for v in cell])
        we, th = our_h > WET, depth > WET
        both = we & th
        print(f"t = {t:g} s")
        print(f"  stored: Inundate surface {acc[t].get('surface', float('nan')):.0f} m³, network "
              f"{acc[t].get('network', float('nan')):.0f} m³; OpenSWMM surface "
              f"{float((depth.clip(0) * area).sum()):.0f} m³"
              f", network {sys_v * U ** 3:.0f} m³")
        print(f"  node depth |diff|: all {len(d_all)} nodes mean {np.mean(d_all):.3f} m, max "
              f"{np.max(d_all):.3f} m; coupled {len(d_cpl)} mean {np.mean(d_cpl):.3f} m, max "
              f"{np.max(d_cpl):.3f} m")
        print(f"  wet (> {WET} m) area at centroids: Inundate {area[we].sum():.0f} m², OpenSWMM "
              f"{area[th].sum():.0f} m², both {area[both].sum():.0f} m²")
        if both.any():
            dl = our_level[both] - head[both]
            print(f"  level diff where both wet: mean {dl.mean():+.3f} m, mean |·| "
                  f"{np.abs(dl).mean():.3f} m, p90 |·| {np.percentile(np.abs(dl), 90):.3f} m")


if __name__ == "__main__":
    main()

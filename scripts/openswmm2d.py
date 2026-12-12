#!/usr/bin/env python3
"""Convert an OpenSWMM 6 1D-2D model to an Inundate coupled model (spec 7, surfaces from terrain).

usage: openswmm2d.py MODEL.inp LIDAR.tif OUT_DIR [--cell-px 8] [--duration S] [--every 60]

Inputs: the OpenSWMM ``.inp`` with its ``[2D_MESH_FILE]`` (a ``.2dm`` in US feet), and a
lidar GeoTIFF in the mesh's coordinates and feet. Written to OUT_DIR:

- ``bed.asc``: the lidar on Inundate's subgrid, in metres. Pixels outside the mesh are a wall
  (100 m above the highest ground), so the mesh outline is the model's closed edge. Lidar
  pixels without data inside the mesh take the mesh's own vertex levels, linearly.
- ``n.asc``: Manning's n per cell, the mean over the cell's pixels inside the mesh of the
  triangle each lies in (0.05 for a cell wholly outside, which holds no water).
- ``network.inp``: the 1D network, without hydrology and the 2D sections, with
  ``ALLOW_PONDING NO``. The runoff EPA SWMM 5.2.4 computes for the file, with its external
  inflows, enters each node as an ``[INFLOWS]`` time series sampled every ``--every`` s.
- ``coupling.json``: the surface, manholes and outflow points.

Mapping, and the choices it makes where OpenSWMM's own law is not documented:

- Coordinates: feet times 0.3048, from the lidar's south-west corner. Levels: feet times
  0.3048, as Inundate reads the ``.inp``.
- Cells are ``--cell-px`` lidar pixels a side, over the mesh's bounding box and one more
  cell around it, within the lidar.
- ``[2D_VERTEX_NODE_MAP]`` rows (vertex, node, CD, area) become manholes at the vertex:
  crest = the node's rim (invert plus full depth), orifice coefficient = CD, weir
  coefficient 0.5, area = AREA in ft², or 12.566 ft² (a 4 ft manhole, the file's
  MIN_SURFAREA) where AREA is absent (OpenSWMM's ``COUPLING_AREA AUTO``), and the perimeter
  of a circle of that area.
- ``NORMAL_FLOW`` edges (triangle, edge k the side facing vertex k) become outflow
  points: width = the edge's length, slope = PARAM_1, placed a quarter of the way from the
  edge's midpoint towards its triangle's centroid.
"""

import argparse
import warnings
import json
import math
import os
import re
import sys

import numpy as np
import rasterio
from matplotlib.tri import LinearTriInterpolator, Triangulation

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import swmm_reference  # noqa: E402

FT = 0.3048
DROP = {"SUBCATCHMENTS", "SUBAREAS", "INFILTRATION", "RAINGAGES", "EVAPORATION", "POLYGONS",
        "TAGS", "LID_USAGE", "LID_CONTROLS", "GROUNDWATER", "AQUIFERS", "SNOWPACKS",
        "COVERAGES", "LOADINGS", "BUILDUP", "WASHOFF", "LANDUSES", "POLLUTANTS", "INFLOWS"}


def sections(path):
    out, name = [], None
    for line in open(path, encoding="utf-8", errors="replace"):
        m = re.match(r"\s*\[([^\]]+)\]", line)
        if m:
            name = m.group(1).upper()
            out.append([name, [line]])
        elif name is None:
            out.append([None, [line]])
        else:
            out[-1][1].append(line)
    return out


def rows(lines):
    for line in lines[1:]:
        s = line.split(";")[0].split()
        if s:
            yield s


def swmm5_deck(secs, inp, path):
    """The file as EPA SWMM 5.2.4 reads it: no 2D sections, rain files made absolute."""
    base = os.path.dirname(os.path.abspath(inp))
    with open(path, "w") as f:
        for name, lines in secs:
            if name and name.startswith("2D_"):
                continue
            for line in lines:
                if name == "RAINGAGES" and " FILE " in line:
                    line = re.sub(r'FILE\s+"([^"]+)"',
                                  lambda m: f'FILE "{os.path.join(base, m.group(1))}"', line)
                f.write(line)


def mesh(path):
    verts, tris, nmap, bcs, sec = [], [], [], [], None
    for line in open(path):
        s = line.split(";")[0].split()
        if not s:
            continue
        if s[0].startswith("["):
            sec = s[0].strip("[]").upper()
            continue
        if sec == "2D_VERTICES":
            verts.append([float(v) for v in s[:3]])
        elif sec == "2D_TRIANGLES":
            tris.append(([int(v) for v in s[:3]], float(s[3])))
        elif sec == "2D_VERTEX_NODE_MAP":
            nmap.append((int(s[0]), s[1], float(s[2]), float(s[3]) if len(s) > 3 else None))
        elif sec == "2D_BOUNDARY_CONDITIONS":
            bcs.append((int(s[0]), int(s[1]), s[2].upper(), float(s[3])))
    return np.array(verts), tris, nmap, bcs


def write_asc(path, a, x0, y0, s, fmt):
    """a[row from the south, col]."""
    with open(path, "w") as f:
        f.write(f"ncols {a.shape[1]}\nnrows {a.shape[0]}\nxllcorner {x0!r}\n"
                f"yllcorner {y0!r}\ncellsize {s!r}\nNODATA_value -9999\n")
        for r in a[::-1]:
            f.write(" ".join(fmt % v for v in r) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("lidar")
    ap.add_argument("out")
    ap.add_argument("--cell-px", type=int, default=8)
    ap.add_argument("--duration", type=float, default=None, help="s; default the file's")
    ap.add_argument("--every", type=float, default=60.0)
    ap.add_argument("--output-interval", type=float, default=300.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    secs = sections(a.inp)
    sec = {n: lines for n, lines in secs if n}
    mesh_file = next(rows(sec["2D_MESH_FILE"]))[1]
    verts, tris, nmap, bcs = mesh(os.path.join(os.path.dirname(a.inp), mesh_file))
    tri_v = np.array([t[0] for t in tris])
    tri_n = np.array([t[1] for t in tris])

    # Grid over the mesh's bounding box, in whole cells of lidar pixels.
    with rasterio.open(a.lidar) as src:
        z = src.read(1).astype(float)  # row 0 north
        nodata = src.nodata
        px = src.transform.a
        assert abs(src.transform.e + px) < 1e-9, "lidar pixels must be square, north up"
        lx0, ly1 = src.transform.c, src.transform.f
        lrows, lcols = z.shape
    ly0 = ly1 - lrows * px
    cell = a.cell_px * px
    # One cell more on each side: a vertex on the box's edge is inside a cell.
    c0 = math.floor((verts[:, 0].min() - lx0) / cell) - 1
    c1 = math.floor((verts[:, 0].max() - lx0) / cell) + 2
    r0 = math.floor((verts[:, 1].min() - ly0) / cell) - 1
    r1 = math.floor((verts[:, 1].max() - ly0) / cell) + 2
    c0, r0 = max(c0, 0), max(r0, 0)
    c1, r1 = min(c1, lcols // a.cell_px), min(r1, lrows // a.cell_px)
    nx, ny = c1 - c0, r1 - r0
    m = a.cell_px
    # Pixels of the grid, rows from the south.
    pr0, pc0 = r0 * m, c0 * m
    sub = z[::-1][pr0:pr0 + ny * m, pc0:pc0 + nx * m].copy()
    if nodata is not None:
        sub[sub == nodata] = np.nan
    xs = lx0 + (pc0 + np.arange(nx * m) + 0.5) * px
    ys = ly0 + (pr0 + np.arange(ny * m) + 0.5) * px
    gx, gy = np.meshgrid(xs, ys)
    tr = Triangulation(verts[:, 0], verts[:, 1], tri_v)
    which = tr.get_trifinder()(gx, gy)
    inside = which >= 0
    fill = inside & ~np.isfinite(sub)
    if fill.any():
        sub[fill] = LinearTriInterpolator(tr, verts[:, 2])(gx[fill], gy[fill])
    bed = sub * FT
    wall = np.nanmax(bed[inside]) + 100.0
    bed[~inside] = wall
    assert np.isfinite(bed).all()
    npx = np.where(inside, tri_n[np.maximum(which, 0)], np.nan)
    blocks = npx.reshape(ny, m, nx, m)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ncell = np.nanmean(blocks, axis=(1, 3))
    ncell[~np.isfinite(ncell)] = 0.05

    s_m = px * FT
    write_asc(os.path.join(a.out, "bed.asc"), bed, pc0 * s_m, pr0 * s_m, s_m, "%.4f")
    write_asc(os.path.join(a.out, "n.asc"), ncell, c0 * m * s_m, r0 * m * s_m, m * s_m, "%.5f")
    to_m = lambda x, y: ((x - lx0) * FT, (y - ly0) * FT)  # noqa: E731

    # Network: runoff and external inflows as node inflow series.
    opts = {r[0].upper(): " ".join(r[1:]) for r in rows(sec["OPTIONS"])}
    swmm5 = os.path.join(a.out, "_swmm5.inp")
    swmm5_deck(secs, a.inp, swmm5)
    lat = os.path.join(a.out, "_latflow.csv")
    swmm_reference.latflow(swmm5, lat, 0.0)
    raw = {}
    for line in open(lat).read().splitlines()[1:]:
        t, node, q = line.split(",")
        raw.setdefault(node, []).append((float(t), float(q)))
    # EPA SWMM's steps vary; sample each node's inflow at every --every s, linearly.
    series = {}
    for node, pts in raw.items():
        t, q = np.array(pts).T
        tt = np.arange(0.0, t[-1] + 1e-9, a.every)
        qq = np.interp(tt, t, q)
        if np.any(qq != 0.0):
            series[node] = list(zip(tt.tolist(), qq.tolist()))
    with open(os.path.join(a.out, "network.inp"), "w") as f:
        for name, lines in secs:
            if name in DROP or (name and name.startswith("2D_")):
                continue
            if name == "OPTIONS":
                f.write(lines[0])
                for line in lines[1:]:
                    key = line.split(";")[0].split()
                    if key and key[0].upper() == "ALLOW_PONDING":
                        f.write("ALLOW_PONDING         NO\n")
                    elif key and key[0].upper() == "INFILTRATION":
                        continue
                    else:
                        f.write(line)
                continue
            if name == "TIMESERIES":
                f.writelines(lines)
                for node, pts in series.items():
                    for k in range(0, len(pts), 8):
                        f.write(f"lat_{node} " + " ".join(f"{t / 3600:.6f} {q!r}" for t, q in pts[k:k + 8]) + "\n")
                f.write("\n[INFLOWS]\n;;Node Constituent TimeSeries Type Mfactor Sfactor Baseline\n")
                for node in series:
                    f.write(f"{node} FLOW lat_{node} FLOW 1.0 1.0 0\n")
                f.write("\n")
                continue
            f.writelines(lines)

    # Nodes' rims, for the manhole crests.
    rim = {}
    for r in rows(sec["JUNCTIONS"]):
        rim[r[0]] = (float(r[1]) + float(r[2]) + float(r[4] if len(r) > 4 else 0)) * FT
    for r in rows(sec.get("STORAGE", [""])):
        rim[r[0]] = (float(r[1]) + float(r[2])) * FT
    auto = float(opts.get("MIN_SURFAREA", "12.566"))
    manholes = []
    for v, node, cd, area in nmap:
        if node not in rim:
            sys.exit(f"vertex {v}: node {node} is not a junction or storage unit")
        x, y = to_m(*verts[v, :2])
        area_m2 = (area if area is not None else auto) * FT * FT
        manholes.append({"id": node, "x": x, "y": y, "crest": rim[node],
                         "perimeter": 2.0 * math.sqrt(math.pi * area_m2), "area": area_m2,
                         "cw": 0.5, "co": cd})

    # Outflow points from the NORMAL_FLOW edges, which must be the mesh's outer edges.
    edges = {}
    for t, (vs, _) in enumerate(tris):
        for k in range(3):
            e = tuple(sorted((vs[k], vs[(k + 1) % 3])))
            edges[e] = edges.get(e, 0) + 1
    outflows = []
    for t, k, kind, p in bcs:
        if kind != "NORMAL_FLOW":
            sys.exit(f"boundary {kind} is not converted")
        vs = tris[t][0]
        e = (vs[(k + 1) % 3], vs[(k + 2) % 3])  # edge k faces vertex k
        if edges[tuple(sorted(e))] != 1:
            sys.exit(f"triangle {t} edge {k} is not on the mesh's outline")
        mid = (verts[e[0], :2] + verts[e[1], :2]) / 2
        cen = verts[list(vs), :2].mean(axis=0)
        x, y = to_m(*(mid + 0.25 * (cen - mid)))
        w = float(np.hypot(*(verts[e[0], :2] - verts[e[1], :2]))) * FT
        outflows.append({"x": x, "y": y, "width": w, "slope": p})

    start = opts["START_TIME"].split(":")
    end = opts["END_TIME"].split(":")
    dur = a.duration or (sum(float(v) * f for v, f in zip(end, (3600, 60, 1)))
                         - sum(float(v) * f for v, f in zip(start, (3600, 60, 1))))
    coupling = {
        "surface": {"x0": c0 * cell * FT, "x1": c1 * cell * FT, "y0": r0 * cell * FT,
                    "y1": r1 * cell * FT, "cell_size": cell * FT, "sub": m,
                    "manning_n": {"ascii_grid": "n.asc"},
                    "bed": {"type": "ascii_grid", "path": "bed.asc"},
                    "boundaries": {"left": "wall", "right": "wall", "top": "wall",
                                   "bottom": "wall"}},
        "manholes": manholes,
        "network_inp": "network.inp",
        "outflows": outflows,
        "duration_s": dur,
        "output_interval_s": a.output_interval,
    }
    json.dump(coupling, open(os.path.join(a.out, "coupling.json"), "w"), indent=1)
    vol = sum(sum((t1 - t0) * (q0 + q1) / 2 for (t0, q0), (t1, q1) in zip(p, p[1:]))
              for p in series.values())
    print(f"grid {nx} x {ny} cells of {cell * FT:.3f} m ({m} x {m} pixels); "
          f"{int(inside.sum())} of {inside.size} pixels in the mesh; {int(fill.sum())} filled")
    print(f"{len(manholes)} manholes ({sum(1 for r in nmap if r[3] is None)} AUTO area); "
          f"{len(outflows)} outflow points; {len(series)} inflow series, "
          f"{vol * FT ** 3:.1f} m³ over the run")


if __name__ == "__main__":
    main()

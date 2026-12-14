#!/usr/bin/env python3
"""Convert an OpenSWMM 6 1D-2D model to an Inundate coupled model (spec 7, surfaces from terrain).

usage: openswmm2d.py MODEL.inp TERRAIN OUT_DIR [--cell-px 8] [--cell M] [--duration S]
                     [--every 60] [--runoff swmm5|inundate] [--output-interval 300]

Inputs: the OpenSWMM ``.inp`` with its ``[2D_MESH_FILE]`` (a ``.2dm``, in the file's units:
US feet for CFS, GPM and MGD, metres otherwise), and TERRAIN: a lidar GeoTIFF in the mesh's
coordinates and units, or the word ``mesh`` to take the ground from the mesh's own vertex
levels, linearly over its triangles, on pixels of ``--cell`` / ``--cell-px``. Written to OUT_DIR:

- ``bed.asc``: the ground on Inundate's subgrid, in metres. Pixels outside the mesh are a wall
  (100 m above the highest ground), so the mesh outline is the model's closed edge. Lidar
  pixels without data inside the mesh take the mesh's own vertex levels, linearly.
- ``n.asc``: Manning's n per cell, the mean over the cell's pixels inside the mesh of the
  triangle each lies in (0.05 for a cell wholly outside, which holds no water).
- ``network.inp``: the 1D network without the 2D sections. With ``--runoff swmm5`` (the
  default) it has no hydrology and ``ALLOW_PONDING NO``: the runoff EPA SWMM 5.2.4 computes for
  the file, with its external inflows, enters each node as an ``[INFLOWS]`` time series sampled
  every ``--every`` s. With ``--runoff inundate`` it keeps the file's hydrology (subcatchments,
  rain gages, dry-weather flow), which Inundate computes itself, and its rain files are copied
  beside it. Either way, OpenSWMM's own options are dropped and ``FLOW_ROUTING`` is
  ``DYNWAVE``, and what Inundate cannot read yet is changed and listed in
  ``network_changes.txt``: flap gates on conduits (``[LOSSES]``) and weirs are dropped, and
  outlet rating curves that fall are replaced by their running maximum.
- ``coupling.json``: the surface, manholes, outflow points, outfalls onto the surface and
  rain on the surface.
- ``rain_<gage>.asc``: each rain gage's share of each cell, for rain on the surface.

Mapping, and the choices it makes where OpenSWMM's own law is not documented:

- Coordinates: in US units, feet times 0.3048 from the lidar's south-west corner; in SI, the
  file's own metres (so the surface lies in the model's coordinate system). Levels: in metres,
  as Inundate reads the ``.inp``.
- Cells are ``--cell-px`` lidar pixels a side, over the mesh's bounding box and one more
  cell around it, within the lidar.
- ``[2D_VERTEX_NODE_MAP]`` rows (vertex index or tag, node, CD, area) become manholes at the
  vertex, ``[2D_TRIANGLE_NODE_MAP]`` rows at the triangle's centroid, and
  ``[2D_NODE_COUPLING]`` ``MANHOLE`` rows for nodes no map joins at the node's own
  coordinates with the file's ``COUPLING_CD``: crest = the node's rim (invert plus full depth plus surcharge depth),
  orifice coefficient = CD, area = AREA in the file's units squared, or
  the file's MIN_SURFAREA (12.566 ft², a 4 ft manhole, if absent) where AREA is absent
  (OpenSWMM's ``COUPLING_AREA AUTO``), and the perimeter of a circle of that area. The law
  follows ``[2D_OPTIONS] COUPLING_LAW``: the orifice alone for ``ORIFICE``, OpenSWMM's default
  (no ``cw``), or the lesser of the orifice and a weir of coefficient 0.5 for ``WEIR_ORIFICE``.
  With the orifice alone it warns: a manhole exchanges with one cell, and with the orifice
  alone the result depends strongly on that cell's size (on the small 1D/2D model, M4 and M5
  peak at about 2.05 m on 10.5 to 2.6 m cells, 1.38 m on 1.3 m cells and 0.5 m on 0.64 m
  cells; ``docs/results/small1d2d-grid-study.md``). ``--inlet-footprint`` spreads each manhole's
  exchange over the cells under its opening (spec 7), which holds M4 and M5 within about 0.2 m
  from 10.5 m to 1.3 m cells with either law; with it the warning is not given.
- Outfalls named in a node map, or whose coordinates lie inside the mesh, discharge onto the
  surface (OpenSWMM's tailwater coupling): the cell holding the point is their tailwater.
- Rain on the surface (``[2D_OPTIONS] RAINFALL_MODE`` other than ``NONE``): each gage of the
  ``[SYMBOLS]`` section rains on each cell with inverse-distance weights (power 2, from the
  cell's centre), times the share of the cell's pixels inside the mesh. OpenSWMM falls back
  to these weights for natural-neighbour interpolation where cells lie outside the gages' hull
  (every cell, with two gages). The intensity is the gage's ``FILE`` record (``VOLUME`` or
  ``INTENSITY``, ``MM`` or ``IN``) times its rain scale factor, held over each recording
  interval.
- ``NORMAL_FLOW`` edges (triangle, edge k the side facing vertex k) become outflow
  points: width = the edge's length, slope = PARAM_1, placed a quarter of the way from the
  edge's midpoint towards its triangle's centroid.
"""

import argparse
import datetime
import json
import math
import warnings
import os
import re
import sys

import numpy as np
import rasterio
from matplotlib.tri import LinearTriInterpolator, Triangulation

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import swmm_reference  # noqa: E402

FT = 0.3048
US_FLOW = {"CFS", "GPM", "MGD"}
# OpenSWMM 6 options EPA SWMM 5.2.4 (and so Inundate) does not read.
SWMM5_OPTIONS = {
    "FLOW_UNITS", "INFILTRATION", "FLOW_ROUTING", "LINK_OFFSETS", "MIN_SLOPE", "ALLOW_PONDING",
    "SKIP_STEADY_STATE", "IGNORE_RAINFALL", "IGNORE_SNOWMELT", "IGNORE_GROUNDWATER", "IGNORE_RDII",
    "IGNORE_ROUTING", "IGNORE_QUALITY", "START_DATE", "START_TIME", "REPORT_START_DATE",
    "REPORT_START_TIME", "END_DATE", "END_TIME", "SWEEP_START", "SWEEP_END", "DRY_DAYS",
    "REPORT_STEP", "WET_STEP", "DRY_STEP", "ROUTING_STEP", "RULE_STEP", "INERTIAL_DAMPING",
    "NORMAL_FLOW_LIMITED", "FORCE_MAIN_EQUATION", "SURCHARGE_METHOD", "VARIABLE_STEP",
    "LENGTHENING_STEP", "MIN_SURFAREA", "MAX_TRIALS", "HEAD_TOLERANCE", "SYS_FLOW_TOL",
    "LAT_FLOW_TOL", "MINIMUM_STEP", "THREADS", "TEMPDIR",
}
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
    """Vertices (x, y, z), triangles ((v0, v1, v2), n), quads ((v0..v3), n), vertex tags,
    vertex and triangle node maps (where, node, CD, AREA or None) and boundary conditions."""
    verts, tris, quads, tags, nmap, tmap, bcs, sec = [], [], [], {}, [], [], [], None
    for line in open(path):
        s = line.split(";")[0].split()
        if not s:
            continue
        if s[0].startswith("["):
            sec = s[0].strip("[]").upper()
            continue
        if sec == "2D_VERTICES":
            verts.append([float(v) for v in s[:3]])
            if len(s) > 3:
                tags[s[3]] = len(verts) - 1
        elif sec == "2D_TRIANGLES":
            tris.append(([int(v) for v in s[:3]], float(s[3])))
        elif sec == "2D_QUADS":
            quads.append(([int(v) for v in s[:4]], float(s[4])))
        elif sec in ("2D_VERTEX_NODE_MAP", "2D_TRIANGLE_NODE_MAP"):
            row = (s[0], s[1], float(s[2]), float(s[3]) if len(s) > 3 and s[3] != "*" else None)
            (nmap if sec == "2D_VERTEX_NODE_MAP" else tmap).append(row)
        elif sec == "2D_BOUNDARY_CONDITIONS":
            bcs.append((int(s[0]), int(s[1]), s[2].upper(), float(s[3])))
    return np.array(verts), tris, quads, tags, nmap, tmap, bcs


def write_asc(path, a, x0, y0, s, fmt):
    """a[row from the south, col]."""
    with open(path, "w") as f:
        f.write(f"ncols {a.shape[1]}\nnrows {a.shape[0]}\nxllcorner {x0!r}\n"
                f"yllcorner {y0!r}\ncellsize {s!r}\nNODATA_value -9999\n")
        for r in a[::-1]:
            f.write(" ".join(fmt % v for v in r) + "\n")


def clock(v):
    p = [float(x) for x in v.split(":")]
    return sum(a * b for a, b in zip(p, (3600, 60, 1)))


def mdy(v):
    m, d, y = (int(x) for x in v.replace("-", "/").split("/"))
    return datetime.date(y, m, d)


def compat_network(secs, keep, out_path, changes):
    """The network as Inundate reads it: ``keep(name)`` picks the sections; OpenSWMM's options,
    flap gates and falling ratings are changed and logged in ``changes``."""
    rating, falling, run = set(), set(), {}
    for r in rows(dict((n, ls) for n, ls in secs if n).get("CURVES", [""])):
        if len(r) == 4 and r[1].upper() == "RATING":
            rating.add(r[0])
    curves = {}
    for r in rows(dict((n, ls) for n, ls in secs if n).get("CURVES", [""])):
        curves.setdefault(r[0], []).append(float(r[-1]))
    for c in rating:
        ys = curves[c]
        if any(b < a for a, b in zip(ys, ys[1:])):
            falling.add(c)
    with open(out_path, "w") as f:
        for name, lines in secs:
            if not keep(name):
                continue
            if name == "LOSSES":
                for r in rows(lines):
                    changes.append(f"[LOSSES] dropped: {' '.join(r)}")
                continue
            f.write(lines[0] if name else "")
            for line in (lines[1:] if name else lines):
                key = line.split(";")[0].split()
                if name == "OPTIONS" and key:
                    if key[0].upper() not in SWMM5_OPTIONS:
                        changes.append(f"[OPTIONS] dropped (OpenSWMM only): {' '.join(key)}")
                        continue
                    if key[0].upper() == "FLOW_ROUTING" and key[1].upper() != "DYNWAVE":
                        changes.append(f"[OPTIONS] FLOW_ROUTING {key[1]} -> DYNWAVE")
                        line = "FLOW_ROUTING         DYNWAVE\n"
                elif name == "WEIRS" and len(key) > 6 and key[6].upper() == "YES":
                    changes.append(f"[WEIRS] {key[0]}: flap gate YES -> NO")
                    key[6] = "NO"
                    line = " ".join(key) + "\n"
                elif name == "CURVES" and key and key[0] in falling:
                    y = float(key[-1])
                    r = max(run.get(key[0], -math.inf), y)
                    run[key[0]] = r
                    if r != y:
                        changes.append(f"[CURVES] {key[0]} at {key[-2]}: {y!r} -> {r!r} "
                                       "(running maximum of a falling rating)")
                        key[-1] = repr(r)
                        line = " ".join(key) + "\n"
                f.write(line)


def gage_series(r, base, start, end, us):
    """A rain gage's ``FILE`` record as an intensity step function [(t s, m/s)] from the start
    (OpenSWMM's tenth field scales it)."""
    fmt, interval = r[1].upper(), clock(r[2]) if ":" in r[2] else float(r[2]) * 3600
    if r[4].upper() != "FILE":
        sys.exit(f"rain gage {r[0]}: only FILE gages are converted")
    path, station, units = os.path.join(base, r[5].strip('"')), r[6], r[7].upper()
    scale = float(r[9]) if len(r) > 9 else 1.0
    to_m = (0.001 if units == "MM" else 0.0254) * scale
    vals = []
    for line in open(path):
        f = line.split()
        if len(f) < 7 or f[0] != station:
            continue
        t = (datetime.datetime(int(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5]))
             - start).total_seconds()
        if t < -interval or t > end:
            continue
        v = float(f[6]) * to_m
        vals.append((t, v / interval if fmt == "VOLUME" else v / 3600.0 if fmt == "INTENSITY"
                     else sys.exit(f"rain gage {r[0]}: format {fmt} is not converted")))
    pts = []
    for k, (t, i) in enumerate(vals):
        if pts and pts[-1][0] >= t:
            sys.exit(f"rain gage {r[0]}: times must increase")
        pts.append([t, i])
        if k + 1 == len(vals) or vals[k + 1][0] > t + interval + 1e-6:
            pts.append([t + interval, 0.0])
    if pts and pts[0][0] < 0:  # the interval holding the start
        first = [p for p in pts if p[0] <= 0][-1]
        pts = [[0.0, first[1]]] + [p for p in pts if p[0] > 0]
    return pts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("terrain", help="lidar GeoTIFF, or 'mesh' for the mesh's vertex levels")
    ap.add_argument("out")
    ap.add_argument("--cell-px", type=int, default=8)
    ap.add_argument("--cell", type=float, default=None,
                    help="cell size in the file's units (terrain 'mesh' only)")
    ap.add_argument("--duration", type=float, default=None, help="s; default the file's")
    ap.add_argument("--every", type=float, default=60.0)
    ap.add_argument("--output-interval", type=float, default=300.0)
    ap.add_argument("--runoff", choices=["swmm5", "inundate"], default="swmm5")
    ap.add_argument("--inlet-footprint", action="store_true",
                    help="spread each manhole's exchange over the cells under its opening (spec 7)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    secs = sections(a.inp)
    sec = {n: lines for n, lines in secs if n}
    opts = {r[0].upper(): " ".join(r[1:]) for r in rows(sec["OPTIONS"])}
    us = opts.get("FLOW_UNITS", "CFS").upper() in US_FLOW
    U = FT if us else 1.0
    opts2d = {r[0].upper(): " ".join(r[1:]) for r in rows(sec.get("2D_OPTIONS", [""]))}
    mesh_file = next(rows(sec["2D_MESH_FILE"]))[1]
    verts, tris, quads, tags, nmap, tmap, bcs = mesh(os.path.join(os.path.dirname(a.inp), mesh_file))
    # Triangles for locating pixels: the mesh's own, then each quad as two.
    loc = [t[0] for t in tris] + [q for (v, _) in quads for q in ([v[0], v[1], v[2]], [v[0], v[2], v[3]])]
    loc_n = [t[1] for t in tris] + [n for (_, n) in quads for _ in (0, 1)]
    tri_v = np.array(loc)
    tri_n = np.array(loc_n)

    if a.terrain == "mesh":
        if not a.cell:
            sys.exit("terrain 'mesh' needs --cell")
        px = a.cell / a.cell_px
        lx0 = ly0 = 0.0  # the file's own coordinates
        lcols = lrows = None
        z = None
    else:
        with rasterio.open(a.terrain) as src:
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
    if z is not None:
        c0, r0 = max(c0, 0), max(r0, 0)
        c1, r1 = min(c1, lcols // a.cell_px), min(r1, lrows // a.cell_px)
    nx, ny = c1 - c0, r1 - r0
    m = a.cell_px
    # Pixels of the grid, rows from the south.
    pr0, pc0 = r0 * m, c0 * m
    if z is not None:
        sub = z[::-1][pr0:pr0 + ny * m, pc0:pc0 + nx * m].copy()
        if nodata is not None:
            sub[sub == nodata] = np.nan
    else:
        sub = np.full((ny * m, nx * m), np.nan)
    xs = lx0 + (pc0 + np.arange(nx * m) + 0.5) * px
    ys = ly0 + (pr0 + np.arange(ny * m) + 0.5) * px
    gx, gy = np.meshgrid(xs, ys)
    tr = Triangulation(verts[:, 0], verts[:, 1], tri_v)
    finder = tr.get_trifinder()
    which = finder(gx, gy)
    inside = which >= 0
    fill = inside & ~np.isfinite(sub)
    if fill.any():
        sub[fill] = LinearTriInterpolator(tr, verts[:, 2])(gx[fill], gy[fill])
    bed = sub * U
    wall = np.nanmax(bed[inside]) + 100.0
    bed[~inside] = wall
    assert np.isfinite(bed).all()
    npx = np.where(inside, tri_n[np.maximum(which, 0)], np.nan)
    blocks = npx.reshape(ny, m, nx, m)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ncell = np.nanmean(blocks, axis=(1, 3))
    ncell[~np.isfinite(ncell)] = 0.05
    share_in = inside.reshape(ny, m, nx, m).mean(axis=(1, 3))

    s_m = px * U
    write_asc(os.path.join(a.out, "bed.asc"), bed, (lx0 + pc0 * px) * U if not us else pc0 * s_m,
              (ly0 + pr0 * px) * U if not us else pr0 * s_m, s_m, "%.4f")
    gx0 = (lx0 + c0 * cell) * U if not us else c0 * m * s_m
    gy0 = (ly0 + r0 * cell) * U if not us else r0 * m * s_m
    write_asc(os.path.join(a.out, "n.asc"), ncell, gx0, gy0, m * s_m, "%.5f")

    def to_m(x, y):
        return ((x - lx0) * U, (y - ly0) * U) if us else (x, y)

    # Network.
    changes = []
    start_dt = datetime.datetime.combine(mdy(opts["START_DATE"]), datetime.time()) + \
        datetime.timedelta(seconds=clock(opts.get("START_TIME", "0:00:00")))
    end_dt = datetime.datetime.combine(mdy(opts["END_DATE"]), datetime.time()) + \
        datetime.timedelta(seconds=clock(opts.get("END_TIME", "0:00:00")))
    dur = a.duration or (end_dt - start_dt).total_seconds()
    net = os.path.join(a.out, "network.inp")
    base = os.path.dirname(os.path.abspath(a.inp))
    if a.runoff == "inundate":
        compat_network(secs, lambda n: not (n and n.startswith("2D_")), net, changes)
        for r in rows(sec.get("RAINGAGES", [""])):
            if len(r) > 5 and r[4].upper() == "FILE":
                src = os.path.join(base, r[5].strip('"'))
                dst = os.path.join(a.out, os.path.basename(src))
                if os.path.abspath(src) != os.path.abspath(dst):
                    open(dst, "wb").write(open(src, "rb").read())
        series = {}
    else:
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
        with open(net, "w") as f:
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
    with open(os.path.join(a.out, "network_changes.txt"), "w") as f:
        f.write("".join(c + "\n" for c in changes))

    # Nodes' rims, for the manhole crests, and their coordinates.
    rim = {}
    for r in rows(sec["JUNCTIONS"]):
        rim[r[0]] = (float(r[1]) + float(r[2]) + float(r[4] if len(r) > 4 else 0)) * U
    for r in rows(sec.get("STORAGE", [""])):
        rim[r[0]] = (float(r[1]) + float(r[2])) * U
    xy = {r[0]: (float(r[1]), float(r[2])) for r in rows(sec.get("COORDINATES", [""]))}
    auto = float(opts.get("MIN_SURFAREA", "12.566" if us else "1.167"))
    cd0 = float(opts2d.get("COUPLING_CD", "0.65"))
    # OpenSWMM's default exchange law is the orifice alone (``COUPLING_LAW ORIFICE``, "legacy"
    # in its GUI); ``WEIR_ORIFICE`` is its regime-aware weir and orifice, approximated here by
    # Inundate's lesser of the two with weir coefficient 0.5.
    law = opts2d.get("COUPLING_LAW", "ORIFICE").upper()
    if law not in ("ORIFICE", "WEIR_ORIFICE"):
        sys.exit(f"[2D_OPTIONS] COUPLING_LAW {law} is not converted")
    vtx = lambda k: tags[k] if k in tags else int(k)  # noqa: E731
    pts_maps = [(verts[vtx(v), :2], node, cd, area) for v, node, cd, area in nmap]
    tri_ix = {}
    for k, ((vs, _)) in enumerate(tris):
        tri_ix[str(k)] = k
    for t, node, cd, area in tmap:
        vs = tris[int(t)][0]
        pts_maps.append((verts[list(vs), :2].mean(axis=0), node, cd, area))
    mapped = {node for _, node, _, _ in pts_maps}
    for r in rows(sec.get("2D_NODE_COUPLING", [""])):
        if r[1].upper() != "MANHOLE" or len(r) > 2:
            sys.exit(f"[2D_NODE_COUPLING] {' '.join(r)}: only plain MANHOLE rows are converted")
        # A node a map already joins keeps the map's point, CD and area (MANHOLE is the type a
        # map gives anyway).
        if r[0] not in mapped:
            pts_maps.append((np.array(xy[r[0]]), r[0], cd0, None))
    outfall_ids = {r[0] for r in rows(sec.get("OUTFALLS", [""]))}
    manholes, seen, surface_outfalls = [], set(), []
    for p, node, cd, area in pts_maps:
        if node in outfall_ids:  # an outfall mapped to the mesh discharges onto it
            x, y = to_m(*p)
            surface_outfalls.append({"id": node, "x": x, "y": y})
            seen.add(node)
            continue
        if node not in rim:
            sys.exit(f"node {node} is not a junction or storage unit")
        if node in seen:
            sys.exit(f"node {node} is joined to the surface twice")
        seen.add(node)
        x, y = to_m(*p)
        area_m2 = (area if area is not None else auto) * U * U
        manholes.append({"id": node, "x": x, "y": y, "crest": rim[node],
                         "perimeter": 2.0 * math.sqrt(math.pi * area_m2), "area": area_m2,
                         "co": cd, **({"cw": 0.5} if law == "WEIR_ORIFICE" else {})})

    # Outfalls inside the mesh discharge onto the surface.
    for r in rows(sec.get("OUTFALLS", [""])):
        if r[0] not in seen and r[0] in xy and int(finder(*xy[r[0]])) >= 0:
            x, y = to_m(*xy[r[0]])
            surface_outfalls.append({"id": r[0], "x": x, "y": y})

    # Outflow points from the NORMAL_FLOW edges, which must be the mesh's outer edges.
    edges = {}
    for vs in loc:
        for k in range(len(vs)):
            e = tuple(sorted((vs[k], vs[(k + 1) % len(vs)])))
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
        w = float(np.hypot(*(verts[e[0], :2] - verts[e[1], :2]))) * U
        outflows.append({"x": x, "y": y, "width": w, "slope": p})

    # Rain on the surface.
    rain = []
    if opts2d.get("RAINFALL_MODE", "NONE").upper() != "NONE":
        gxy = {r[0]: (float(r[1]), float(r[2])) for r in rows(sec.get("SYMBOLS", [""]))}
        gages = [r for r in rows(sec.get("RAINGAGES", [""]))]
        cx = lx0 + (c0 + np.arange(nx) + 0.5) * cell
        cy = ly0 + (r0 + np.arange(ny) + 0.5) * cell
        ccx, ccy = np.meshgrid(cx, cy)
        inv = []
        for r in gages:
            if r[0] not in gxy:
                sys.exit(f"rain gage {r[0]} has no [SYMBOLS] position")
            d2 = (ccx - gxy[r[0]][0]) ** 2 + (ccy - gxy[r[0]][1]) ** 2
            inv.append(1.0 / np.maximum(d2, 1e-12))
        tot = sum(inv)
        for r, w in zip(gages, inv):
            share = w / tot * share_in
            name = f"rain_{r[0]}.asc"
            write_asc(os.path.join(a.out, name), share, gx0, gy0, m * s_m, "%.6f")
            rain.append({"series": gage_series(r, base, start_dt, dur, us), "weights": name})

    coupling = {
        "surface": {"x0": gx0, "x1": gx0 + nx * cell * U, "y0": gy0,
                    "y1": gy0 + ny * cell * U, "cell_size": cell * U, "sub": m,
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
    if a.inlet_footprint:
        coupling["inlet_footprint"] = True
    if surface_outfalls:
        coupling["surface_outfalls"] = surface_outfalls
    if rain:
        coupling["rain"] = rain
    json.dump(coupling, open(os.path.join(a.out, "coupling.json"), "w"), indent=1)
    vol = sum(sum((t1 - t0) * (q0 + q1) / 2 for (t0, q0), (t1, q1) in zip(p, p[1:]))
              for p in series.values())
    print(f"grid {nx} x {ny} cells of {cell * U:.3f} m ({m} x {m} pixels); "
          f"{int(inside.sum())} of {inside.size} pixels in the mesh; {int(fill.sum())} filled")
    print(f"{len(manholes)} manholes ({sum(1 for r in pts_maps if r[3] is None)} AUTO area); "
          f"{len(outflows)} outflow points; {len(surface_outfalls)} outfalls onto the surface; "
          f"{len(series)} inflow series, {vol * U ** 3:.1f} m³ over the run")
    for g, r in zip(rain, rows(sec.get("RAINGAGES", [""]))):
        w = np.loadtxt(os.path.join(a.out, g["weights"]), skiprows=6)[::-1]
        depth = sum((t1 - t0) * i for (t0, i), (t1, _) in zip(g["series"], g["series"][1:]))
        print(f"rain {r[0]}: {depth * 1000:.1f} mm over the run on {w.sum() * (cell * U) ** 2 / 1e6:.3f} km²"
              f" -> {depth * w.sum() * (cell * U) ** 2:.0f} m³")
    if changes:
        print(f"{len(changes)} changes to the network, listed in network_changes.txt")
    if manholes and law == "ORIFICE" and not a.inlet_footprint:
        print(f"warning: COUPLING_LAW ORIFICE (the orifice alone): each manhole exchanges with one "
              f"{cell * U:.2f} m cell, and with the orifice alone the capture of shallow street "
              "flow depends strongly on the cell size (docs/results/small1d2d-grid-study.md). "
              "--inlet-footprint spreads it over the cells under the opening, which is "
              "grid-stable there.",
              file=sys.stderr)


if __name__ == "__main__":
    main()

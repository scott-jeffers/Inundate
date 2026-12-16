"""Writes the Inundate surface model for Benchmark1D2D A2C-EA5 (EA Test 5, valley flooding)
from the case's own inputs. Its terrain is not committed to the benchmark: fetch it first with
the benchmark's `scripts/fetch_inputs.py A2C-EA5`, which downloads the Environment Agency's
archive and checks it by SHA-256.

    python3 scripts/ea5_inputs.py /path/to/benchmark1d2d OUT_DIR

The case is scored on the stored volume at the end, which Benchmark1D2D's scorer sums as cell
depth times cell area, so (as for EA2) each 50 m cell has one bed, the mean of the terrain's
10 m pixels over it, and no subgrid.

- **Active area.** A cell whose centre lies outside `active_area.shp`, or whose pixels are all
  NODATA, is closed: its bed is set 100 m above the highest terrain, which no water reaches,
  so its faces carry nothing and it stays dry. A cell with some NODATA pixels takes the mean of
  the others.
- **Inflow line.** The hydrograph enters along a line, not a grid edge: the line runs along a
  diagonal stretch of the active area's edge, so the cells it crosses are active too. It is given as a
  rain gage whose weights grid holds, in each cell the line crosses, the share of the line's
  length within it (scaled so that the largest is 1), and whose intensity is the inflow over
  the weighted plan area. A gage holds each intensity over its interval, so each 60 s interval
  holds the mean of the linearly interpolated hydrograph over it: the volume entering by the
  end of every interval is the hydrograph's, exactly.
"""

import csv
import json
import struct
import sys
from pathlib import Path

import numpy as np

bench, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
case = bench / "test_catalog/track_a/2d_intercomparison/A2C-EA5_valley_flooding/inputs"
c = json.loads((case / "case.json").read_text())
cell = c["grid_resolution_m"]
assert c["initial_condition"] == "dry bed" and c["boundaries"]["others"] == "closed"


def read_asc(path):
    head = {}
    with path.open() as f:
        for _ in range(6):
            k, v = f.readline().split()
            head[k.lower()] = float(v)
        z = np.loadtxt(f)
    return head, z


def read_polygon(path):
    """The rings of the one polygon in an ESRI shapefile (shape type 5)."""
    data = path.read_bytes()
    rings = []
    pos = 100
    while pos < len(data):
        _, length = struct.unpack(">2i", data[pos:pos + 8])
        rec = data[pos + 8:pos + 8 + 2 * length]
        pos += 8 + 2 * length
        (kind,) = struct.unpack("<i", rec[:4])
        assert kind == 5, "a polygon"
        n_parts, n_points = struct.unpack("<2i", rec[36:44])
        parts = list(struct.unpack(f"<{n_parts}i", rec[44:44 + 4 * n_parts])) + [n_points]
        base = 44 + 4 * n_parts
        pts = np.frombuffer(rec[base:base + 16 * n_points], dtype="<f8").reshape(-1, 2)
        rings += [pts[parts[i]:parts[i + 1]] for i in range(n_parts)]
    return rings


def inside(rings, x, y):
    """Even-odd rule over every ring (holes included), vectorised over points x, y."""
    hit = np.zeros(x.shape, dtype=bool)
    for r in rings:
        x0, y0, x1, y1 = r[:-1, 0], r[:-1, 1], r[1:, 0], r[1:, 1]
        for a, b, p, q in zip(x0, y0, x1, y1):
            cross = (b > y) != (q > y)
            with np.errstate(divide="ignore", invalid="ignore"):
                xs = a + (y - b) * (p - a) / (q - b)
            hit ^= cross & (x < xs)
    return hit


head, z = read_asc(case / "terrain.asc")
px = head["cellsize"]
k = int(round(cell / px))
nodata = head["nodata_value"]
rings = read_polygon(case / "active_area.shp")
pts = np.vstack(rings)
# Cells aligned with the terrain's pixels, covering the active area.
gx0, gy_top = head["xllcorner"], head["yllcorner"] + head["nrows"] * px
i0 = int(np.floor((pts[:, 0].min() - gx0) / px))
i1 = int(np.ceil((pts[:, 0].max() - gx0) / px))
j0 = int(np.floor((gy_top - pts[:, 1].max()) / px))
j1 = int(np.ceil((gy_top - pts[:, 1].min()) / px))
nx, ny = -(-(i1 - i0) // k), -(-(j1 - j0) // k)
assert i0 >= 0 and j0 >= 0 and i0 + nx * k <= head["ncols"] and j0 + ny * k <= head["nrows"]
x0, y1 = gx0 + i0 * px, gy_top - j0 * px
x1, y0 = x0 + nx * cell, y1 - ny * cell
block = z[j0:j0 + ny * k, i0:i0 + nx * k].reshape(ny, k, nx, k).transpose(0, 2, 1, 3)
valid = block != nodata
count = valid.sum(axis=(2, 3))
mean = np.where(count > 0, np.where(valid, block, 0.0).sum(axis=(2, 3)) / np.maximum(count, 1), 0.0)
cx = x0 + (np.arange(nx) + 0.5) * cell
cy = y1 - (np.arange(ny) + 0.5) * cell
CX, CY = np.meshgrid(cx, cy)
# The inflow line's length in each cell, by fine sampling along it.
(xa, ya), (xb, yb) = c["boundaries"]["inflow"]["line"]
s = (np.arange(100000) + 0.5) / 100000
ii = np.floor((xa + s * (xb - xa) - x0) / cell).astype(int)
jj = np.floor((y1 - (ya + s * (yb - ya))) / cell).astype(int)
share = np.zeros((ny, nx))
np.add.at(share, (jj, ii), 1.0 / len(s))
assert (count[share > 0] > 0).all(), "terrain under the line"
# The line runs along the active area's edge: the cells it crosses hold its inflow, so they
# are active whether or not their centres lie inside.
active = (inside(rings, CX, CY) | (share > 0)) & (count > 0)
wall = z[z != nodata].max() + 100.0
bed = np.where(active, mean, wall)


def trapezoid(y, x):
    """The trapezoid rule (numpy's name for it changed in 2.0)."""
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def write_asc(path, values, fmt):
    with path.open("w") as f:
        f.write(f"ncols {nx}\nnrows {ny}\nxllcorner {x0}\nyllcorner {y0}\n"
                f"cellsize {cell}\nNODATA_value -9999\n")
        np.savetxt(f, values, fmt=fmt)


write_asc(out / "A2C-EA5_bed.asc", bed, "%.6f")

weights = share / share.max()
write_asc(out / "A2C-EA5_inflow_weights.asc", weights, "%.12f")
area = weights.sum() * cell * cell

assert c["boundaries"]["inflow"]["time_units"] == "min"
assert c["boundaries"]["inflow"]["interpolation"] == "linear"
rows = list(csv.reader((case / c["boundaries"]["inflow"]["table"]).open()))[1:]
tq = np.array([[float(t) * 60.0, float(q)] for t, q in rows])
t_end = c["t_end_s"]
step = 60.0
# The hydrograph's mean over each interval, exactly: the trapezoid rule on the breakpoints and
# interval ends (it is linear between them).
edges = np.arange(0.0, tq[-1, 0] + step, step)
series = []
for a, b in zip(edges[:-1], edges[1:]):
    ts = np.unique(np.concatenate([[a, b], tq[(tq[:, 0] > a) & (tq[:, 0] < b), 0]]))
    qs = np.interp(ts, tq[:, 0], tq[:, 1])
    mean_q = trapezoid(qs, ts) / (b - a)
    series.append([float(a), float(mean_q / area)])
series.append([float(edges[-1]), 0.0])
total = sum((b[0] - a[0]) * a[1] for a, b in zip(series[:-1], series[1:])) * area
ts = np.unique(np.concatenate([tq[:, 0], [t_end]]))
expected = trapezoid(np.interp(ts, tq[:, 0], tq[:, 1]), ts)
assert abs(total - expected) <= 1e-9 * expected, (total, expected)

model = {
    "surface": {
        "x0": x0, "x1": x1, "y0": y0, "y1": y1,
        "cell_size": cell, "manning_n": c["manning_n"],
        "bed": {"type": "ascii_grid", "path": str((out / "A2C-EA5_bed.asc").resolve())},
        "boundaries": {"left": "wall", "right": "wall", "top": "wall", "bottom": "wall"},
    },
    "rain": [{"series": series,
              "weights": str((out / "A2C-EA5_inflow_weights.asc").resolve())}],
    "duration_s": t_end,
    # Scored on the stored volume at the end only; 60 s snapshots of the cells would be
    # about 100 million rows.
    "output_interval_s": t_end,
}
(out / "A2C-EA5.json").write_text(json.dumps(model))
print(f"A2C-EA5: {nx} x {ny} cells, {int(active.sum())} active; inflow over "
      f"{int((share > 0).sum())} cells; volume {total:.1f} m3")

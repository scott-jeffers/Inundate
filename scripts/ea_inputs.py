"""Writes Inundate surface models for Benchmark1D2D's EA tests 1 and 2 (A2C-EA1, the pond
behind a sill; A2C-EA2, floodplain depressions) from each case's own inputs. Their terrain is
not committed to the benchmark: fetch it first with the benchmark's
`scripts/fetch_inputs.py A2C-EA1` (and `A2C-EA2`), which downloads the Environment Agency's
archive and checks it by SHA-256.

    python3 scripts/ea_inputs.py /path/to/benchmark1d2d OUT_DIR

EA1 uses the 2 m terrain as the subgrid of its 10 m cells (sub 5); it is scored on levels.
EA2 is scored on the stored volume, which Benchmark1D2D's scorer sums as cell depth times cell
area. With a subgrid the depth a row reports is above the cell's lowest pixel, so that sum
is not the volume; EA2 therefore uses 20 m cells with one bed each (sub 1), the mean of the
terrain's 2 m pixels over the cell.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np

bench, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
root = bench / "test_catalog/track_a/2d_intercomparison"


def minutes(path):
    return [[float(t) * 60.0, float(v)] for t, v in list(csv.reader(path.open()))[1:]]


def read_asc(path):
    head = {}
    with path.open() as f:
        for _ in range(6):
            k, v = f.readline().split()
            head[k.lower()] = float(v)
        z = np.loadtxt(f)
    return head, z


# EA1: 700 m x 100 m, 10 m cells on the 2 m terrain; the west edge holds a level that rises
# from 9.7 m to 10.35 m, holds, and falls back.
case = root / "A2C-EA1_disconnected_water_body/inputs"
c = json.loads((case / "case.json").read_text())
d = c["domain"]
assert c["boundaries"]["west"]["time_units"] == "min"
model = {
    "surface": {
        "x0": d["xmin"], "x1": d["xmax"], "y0": d["ymin"], "y1": d["ymax"],
        "cell_size": c["grid_resolution_m"], "sub": 5, "manning_n": c["manning_n"],
        "bed": {"type": "ascii_grid", "path": str((case / "terrain.asc").resolve())},
        "boundaries": {
            "left": {"type": "level", "series": minutes(case / c["boundaries"]["west"]["table"])},
            "right": "wall", "top": "wall", "bottom": "wall",
        },
        "initial_level": c["initial_condition"]["water_level_m"],
    },
    "duration_s": c["t_end_s"],
    "output_interval_s": c["outputs"]["probe_interval_s"],
}
(out / "A2C-EA1.json").write_text(json.dumps(model))

# EA2: 2 km x 2 km, 20 m cells, each the mean of its 2 m pixels; 20 m³/s enters through the
# top 100 m of the west edge. The active area is the whole square.
case = root / "A2C-EA2_floodplain_depressions/inputs"
c = json.loads((case / "case.json").read_text())
d = c["domain"]
head, z = read_asc(case / "terrain.asc")
cell = c["grid_resolution_m"]
k = int(round(cell / head["cellsize"]))
x0 = int(round((d["xmin"] - head["xllcorner"]) / head["cellsize"]))
top = head["yllcorner"] + head["nrows"] * head["cellsize"]
y0 = int(round((top - d["ymax"]) / head["cellsize"]))
nx, ny = int((d["xmax"] - d["xmin"]) / cell), int((d["ymax"] - d["ymin"]) / cell)
block = z[y0:y0 + ny * k, x0:x0 + nx * k]
assert block.shape == (ny * k, nx * k) and (block != head["nodata_value"]).all()
mean = block.reshape(ny, k, nx, k).mean(axis=(1, 3))
with (out / "A2C-EA2_bed.asc").open("w") as f:
    f.write(f"ncols {nx}\nnrows {ny}\nxllcorner {d['xmin']}\nyllcorner {d['ymin']}\n"
            f"cellsize {cell}\nNODATA_value -9999\n")
    np.savetxt(f, mean, fmt="%.6f")
(x_a, y_a), (x_b, y_b) = c["boundaries"]["inflow"]["line"]
assert x_a == x_b == d["xmin"], "inflow on the west edge"
model = {
    "surface": {
        "x0": d["xmin"], "x1": d["xmax"], "y0": d["ymin"], "y1": d["ymax"],
        "cell_size": cell, "manning_n": c["manning_n"],
        "bed": {"type": "ascii_grid", "path": str((out / "A2C-EA2_bed.asc").resolve())},
        "boundaries": {
            "left": {"type": "inflow", "series": minutes(case / "inflow.csv"),
                     "span": [min(y_a, y_b), max(y_a, y_b)]},
            "right": "wall", "top": "wall", "bottom": "wall",
        },
    },
    "duration_s": c["t_end_s"],
    # Scored on the stored volume at the end; probes every 300 s would be 5.8 million rows.
    "output_interval_s": 3600.0,
}
(out / "A2C-EA2.json").write_text(json.dumps(model))

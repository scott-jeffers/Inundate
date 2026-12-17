"""Writes the Inundate surface model for Benchmark1D2D A2L-EA6A (EA Test 6A, a laboratory dam
break past an isolated building) from the case's own inputs. Its terrain is not committed to
the benchmark: fetch it first with the benchmark's `scripts/fetch_inputs.py A2L-EA6A`, which
downloads the Environment Agency's archive and checks it by SHA-256.

    python3 scripts/ea6a_inputs.py /path/to/benchmark1d2d OUT_DIR [OUTPUT_INTERVAL_S]

- **Grid.** 0.1 m cells (the case's resolution) over the terrain's 0.05 m pixels as a 2 x 2
  subgrid, so the walls, the gate and the building keep the terrain's own outline. The terrain
  has 2,021 pixel columns; the last is wall, and is left out so that whole cells cover it.
- **Initial state.** Level 0.4 m upstream of the dam line (x < 0) and 0.02 m downstream: the
  case's depths over the channel floor (4.6e-5 m in the terrain). Its edges rise 0.16 m towards the walls; the
  walls stand at 10 m and stay dry.
- **Output.** The case asks for gauge series every 0.1 s; Inundate writes every cell at each
  output time, so the interval is an argument (default 1 s; 0.1 s is about 68 million rows).
"""

import json
import sys
from pathlib import Path

import numpy as np

bench, out = Path(sys.argv[1]), Path(sys.argv[2])
interval = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
out.mkdir(parents=True, exist_ok=True)
case = bench / "test_catalog/track_a/2d_laboratory/A2L-EA6A_dambreak_isolated_building/inputs"
c = json.loads((case / "case.json").read_text())
ic = c["initial_condition"]
assert c["boundaries"] == "all vertical walls" and ic["dam_at_x_m"] == 0.0

lines = (case / "terrain.asc").read_text().split("\n")
hdr = {k.lower(): float(v) for k, v in (ln.split() for ln in lines[:6])}
z = np.loadtxt(case / "terrain.asc", skiprows=6)
pixel = hdr["cellsize"]
cell = c["grid_resolution_m"]
sub = round(cell / pixel)
assert abs(sub * pixel - cell) < 1e-12
ny, nx = z.shape
assert (z != hdr["nodata_value"]).all()
nx -= nx % sub
ny -= ny % sub
assert (z[:, nx:] > 5).all(), "only wall is dropped"
z = z[:ny, :nx]
x0, y0 = hdr["xllcorner"], hdr["yllcorner"]
x1, y1 = x0 + nx * pixel, y0 + ny * pixel


def write_asc(path, a, fmt):
    with open(path, "w") as f:
        f.write(f"ncols {a.shape[1]}\nnrows {a.shape[0]}\nxllcorner {x0!r}\n"
                f"yllcorner {y0!r}\ncellsize {pixel!r}\nNODATA_value -9999\n")
        np.savetxt(f, a, fmt=fmt)


write_asc(out / "A2L-EA6A_bed.asc", z, "%.5f")
floor = float(z.min())
assert abs(floor) < 1e-4, floor
up, down = floor + ic["depth_upstream_m"], floor + ic["depth_downstream_m"]
model = {
    "surface": {
        "x0": x0, "x1": x1, "y0": y0, "y1": y1,
        "cell_size": cell, "sub": sub, "manning_n": c["manning_n"],
        "bed": {"type": "ascii_grid", "path": str((out / "A2L-EA6A_bed.asc").resolve())},
        "boundaries": {"left": "wall", "right": "wall", "top": "wall", "bottom": "wall"},
        # The case's depths over the channel floor (its edges rise 0.16 m to the walls).
        "initial_level_x": [[x0, up], [0.0, up], [1e-6, down], [x1, down]],
    },
    "duration_s": c["t_end_s"],
    "output_interval_s": interval,
}
(out / "A2L-EA6A.json").write_text(json.dumps(model))
print(f"A2L-EA6A: {nx // sub} x {ny // sub} cells of {cell} m, subgrid {sub}; "
      f"output every {interval} s")

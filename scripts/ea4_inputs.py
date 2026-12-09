"""Writes the Inundate surface model for Benchmark1D2D A2C-EA4 (EA Test 4, flood propagation
over a flat floodplain) from the case's own inputs (case.json, inflow.csv).

    python3 scripts/ea4_inputs.py /path/to/benchmark1d2d OUT_DIR
"""

import csv
import json
import sys
from pathlib import Path

case = Path(sys.argv[1]) / "test_catalog/track_a/2d_intercomparison/A2C-EA4_flood_propagation_speed/inputs"
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
c = json.loads((case / "case.json").read_text())
rows = list(csv.reader((case / "inflow.csv").open()))[1:]
assert c["boundaries"]["inflow"]["time_units"] == "min"
series = [[float(t) * 60.0, float(q)] for t, q in rows]
(x0, y0), (x1, y1) = c["boundaries"]["inflow"]["line"]
assert x0 == x1 == c["domain"]["xmin"], "inflow on the west edge"
d = c["domain"]
model = {
    "surface": {
        "x0": d["xmin"], "x1": d["xmax"], "y0": d["ymin"], "y1": d["ymax"],
        "cell_size": c["grid_resolution_m"], "manning_n": c["manning_n"],
        "bed": {"type": "flat", "z": c["terrain"]["elevation_m"]},
        "boundaries": {
            "left": {"type": "inflow", "series": series, "span": [y0, y1]},
            "right": "wall", "top": "wall", "bottom": "wall",
        },
    },
    "duration_s": c["t_end_s"],
    # Only the final state is scored (stored volume); 20 s snapshots of 80,000 cells would
    # be 72 million rows.
    "output_interval_s": c["t_end_s"],
}
(out / "A2C-EA4.json").write_text(json.dumps(model))

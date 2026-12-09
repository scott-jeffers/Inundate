"""Writes Inundate surface models for Benchmark1D2D A2A-010 (MacDonald 2D), one per grid.

The bed comes from the case's own reference module (references.macdonald_2d.bed_elevation),
sampled every metre along the channel, as the case's SETUP.md describes (model/bed.csv).
Run with the benchmark checkout on PYTHONPATH:

    PYTHONPATH=/path/to/benchmark1d2d python3 scripts/a2a010_inputs.py OUT_DIR
"""

import json
import sys
from pathlib import Path

import numpy as np
from references.macdonald_2d import bed_elevation

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
L, W, q, n, g, h_out = 1000.0, 100.0, 0.2, 0.03, 9.81, 0.748
xs = np.arange(0.0, L + 0.5, 1.0)
points = [[float(x), float(z)] for x, z in zip(xs, bed_elevation(xs, L=L, q=q, n_manning=n, g=g))]
for dx in (50.0, 25.0, 12.5, 6.25):
    model = {
        "surface": {
            "x0": 0.0, "x1": L, "y0": 0.0, "y1": W, "cell_size": dx, "manning_n": n,
            "bed": {"type": "profile_x", "points": points},
            "boundaries": {
                "left": {"type": "unit_inflow", "q": q},
                "right": {"type": "depth", "depth": h_out},
                "top": "wall", "bottom": "wall",
            },
            "initial_depth": h_out,
            "initial_unit_discharge": [q, 0.0],
        },
        "duration_s": 3600.0,
        "output_interval_s": 3600.0,
        "g": g,
    }
    (out / f"A2A-010_dx{dx}.json").write_text(json.dumps(model))

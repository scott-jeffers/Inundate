"""Writes Inundate surface models for Benchmark1D2D A2A-020 (oblique hydraulic jump), one per
grid, as the case's SETUP.md describes: 40 m by 30 m, flat and frictionless, a slip wall along
y = 0, the incoming state (depth 1 m, Froude 2.5 at 15 degrees towards the wall) held on the
left and top edges as supercritical inflow, free outflow on the right, and the incoming state
everywhere to start.

The edges hold the discharge across them and the depth; the flow along an edge is not held
(spec 3.2).

    python3 scripts/a2a020_inputs.py OUT_DIR
"""

import json
import math
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
g, h1, fr, theta = 9.81, 1.0, 2.5, math.radians(15.0)
speed = fr * math.sqrt(g * h1)
u, v = speed * math.cos(theta), -speed * math.sin(theta)
for dx in (2.0, 1.0, 0.5, 0.25):
    model = {
        "surface": {
            "x0": 0.0, "x1": 40.0, "y0": 0.0, "y1": 30.0, "cell_size": dx, "manning_n": 0.0,
            "bed": {"type": "flat", "z": 0.0},
            "boundaries": {
                "left": {"type": "supercritical_inflow", "q": h1 * u, "depth": h1},
                "top": {"type": "supercritical_inflow", "q": -h1 * v, "depth": h1},
                "right": "free",
                "bottom": "wall",
            },
            "initial_depth": h1,
            "initial_unit_discharge": [h1 * u, h1 * v],
        },
        "duration_s": 50.0,
        "output_interval_s": 2.0,
        "g": g,
    }
    (out / f"A2A-020_dx{dx}.json").write_text(json.dumps(model))

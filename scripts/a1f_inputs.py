"""Writes Inundate strip models (one cell wide) for Benchmark1D2D's 1D free-surface cases
A1F-001 (MacDonald M1), A1F-040 (SWASHES subcritical bump), A1F-043 (lake at rest with an
emerged bump), A1F-042 (SWASHES bump with a shock), A1F-010 (Ritter dam break), A1F-011 (Stoker dam break)
and A1F-020 (Bélanger jump), one file per grid.

Beds come from each case's own reference module; boundary values from its params.json.
Run with the benchmark checkout on PYTHONPATH:

    PYTHONPATH=/path/to/benchmark1d2d python3 scripts/a1f_inputs.py OUT_DIR
"""

import json
import sys
from pathlib import Path

import numpy as np
from references import macdonald, swashes

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)


def write(case, dx, length, bed_points, n, left, right, t_end, every, g=9.81, x0=0.0, **init):
    model = {
        "surface": {
            "x0": x0, "x1": x0 + length, "y0": 0.0, "y1": dx, "cell_size": dx, "manning_n": n,
            "bed": {"type": "profile_x", "points": bed_points},
            "boundaries": {"left": left, "right": right, "top": "wall", "bottom": "wall"},
            **init,
        },
        "duration_s": t_end,
        "output_interval_s": every,
        "g": g,
    }
    (out / f"{case}_dx{dx}.json").write_text(json.dumps(model))


def profile(xs, zs):
    return [[float(x), float(z)] for x, z in zip(xs, zs)]


# A1F-001: 1 km, q = 0.2 m²/s (2 m³/s over 10 m), outlet depth 0.748324 m, n = 0.03.
xs = np.arange(0.0, 1000.0 + 0.5, 1.0)
bed = profile(xs, macdonald.bed_elevation(xs, case="m1", g=9.81))
for dx in (40.0, 20.0, 10.0, 5.0):
    write("A1F-001", dx, 1000.0, bed, 0.03,
          {"type": "unit_inflow", "q": 0.2}, {"type": "depth", "depth": 0.748324},
          3600.0, 60.0, initial_depth=0.748324, initial_unit_discharge=[0.2, 0.0])

# SWASHES bump, 25 m, frictionless; the bed sampled every 1 cm.
xs = np.arange(0.0, 25.0 + 0.005, 0.01)
bump = profile(xs, swashes.bed(xs))
for dx in (0.2, 0.1, 0.05):
    write("A1F-040", dx, 25.0, bump, 0.0,
          {"type": "unit_inflow", "q": 4.42}, {"type": "depth", "depth": 2.0},
          300.0, 300.0, initial_level=2.0)
    write("A1F-043", dx, 25.0, bump, 0.0, "wall", "wall", 100.0, 100.0, initial_level=0.1)
    write("A1F-041", dx, 25.0, bump, 0.0,
          {"type": "unit_inflow", "q": 1.53}, {"type": "depth", "depth": 0.66},
          300.0, 300.0, initial_level=0.66)
    write("A1F-042", dx, 25.0, bump, 0.0,
          {"type": "unit_inflow", "q": 0.18}, {"type": "depth", "depth": 0.33},
          300.0, 300.0, initial_level=0.33)

# Ritter: flat, frictionless, 2 km, 1 m of water behind a dam at x = 1000 m.
for dx in (10.0, 5.0, 2.5, 1.25):
    write("A1F-010", dx, 2000.0, [[0.0, 0.0], [2000.0, 0.0]], 0.0, "wall", "wall", 60.0, 5.0,
          initial_level_x=[[0.0, 1.0], [1000.0, 1.0], [1000.0 + 1e-9, -1.0], [2000.0, -1.0]])

# Stoker: flat, frictionless, from -1000 to 1000 m, 1 m of water behind a dam at x = 0 and
# 0.1 m beyond it. In 30 s neither wave reaches 100 m from the dam, so walls stand in for the
# case's transmissive edges.
for dx in (10.0, 5.0, 2.5, 1.25):
    write("A1F-011", dx, 2000.0, [[-1000.0, 0.0], [1000.0, 0.0]], 0.0, "wall", "wall", 30.0, 5.0,
          x0=-1000.0, initial_level_x=[[-1000.0, 1.0], [0.0, 1.0], [1e-9, 0.1], [1000.0, 0.1]])

# Bélanger: a standing jump on a flat frictionless bed, 100 m. Supercritical inflow h1 = 0.2 m
# at Fr 2.5 (depth and discharge both set); the sequent depth held downstream; the exact step
# at x = 50 m to start.
h1 = 0.2
q1 = 2.5 * (9.81 * h1) ** 0.5 * h1
h2 = 0.5 * h1 * ((1.0 + 8.0 * 2.5**2) ** 0.5 - 1.0)
for dx in (2.0, 1.0, 0.5, 0.25):
    write("A1F-020", dx, 100.0, [[0.0, 0.0], [100.0, 0.0]], 0.0,
          {"type": "supercritical_inflow", "q": q1, "depth": h1}, {"type": "depth", "depth": h2},
          200.0, 10.0, initial_level_x=[[0.0, h1], [50.0, h1], [50.0 + 1e-9, h2], [100.0, h2]],
          initial_unit_discharge=[q1, 0.0])

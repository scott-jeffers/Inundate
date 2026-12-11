#!/usr/bin/env python3
"""Count zig-zags in Inundate's node depths: a sign of numerical oscillation.
usage: depth_reversals.py RESULTS.csv [RESULTS.csv ...] [--warmup S]
A reversal is a report time where a node's depth changes direction and both changes exceed
5 cm. Prints, per file, the nodes with at least ten reversals after the warm-up (default
14400 s), the total over all nodes, and the five worst nodes.
"""
import csv
import sys
from collections import defaultdict

import numpy as np

args = sys.argv[1:]
warm = 14400.0
if "--warmup" in args:
    i = args.index("--warmup")
    warm = float(args[i + 1])
    del args[i:i + 2]
for path in args:
    ser = defaultdict(list)
    with open(path) as fh:
        rows = csv.reader(fh)
        next(rows)
        for row in rows:
            if row[2] == "node" and float(row[0]) >= warm:
                ser[row[1]].append(float(row[3]))
    counts = {}
    for node, depths in ser.items():
        d = np.diff(np.array(depths))
        rev = (d[1:] * d[:-1] < 0) & (np.abs(d[1:]) > 0.05) & (np.abs(d[:-1]) > 0.05)
        counts[node] = int(rev.sum())
    bad = sorted(((c, k) for k, c in counts.items() if c >= 10), reverse=True)
    print(f"{path}: nodes with >= 10 reversals: {len(bad)}; reversals in total: "
          f"{sum(counts.values())}; worst: {bad[:5]}")

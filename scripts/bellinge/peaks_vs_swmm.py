#!/usr/bin/env python3
"""Compare Inundate's node peak depths with EPA SWMM's on the same compat deck.
usage: peaks_vs_swmm.py RUNS_DIR EVENT TAG [TAG ...] [--warmup S]
Reads RUNS_DIR/EVENT_swmm_compat.out and RUNS_DIR/EVENT_ind_TAG.csv. For each node, the peak
depth after the warm-up (default 14400 s) is compared; prints the median, 90th and 99th
percentile and maximum of |Inundate peak - SWMM peak| over nodes, and how many nodes differ by
more than 0.5 m, then the ten nodes that differ most. EPA SWMM is a second opinion, not the truth.
"""
import csv
import sys

import numpy as np
from swmm.toolkit import output, shared_enum

args = sys.argv[1:]
warm = 14400.0
if "--warmup" in args:
    i = args.index("--warmup")
    warm = float(args[i + 1])
    del args[i:i + 2]
runs, event, tags = args[0], args[1], args[2:]

h = output.init()
output.open(h, f"{runs}/{event}_swmm_compat.out")
n = output.get_times(h, shared_enum.Time.NUM_PERIODS)
step = output.get_times(h, shared_enum.Time.REPORT_STEP)
k0 = int(warm / step)
swmm = {}
for i in range(output.get_proj_size(h)[1]):
    name = output.get_elem_name(h, shared_enum.ElementType.NODE, i)
    v = output.get_node_series(h, i, shared_enum.NodeAttribute.INVERT_DEPTH, 0, n - 1)
    swmm[name] = max(v[k0:])
output.close(h)

for tag in tags:
    peak = {}
    with open(f"{runs}/{event}_ind_{tag}.csv") as fh:
        rows = csv.reader(fh)
        next(rows)
        for row in rows:
            if row[2] == "node" and float(row[0]) >= warm:
                peak[row[1]] = max(peak.get(row[1], 0.0), float(row[3]))
    names = [x for x in peak if x in swmm]
    d = np.array([abs(peak[x] - swmm[x]) for x in names])
    print(f"{event} {tag}: |peak - SWMM peak| median {np.median(d):.3f} p90 {np.percentile(d, 90):.3f} "
          f"p99 {np.percentile(d, 99):.3f} max {d.max():.3f} m; nodes over 0.5 m: {int((d > 0.5).sum())} of {len(d)}")
    for i in np.argsort(-d)[:10]:
        x = names[i]
        print(f"  {x:<14} inundate {peak[x]:.2f}  swmm {swmm[x]:.2f}")

#!/usr/bin/env python3
"""Compare two Inundate result CSVs node by node.
usage: compare_depths.py REFERENCE.csv OTHER.csv [WARMUP_S]
For each node, over report times after WARMUP_S (default 14400): the largest depth
difference, the difference in peak depth, and the RMS difference. Prints the median,
99th percentile and maximum over nodes, in metres.
"""
import csv, sys
import numpy as np

def load(path):
    times, ids, depth = [], [], []
    with open(path) as fh:
        rows = csv.reader(fh)
        next(rows)
        for row in rows:
            if row[2] != "node":
                continue
            times.append(float(row[0])); ids.append(row[1]); depth.append(float(row[3]))
    col = {k: i for i, k in enumerate(dict.fromkeys(ids))}
    ts = sorted(set(times)); row_of = {t: i for i, t in enumerate(ts)}
    h = np.full((len(ts), len(col)), np.nan)
    for t, e, d in zip(times, ids, depth):
        h[row_of[t], col[e]] = d
    return np.array(ts), h

ref_t, ref = load(sys.argv[1])
oth_t, oth = load(sys.argv[2])
warm = float(sys.argv[3]) if len(sys.argv) > 3 else 14400.0
assert np.array_equal(ref_t, oth_t), "report times differ"
keep = ref_t >= warm
diff = np.abs(ref[keep] - oth[keep])
largest = np.nanmax(diff, axis=0)
peak = np.abs(np.nanmax(ref[keep], axis=0) - np.nanmax(oth[keep], axis=0))
rms = np.sqrt(np.nanmean(diff ** 2, axis=0))
print(f"nodes {ref.shape[1]}")
for name, v in (("largest difference", largest), ("peak difference", peak), ("rms difference", rms)):
    print(f"{name}: median {np.nanmedian(v):.4f}  p99 {np.nanpercentile(v, 99):.4f}  max {np.nanmax(v):.4f} m")

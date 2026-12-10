#!/usr/bin/env python3
"""Find conduit flow that leaves a conduit's end lower than the end's invert would allow.
usage: uphill_flow.py DECK.inp RESULTS.csv [WARMUP_S]
A conduit's flow from its upstream node out of its downstream end needs the upstream level to
reach the downstream end's invert (node invert plus offset): water cannot leave a pipe over a
lip it never reaches. For every report time after the warm-up (default 0), this sums the flow
of each conduit whose upstream node level is below its downstream end's invert, and lists the
conduits with the largest volume moved that way. Offsets are depths (LINK_OFFSETS DEPTH).
Inundate's result CSV gives node depths and link flows at each report time.
"""
import collections
import csv
import re
import sys

deck, results = sys.argv[1], sys.argv[2]
warm = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0

inv, conduits, sec = {}, {}, None
for line in open(deck, encoding="latin-1"):
    m = re.match(r"\s*\[([^\]]+)\]", line)
    if m:
        sec = m.group(1).upper()
        continue
    f = line.split()
    if not f or f[0].startswith(";"):
        continue
    if sec in ("JUNCTIONS", "STORAGE", "OUTFALLS"):
        inv[f[0]] = float(f[1])
    elif sec == "CONDUITS":
        conduits[f[0]] = (f[1], f[2], float(f[5]), float(f[6]))

depth, flow = collections.defaultdict(dict), collections.defaultdict(dict)
with open(results) as fh:
    rows = csv.reader(fh)
    next(rows)
    for r in rows:
        t = float(r[0])
        if t < warm:
            continue
        if r[2] == "node":
            depth[t][r[1]] = float(r[3])
        elif r[2] == "link" and r[1] in conduits:
            flow[t][r[1]] = float(r[4])

times = sorted(flow)
step = times[1] - times[0] if len(times) > 1 else 60.0
moved = collections.Counter()
for t in times:
    d = depth[t]
    for name, q in flow[t].items():
        a, b, off_a, off_b = conduits[name]
        if a not in d or b not in d or q == 0.0:
            continue
        up, down, off_down = (a, b, off_b) if q > 0 else (b, a, off_a)
        if inv[up] + d[up] < inv[down] + off_down - 1e-6:
            moved[name] += abs(q) * step
print(f"conduits with flow over a lip the upstream level never reached: {len(moved)}; "
      f"volume {sum(moved.values()):.1f} m3")
for name, v in moved.most_common(12):
    a, b, oa, ob = conduits[name]
    print(f"  {name:<28} {v:9.1f} m3   {a} -> {b}, offsets {oa} / {ob}")

#!/usr/bin/env python3
"""Make the Inundate-compatible variant of a Bellinge _hyd deck and list every change.
usage: compat.py IN.inp OUT.inp CHANGES.txt
Changes: [LOSSES] flap gates dropped; orifice and weir flap gates set to NO; falling outlet
rating tables replaced by their running maximum (the smallest non-decreasing curve above them);
[PATTERNS] dropped (no DWF left in a _hyd deck, so unused)."""
import re, sys
src, dst, log = sys.argv[1:4]
lines = open(src).read().split("\n")
out, changes, sec = [], [], None
curves = {}
for l in lines:
    m = re.match(r"\s*\[([^\]]+)\]", l)
    if m: sec = m.group(1).upper()
    if sec == "CURVES" and l.strip() and not l.strip().startswith(";") and not m:
        f = l.split()
        curves.setdefault(f[0], []).append(f)
falling = set()
for n, rows in curves.items():
    if len(rows[0]) >= 4 and rows[0][1].upper() == "RATING":
        ys = [float(r[-1]) for r in rows]
        if any(b < a for a, b in zip(ys, ys[1:])): falling.add(n)
run = {}
sec = None
for l in lines:
    m = re.match(r"\s*\[([^\]]+)\]", l)
    if m: sec = m.group(1).upper(); 
    if m and sec in ("LOSSES", "PATTERNS"):
        out.append(f";; [{sec}] removed by compat.py"); continue
    if sec in ("LOSSES", "PATTERNS") and not m:
        if l.strip() and not l.strip().startswith(";"): changes.append(f"{sec}: dropped `{' '.join(l.split())}`")
        continue
    f = l.split()
    if sec in ("ORIFICES", "WEIRS") and not m and f and not f[0].startswith(";"):
        gi = 6 if sec == "WEIRS" else 6
        if len(f) > gi and f[gi].upper() == "YES":
            f[gi] = "NO"; changes.append(f"{sec}: {f[0]} flap gate YES -> NO"); l = " ".join(f)
    if sec == "CURVES" and not m and f and f[0] in falling:
        y = float(f[-1]); r = max(run.get(f[0], -1e300), y); run[f[0]] = r
        if r != y: changes.append(f"CURVES: {f[0]} at {f[-2]}: {y} -> {r}")
        f[-1] = repr(r); l = " ".join(f)
    out.append(l)
open(dst, "w").write("\n".join(out))
open(log, "w").write("\n".join(changes) + "\n")
print("\n".join(changes))

#!/usr/bin/env python3
"""Compare two inundate state files (as `inundate bench --out` writes them).
usage: compare_state.py CANDIDATE REFERENCE
Prints: identical(0/1) max_level_diff_m p99_level_diff_m rms_level_diff_m max_flow_diff_rel
(Surcharged nodes with small plan areas can move metres within seconds, so the 99th
percentile is the robust accuracy figure; the maximum is kept for the log.)
max_flow_diff_rel is the largest |dQ| over the largest |Q| in the reference."""
import math, sys

def read(p):
    lines = open(p).read().split("\n")
    assert lines[0] == "inundate-state 1", p
    i, out = 2, {}
    for name in ("eta", "q", "face_area", "conduit_area"):
        n = int(lines[i].split()[1]); i += 1
        out[name] = [struct_f(x) for x in lines[i:i + n]]; i += n
    return out

def struct_f(h):
    import struct
    return struct.unpack(">d", bytes.fromhex(h))[0]

a, b = read(sys.argv[1]), read(sys.argv[2])
same = open(sys.argv[1]).read() == open(sys.argv[2]).read()
if len(a["eta"]) != len(b["eta"]) or len(a["q"]) != len(b["q"]):
    print("0 nan nan nan nan"); sys.exit()
de = [abs(x - y) for x, y in zip(a["eta"], b["eta"])]
dq = [abs(x - y) for x, y in zip(a["q"], b["q"])]
qmax = max(abs(y) for y in b["q"]) or 1.0
p99 = sorted(de)[int(0.99 * (len(de) - 1))]
print(f"{int(same)} {max(de):.3e} {p99:.3e} {math.sqrt(sum(d*d for d in de)/len(de)):.3e} {max(dq)/qmax:.3e}")

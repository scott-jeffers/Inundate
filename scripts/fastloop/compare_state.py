#!/usr/bin/env python3
"""Compare two inundate state files (as `inundate bench --out` writes them).
usage: compare_state.py CANDIDATE REFERENCE BOTTOMS
BOTTOMS is each volume's lowest level, one per line (`inundate bench --bottoms`).
Prints: identical(0/1) max_depth_diff_m p99_depth_diff_m rms_depth_diff_m max_flow_diff_rel

Depths, not levels, are compared: an empty volume's level is any level at or below its bottom,
and the solver may leave it anywhere there. Compared as levels, empty manholes differed by up to
4.7 m between runs whose depths agreed within 1 cm, and dominated the 99th percentile.
max_flow_diff_rel is the largest |dQ| over the largest |Q| in the reference."""
import math
import struct
import sys


def read(p):
    lines = open(p).read().split("\n")
    assert lines[0] == "inundate-state 1", p
    i, out = 2, {}
    for name in ("eta", "q", "face_area", "conduit_area"):
        n = int(lines[i].split()[1])
        i += 1
        out[name] = [struct.unpack(">d", bytes.fromhex(x))[0] for x in lines[i:i + n]]
        i += n
    return out


a, b = read(sys.argv[1]), read(sys.argv[2])
z = [float(x) for x in open(sys.argv[3]).read().split()]
same = open(sys.argv[1]).read() == open(sys.argv[2]).read()
if not (len(a["eta"]) == len(b["eta"]) == len(z)) or len(a["q"]) != len(b["q"]):
    print("0 nan nan nan nan")
    sys.exit()
dd = [abs(max(x - zz, 0.0) - max(y - zz, 0.0)) for x, y, zz in zip(a["eta"], b["eta"], z)]
dq = [abs(x - y) for x, y in zip(a["q"], b["q"])]
qmax = max(abs(y) for y in b["q"]) or 1.0
p99 = sorted(dd)[int(0.99 * (len(dd) - 1))]
print(f"{int(same)} {max(dd):.3e} {p99:.3e} {math.sqrt(sum(d * d for d in dd) / len(dd)):.3e} {max(dq) / qmax:.3e}")

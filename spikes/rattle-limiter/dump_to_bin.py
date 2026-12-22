#!/usr/bin/env python3
"""Convert the text dump of the explicit-outflow limiter's inputs (spike patch on step.rs,
INUNDATE_DUMP_LIMITER) to the little-endian binary that both benchmarks read.

Per call: u32 nv, u32 nl; nl x (u32 from, u32 to, f64 e); nv x f64 avail.
An end equal to nv is a fixed-head boundary."""
import struct, sys

src, dst = sys.argv[1], sys.argv[2]
out = open(dst, "wb")
calls = 0
links, avail, nv = [], [], None

def flush():
    global calls
    if nv is None:
        return
    out.write(struct.pack("<II", nv, len(links)))
    for a, b, e in links:
        out.write(struct.pack("<IId", a, b, e))
    for v in avail:
        out.write(struct.pack("<d", v))
    calls += 1

for line in open(src):
    t = line.split()
    if t[0] == "C":
        flush()
        nv, links, avail = int(t[1]), [], []
    elif t[0] == "L":
        links.append((int(t[1]), int(t[2]), float(t[3])))
    else:
        avail.append(float(t[1]))
flush()
print(f"{calls} calls")

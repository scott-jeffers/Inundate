#!/usr/bin/env python3
"""Make the Bellinge event decks.

usage: bellinge_decks.py SOURCE.inp RAINFILE OUTDIR NAME START END
START/END: 'YYYY-MM-DD HH:MM' (UTC; the DTU rain file is UTC, so model time is UTC).

Writes OUTDIR/NAME_full.inp (the DTU deck with its own runoff, dates changed, report
start = simulation start, 60 s report step, ALLOW_PONDING NO; no junction has a ponded
area, so ponding changes nothing), runs it through EPA SWMM 5.2.4, and writes
OUTDIR/NAME_hyd.inp: the same network with the subcatchments, rain gauges and dry-weather
flows removed and every node's EPA SWMM lateral inflow (runoff + DWF) at each 60 s report
time given as a direct [INFLOWS] time series. Both engines route the _hyd deck.
"""
import os, sys, datetime as dt, re
from swmm.toolkit import solver, output, shared_enum

src, rain, outdir, name, t0, t1 = sys.argv[1:7]
t0 = dt.datetime.strptime(t0, "%Y-%m-%d %H:%M"); t1 = dt.datetime.strptime(t1, "%Y-%m-%d %H:%M")
os.makedirs(outdir, exist_ok=True)
text = open(src, encoding="latin-1").read().splitlines()

def sections(lines):
    out, cur = [], None
    for l in lines:
        m = re.match(r"\s*\[([^\]]+)\]", l)
        if m: cur = m.group(1).upper(); out.append((cur, [l])); continue
        if cur is None: out.append((None, [l]))
        else: out[-1][1].append(l)
    return out

def opts_block(lines):
    set_ = {"START_DATE": t0.strftime("%m/%d/%Y"), "START_TIME": t0.strftime("%H:%M:%S"),
            "REPORT_START_DATE": t0.strftime("%m/%d/%Y"), "REPORT_START_TIME": t0.strftime("%H:%M:%S"),
            "END_DATE": t1.strftime("%m/%d/%Y"), "END_TIME": t1.strftime("%H:%M:%S"),
            "REPORT_STEP": "00:01:00", "ALLOW_PONDING": "NO", "THREADS": "1"}
    res = []
    for l in lines:
        k = l.split()[0].upper() if l.strip() and not l.strip().startswith(";") and not l.strip().startswith("[") else None
        if k in set_: res.append(f"{k:<20} {set_[k]}")
        else: res.append(l)
    return res

secs = sections(text)
full = []
for nm, ls in secs:
    if nm == "OPTIONS": ls = opts_block(ls)
    if nm == "RAINGAGES":
        ls = [l.replace('"rg_bellinge_Jun2010_Aug2021.dat"', f'"{os.path.abspath(rain)}"') for l in ls]
    full += ls
fp = os.path.join(outdir, f"{name}_full.inp")
open(fp, "w").write("\n".join(full) + "\n")
rpt, out = fp[:-4] + ".rpt", fp[:-4] + ".out"
solver.swmm_run(fp, rpt, out)

h = output.init(); output.open(h, out)
nper = output.get_times(h, shared_enum.Time.NUM_PERIODS)
step = output.get_times(h, shared_enum.Time.REPORT_STEP)
nn = output.get_proj_size(h)[1]
names = [output.get_elem_name(h, shared_enum.ElementType.NODE, i) for i in range(nn)]
series = {}
for i, n in enumerate(names):
    q = output.get_node_series(h, i, shared_enum.NodeAttribute.LATERAL_INFLOW, 0, nper - 1)
    if max(abs(v) for v in q) > 0: series[n] = q
output.close(h)
DROP = {"RAINGAGES", "SUBCATCHMENTS", "SUBAREAS", "INFILTRATION", "DWF", "POLYGONS", "SYMBOLS", "INFLOWS", "TIMESERIES"}
hyd = []
for nm, ls in secs:
    if nm in DROP: continue
    if nm == "OPTIONS": ls = opts_block(ls)
    hyd += ls
hyd.append("\n[TIMESERIES]")
# report period k ends at t0 + (k+1)*step; the first report (k=0) is at t0+step. Inflow at t0 is
# taken equal to that at t0+step (EPA SWMM reports no t0 value).
for n, q in series.items():
    hyd.append(f"TS_{n} 0:00 {q[0]:.9g}")
    for k, v in enumerate(q):
        s = (k + 1) * step
        hyd.append(f"TS_{n} {s//3600}:{(s%3600)//60:02d} {v:.9g}")
hyd.append("\n[INFLOWS]")
for n in series: hyd.append(f"{n} FLOW TS_{n} FLOW 1.0 1.0")
hp = os.path.join(outdir, f"{name}_hyd.inp")
open(hp, "w").write("\n".join(hyd) + "\n")
print(name, "nodes with inflow:", len(series), "periods:", nper, "step:", step)

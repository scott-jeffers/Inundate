#!/usr/bin/env python3
"""Score Bellinge runs against the DTU sensors.
usage: score.py RUNS_DIR OBS_DIR EVENTS.csv OUT.csv [WARMUP_S] [INUNDATE_TAG]
Engines scored (all on the same event window, model time UTC):
  swmm_full    EPA SWMM 5.2.4 on the DTU deck with its own runoff (NAME_full.out)
  swmm_hyd     EPA SWMM 5.2.4 on the hydraulics-only deck (NAME_swmm_hyd.out)
  swmm_compat  EPA SWMM 5.2.4 on the Inundate-compatible deck (NAME_swmm_compat.out)
  inundate     Inundate on the Inundate-compatible deck (NAME_ind.csv, or NAME_ind_TAG.csv)
Levels are compared as water level (m DVR90) = node invert + depth. The first WARMUP_S
seconds (default 14400) are left out: every run starts with an empty network.
Metrics: NSE, RMSE, bias, peak error (sim max - obs max), peak timing (sim argmax - obs argmax, min).
"""
import csv, glob, math, os, re, sys
import numpy as np
from swmm.toolkit import output, shared_enum
runs, obsd, evf, outf = sys.argv[1:5]
warm = float(sys.argv[5]) if len(sys.argv) > 5 else 14400.0
tag = "_" + sys.argv[6] if len(sys.argv) > 6 else ""

def inverts(inp):
    inv, sec = {}, None
    for l in open(inp, encoding="latin-1"):
        m = re.match(r"\s*\[([^\]]+)\]", l)
        if m: sec = m.group(1).upper(); continue
        f = l.split()
        if not f or f[0].startswith(";"): continue
        if sec in ("JUNCTIONS", "STORAGE", "OUTFALLS"): inv[f[0]] = float(f[1])
    return inv

def swmm_series(out, elem, kind):
    h = output.init(); output.open(h, out)
    n = output.get_times(h, shared_enum.Time.NUM_PERIODS); st = output.get_times(h, shared_enum.Time.REPORT_STEP)
    et = shared_enum.ElementType.NODE if kind == "level" else shared_enum.ElementType.LINK
    cnt = output.get_proj_size(h)[1 if kind == "level" else 2]
    idx = next(i for i in range(cnt) if output.get_elem_name(h, et, i) == elem)
    if kind == "level": v = output.get_node_series(h, idx, shared_enum.NodeAttribute.INVERT_DEPTH, 0, n - 1)
    else: v = output.get_link_series(h, idx, shared_enum.LinkAttribute.FLOW_RATE, 0, n - 1)
    output.close(h)
    return np.arange(1, n + 1) * st, np.array(v)

_ind = {}
def ind_series(csvf, elem, kind):
    if csvf not in _ind:
        d = {}
        with open(csvf) as f:
            r = csv.reader(f); next(r)
            for t, e, ty, hh, q in r:
                d.setdefault(e, []).append((float(t), float(hh) if hh else math.nan, float(q) if q else math.nan))
        _ind.clear(); _ind[csvf] = d
    a = np.array(_ind[csvf][elem])
    return a[:, 0], a[:, 1] if kind == "level" else a[:, 2]

def metrics(to, vo, ts, vs):
    m = to >= warm
    to, vo = to[m], vo[m]
    if len(to) < 30: return None
    s = np.interp(to, ts, vs)
    err = s - vo
    nse = 1 - np.sum(err**2) / np.sum((vo - vo.mean())**2) if np.ptp(vo) > 0 else math.nan
    return dict(n=len(to), nse=nse, rmse=float(np.sqrt(np.mean(err**2))), bias=float(err.mean()),
                peak_err=float(s.max() - vo.max()), peak_dt_min=float((to[np.argmax(s)] - to[np.argmax(vo)]) / 60),
                obs_peak=float(vo.max()), obs_range=float(np.ptp(vo)))

rows = []
for ev in csv.DictReader(open(evf)):
    N = ev["name"]
    inp = os.path.join(runs, f"{N}_compat.inp")
    if not os.path.exists(inp): continue
    inv = inverts(inp)
    for of in sorted(glob.glob(os.path.join(obsd, f"{N}_*.csv"))):
        hdr = open(of).readline().split()
        sid, elem, kind = hdr[2], hdr[4], hdr[6]
        o = np.loadtxt(of, delimiter=",", skiprows=2, ndmin=2)
        to, vo = o[:, 0], o[:, 1]
        for eng, src in (("swmm_full", f"{N}_full.out"), ("swmm_hyd", f"{N}_swmm_hyd.out"),
                         ("swmm_compat", f"{N}_swmm_compat.out"), ("inundate", f"{N}_ind{tag}.csv")):
            p = os.path.join(runs, src)
            if not os.path.exists(p): continue
            try:
                ts, vs = (ind_series if eng == "inundate" else swmm_series)(p, elem, kind)
            except Exception as e:
                print("skip", N, sid, eng, e, file=sys.stderr); continue
            if kind == "level": vs = vs + inv[elem]
            mt = metrics(to, vo, ts, vs)
            if mt: rows.append(dict(event=N, sensor=sid, element=elem, kind=kind, engine=eng, **mt))
with open(outf, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(len(rows), "rows")

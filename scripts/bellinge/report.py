#!/usr/bin/env python3
"""Markdown tables from score.py's CSV.
usage: report.py SCORE.csv
Prints, per sensor and event, each engine's NSE and RMSE of water level (m) or pump flow
(m3/s), and the median of each metric over all level series that every engine completed.
Sensor series where the observed range is under 0.05 m are flagged (NSE is not meaningful)."""
import csv, collections, statistics as st, sys
rows = list(csv.DictReader(open(sys.argv[1])))
ENG = ["swmm_full", "swmm_hyd", "swmm_compat", "inundate"]
by = collections.defaultdict(dict)
for r in rows: by[(r["event"], r["sensor"])][r["engine"]] = r
print("| Event | Sensor (model element) | " + " | ".join(f"{e} NSE / RMSE" for e in ENG) + " |")
print("| :--- | :--- | " + " | ".join("---:" for _ in ENG) + " |")
agg = collections.defaultdict(lambda: collections.defaultdict(list))
for (ev, s), d in sorted(by.items()):
    any_r = next(iter(d.values()))
    flat = float(any_r["obs_range"]) < 0.05
    cells = []
    for e in ENG:
        r = d.get(e)
        cells.append("failed" if r is None else f"{float(r['nse']):.2f} / {float(r['rmse']):.3f}")
    tag = " (flat)" if flat else ""
    print(f"| {ev} | {s} ({any_r['element']}){tag} | " + " | ".join(cells) + " |")
    if all(e in d for e in ENG) and any_r["kind"] == "level" and not flat:
        for e in ENG:
            for k in ("nse", "rmse", "peak_err", "peak_dt_min"):
                agg[e][k].append(float(d[e][k]))
print()
print("| Engine | Series | Median NSE | Median RMSE (m) | Median abs. peak error (m) | Median abs. peak timing (min) |")
print("| :--- | ---: | ---: | ---: | ---: | ---: |")
for e in ENG:
    a = agg[e]
    if not a["nse"]: continue
    print(f"| {e} | {len(a['nse'])} | {st.median(a['nse']):.3f} | {st.median(a['rmse']):.3f} | "
          f"{st.median(abs(x) for x in a['peak_err']):.3f} | {st.median(abs(x) for x in a['peak_dt_min']):.0f} |")
# head-to-head on the same deck
w = collections.Counter()
for (ev, s), d in by.items():
    if "inundate" in d and "swmm_compat" in d and d["inundate"]["kind"] == "level" and float(d["inundate"]["obs_range"]) >= 0.05:
        w["inundate" if float(d["inundate"]["rmse"]) < float(d["swmm_compat"]["rmse"]) else "swmm_compat"] += 1
print()
print(f"Same deck, lower level RMSE: Inundate {w['inundate']}, EPA SWMM {w['swmm_compat']}.")

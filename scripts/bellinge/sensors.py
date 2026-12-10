#!/usr/bin/env python3
"""Extract DTU Bellinge cleaned sensor data for event windows, in UTC.
usage: sensors.py CLEANED_DIR EVENTS.csv OUTDIR
The cleaned files are in UTC: the raw SCADA data are Danish local time (sensor doc #2), but the
cleaning scripts convert them to UTC+0 (Pedersen et al. 2021, ESSD 13, 4779, section 3.4).
Rain (and so model time) is UTC too, so no shift is applied.
The pump flow (G71F68Yp1) is documented as m3/h, but its values (up to 0.077) match the
pump's 0.065-0.08 m3/s curve, so they are read as m3/s. A value is used only where the
cleaned file's `level` (water level, m DVR90) or, for the pump flow, `depth_s` is present.
"""
import csv, glob, os, sys, datetime as dt, subprocess
UTC = dt.timezone.utc
# sensor id, file glob, model element, kind, column, unit scale to SI
SENSORS = [
    ("G80F13P_PS",     "G80F13P_LevelPS_*",          "G80F13P",      "level", "level", 1),
    ("G80F66Y_L1",     "G80F66Y_Level1_*",           "G80F66Y",      "level", "level", 1),
    ("G80F66Y_L2",     "G80F66Y_Level2_*",           "G80F66Y",      "level", "level", 1),
    ("G80F11B_L1",     "G80F11B_Level1_*",           "G80F11B",      "level", "level", 1),
    ("G80F11B_L2",     "G80F11B_Level2_*",           "G80F11B",      "level", "level", 1),
    ("G71F05R_inlet",  "G71F05R_LevelInlet_*",       "G72K020",      "level", "level", 1),
    ("G71F05R_basin",  "G71F05R_LevelBasin_*",       "G71F05R_skyl", "level", "level", 1),
    ("G71F04R_L1",     "G71F04R_Level1_*",           "G71F090",      "level", "level", 1),
    ("G71F04R_L2",     "G71F04R_Level2_*",           "G71F090",      "level", "level", 1),
    ("G71F06R_inlet",  "G71F06R_LevelInlet_*",       "G71F06R",      "level", "level", 1),
    ("G71F68Y_PS",     "G71F68Y_LevelPS_*",          "G71F68Y",      "level", "level", 1),
    ("G71F68Y_flow",   "G71F68Yp1_*",                "G71F68Yp1",    "flow",  "depth_s", 1),
    ("G73F010",        "G73F010_*",                  "G73F010",      "level", "level", 1),
    ("G72F040",        "G72F040_*",                  "G72F040",      "level", "level", 1),
]
cdir, evf, outdir = sys.argv[1:4]
os.makedirs(outdir, exist_ok=True)
events = list(csv.DictReader(open(evf)))
def loc(s): return dt.datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=UTC)
for sid, pat, elem, kind, col, scale in SENSORS:
    files = sorted(glob.glob(os.path.join(cdir, pat + "_proc_v6.csv")))
    for ev in events:
        a = loc(ev["start"]).strftime("%Y-%m-%d %H:%M:%S"); b = loc(ev["end"]).strftime("%Y-%m-%d %H:%M:%S")
        rows = {}
        for f in files:
            hdr = open(f).readline().strip().split(",")
            ci, ti = hdr.index(col), hdr.index("time")
            # time strings sort; awk filters the window quickly
            p = subprocess.run(["awk", "-F,", f'$2>="{a}" && $2<="{b}" && ${ci+1}!="" {{print $2","${ci+1}}}', f],
                               capture_output=True, text=True, check=True)
            for l in p.stdout.splitlines():
                t, v = l.split(",")
                try: v = float(v)
                except ValueError: continue
                tl = dt.datetime.strptime(t, "%Y-%m-%d %H:%M:%S").replace(tzinfo=UTC)
                rows[tl.astimezone(UTC)] = v * scale
        if len(rows) < 60: continue
        t0 = dt.datetime.strptime(ev["start"], "%Y-%m-%d %H:%M").replace(tzinfo=UTC)
        with open(os.path.join(outdir, f"{ev['name']}_{sid}.csv"), "w") as fo:
            fo.write(f"# sensor {sid} element {elem} kind {kind} files {' '.join(os.path.basename(x) for x in files)}\nt,value\n")
            for t in sorted(rows): fo.write(f"{(t - t0).total_seconds():.0f},{rows[t]!r}\n")
        print(ev["name"], sid, len(rows))

"""Writes the rain file test decks and their rain files into crates/inundate-io/tests/swmm."""
import math, os, sys
out = sys.argv[1]

def hourly(day0=27):
    """(month, day, hour 1-24 ending, depth in) for three storms, hourly."""
    rows = []
    for (m, d, h0, n, peak) in ((6, 28, 6, 7, 0.45), (7, 2, 14, 4, 0.8), (7, 4, 1, 3, 0.3)):
        for i in range(n):
            v = round(peak * math.sin(math.pi * (i + 0.5) / n), 2)
            rows.append((m, d, h0 + i + 1, v))
    return rows

def quarter():
    rows = []
    for (m, d, h0, n, peak) in ((6, 28, 6, 24, 0.12), (7, 2, 14, 12, 0.25), (7, 4, 1, 10, 0.08)):
        for i in range(n):
            v = round(peak * math.sin(math.pi * (i + 0.5) / n), 2)
            mins = h0 * 60 + (i + 1) * 15
            rows.append((m, d, mins // 60, mins % 60, v))
    return rows

files = {}

# Standard format: two stations interleaved; S1 reads A1 as intensity (in/h), every 15 min.
std = ["; standard format", "A1 2025 6 20 0 0 0.5"]  # before the start date given
for (m, d, h, mi, v) in quarter():
    t = h * 60 + mi - 15
    std.append(f"A1 2025 {m} {d} {t // 60} {t % 60} {v * 4:.2f}")
    std.append(f"B2 2025 {m} {d} {t // 60} {t % 60} {v * 25.4:.1f}")
files["rain_std.dat"] = "\n".join(std) + "\n"

# Cumulative standard format (mm).
cum, acc = [], 0.0
for (m, d, h, v) in hourly():
    acc += v * 25.4
    cum.append(f"C3\t2025\t{m}\t{d}\t{h - 1}\t0\t{acc:.1f}")
files["rain_cum.dat"] = "\n".join(cum) + "\n"

def daygroups(fmt_group):
    by_day = {}
    for (m, d, h, v) in hourly():
        by_day.setdefault((m, d), []).append((h, v))
    return by_day

# NWS TD-3240 space delimited, with flags, an accumulation and a missing value.
lines = ["COOPID DIV ELEM UN YEAR MO DA", "------"]
for (m, d), vals in daygroups(None).items():
    s = f"123456 01 HPCP HI 2025 {m:02d} {d:02d}"
    total = 0
    for h, v in vals:
        iv = int(round(v * 100))
        flag = " "
        if (m, d, h) == (6, 28, 9):
            flag = "M"
        s += f" {h:02d}00 {iv:06d} {flag} "
        total += iv
    s += f" 2500 {total:06d}    "
    lines.append(s)
# an accumulated period: 'a' starts it, 'A' gives the total
lines.append("123456 01 HPCP HI 2025 07 05 0300 000000 a   0600 000030 A   2500 000030    ")
files["rain_nws_space.dat"] = "\n".join(lines) + "\n"

# NWS comma delimited, 15 minute (QPCP), with a deleted period.
lines = []
q = {}
for (m, d, h, mi, v) in quarter():
    q.setdefault((m, d), []).append((h, mi, v))
for (m, d), vals in q.items():
    s = f"654321,02,QPCP,HI,2025,{m:02d},{d:02d}"
    for h, mi, v in vals:
        flag = " "
        if (m, d, h, mi) == (7, 2, 15, 0):
            flag = "{"
        if (m, d, h, mi) == (7, 2, 15, 30):
            flag = "}"
        s += f",{h:02d}{mi:02d},{int(round(v * 100)):06d},{flag}, "
    lines.append(s)
files["rain_nws_comma.dat"] = "\n".join(lines) + "\n"

# NWS fixed width (tape).
lines = []
for (m, d), vals in daygroups(None).items():
    s = f"HPD11122203HPCPHI2025{m:02d}{d:04d}{len(vals):03d}"
    for h, v in vals:
        s += f"{h:02d}00{int(round(v * 100)):06d}  "
    lines.append(s)
files["rain_nws_tape.dat"] = "\n".join(lines) + "\n"

# NWS online retrieval, hourly, decimal inches, an hour-0 (midnight) value.
hdr = ("STATION           STATION_NAME                                       "
       "DATE           HPCP     Measurement Flag Quality Flag")
vp = hdr.index("HPCP")
lines = [hdr]
for (m, d, h, v) in sorted(hourly() + [(7, 1, 24, 0.15)]):
    dd, hh = (d, h) if h < 24 else (d + 1, 0)
    pre = f"COOP:999888       WILLOW GROVE PA US                                 2025{m:02d}{dd:02d} {hh:02d}:00"
    pre = pre.ljust(vp)
    lines.append(pre + f"{v:<9.2f}" + "         " + "  ")
files["rain_nws_online.dat"] = "\n".join(lines) + "\n"

# Canadian AES hourly (3-digit year) and CMC 15 minute, in tenths of mm.
lines = []
for (m, d), vals in daygroups(None).items():
    hv = {h: v for h, v in vals}
    s = f"7654321025{m:02d}{d:02d}123"
    for h in range(1, 25):
        x = int(round(hv.get(h, 0.0) * 254))
        if (m, d, h) == (7, 4, 3):
            x = -99999
        s += f"{x:6d}" + " "
    lines.append(s)
files["rain_aes.dat"] = "\n".join(lines) + "\n"
lines = []
for (m, d), vals in q.items():
    qv = {(h, mi): v for h, mi, v in vals}
    s = f"76543212025{m:02d}{d:02d}159"
    for j in range(96):
        h, mi = divmod(j * 15, 60)
        x = int(round(qv.get((h, mi), 0.0) * 254))
        s += f"{x:6d}" + " "
    lines.append(s)
files["rain_cmc.dat"] = "\n".join(lines) + "\n"

for k, v in files.items():
    open(os.path.join(out, k), "w").write(v)

def deck(name, title, si):
    flow = "CMS" if si else "CFS"
    sub = """S1  G1  J1  4.0   35  400  2.0  0
S2  G2  J1  2.5   60  300  1.5  0
S3  G3  J2  6.0   20  500  3.0  0
S4  G4  J2  3.0   45  250  1.0  0
S5  G5  J2  1.5   10  150  4.0  0
S6  G6  O1  2.0   80  200  1.0  0
S7  G7  J1  2.0   50  200  1.0  0
S8  G8  J2  2.0   50  200  1.0  0
S9  G9  J1  2.0   50  200  1.0  0
S10 G10 J1  1.0   50  100  1.0  0"""
    areas = """S1  0.012 0.15 0.06 0.20 25 OUTLET
S2  0.015 0.20 0.08 0.25 10 OUTLET
S3  0.013 0.10 0.05 0.15 0  OUTLET
S4  0.011 0.25 0.07 0.30 50 OUTLET
S5  0.014 0.18 0.09 0.22 20 OUTLET
S6  0.012 0.15 0.06 0.20 30 OUTLET
S7  0.012 0.15 0.06 0.20 30 OUTLET
S8  0.012 0.15 0.06 0.20 30 OUTLET
S9  0.012 0.15 0.06 0.20 30 OUTLET
S10 0.012 0.15 0.06 0.20 30 OUTLET"""
    infil = "\n".join(f"S{i}  3.0  0.5  4.0  7  0" for i in range(1, 11))
    text = f"""[TITLE]
{title}

[OPTIONS]
FLOW_UNITS           {flow}
INFILTRATION         HORTON
FLOW_ROUTING         DYNWAVE
START_DATE           06/27/2025
START_TIME           00:00:00
REPORT_START_DATE    06/27/2025
REPORT_START_TIME    00:00:00
END_DATE             07/06/2025
END_TIME             00:00:00
DRY_DAYS             3
REPORT_STEP          00:30:00
WET_STEP             00:05:00
DRY_STEP             01:00:00
ROUTING_STEP         0:00:10

[RAINGAGES]
G1  INTENSITY   0:15  1.0  FILE  rain_std.dat        A1      IN  06/25/2025
G2  VOLUME      0:15  1.0  FILE  rain_std.dat        B2      MM
G3  CUMULATIVE  1:00  1.0  FILE  rain_cum.dat        C3      MM
G4  VOLUME      1:00  1.0  FILE  rain_nws_space.dat  123456  IN
G5  VOLUME      0:15  1.0  FILE  rain_nws_comma.dat  654321  IN
G6  VOLUME      1:00  1.0  FILE  rain_nws_tape.dat   111222  IN
G7  VOLUME      1:00  1.0  FILE  rain_nws_online.dat 999888  IN
G8  VOLUME      1:00  1.0  FILE  rain_aes.dat        7654321 IN
G9  VOLUME      0:15  1.0  FILE  rain_cmc.dat        7654322 IN
G10 INTENSITY   0:15  1.0  FILE  rain_std.dat        A1      IN

[SUBCATCHMENTS]
{sub}

[SUBAREAS]
{areas}

[INFILTRATION]
{infil}

[JUNCTIONS]
J1   100.0  8.0  0  0  0
J2   99.0   8.0  0  0  0

[OUTFALLS]
O1   95.0   FREE  NO

[CONDUITS]
C1   J1  J2  400  0.013  0  0  0  0
C2   J2  O1  400  0.013  0  0  0  0

[XSECTIONS]
C1   CIRCULAR  2.0  0  0  0  1
C2   CIRCULAR  2.5  0  0  0  1

[REPORT]
SUBCATCHMENTS ALL
NODES ALL
LINKS ALL
"""
    open(os.path.join(out, name + ".inp"), "w").write(text)

deck("rain_files", "Rain gages reading every rain file format", False)
deck("rain_files_si", "Rain gages reading every rain file format, SI project", True)

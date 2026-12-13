"""Writes the climate test decks and their data files into crates/inundate-io/tests/swmm."""
import math, os, sys
out = sys.argv[1]

def rain_lines(name):
    # Three storms: 6/28 06:00-12:00, 7/2 14:00-17:00, 7/4 01:00-03:30, 15-min intensities (in/h)
    rows = []
    def storm(date, h0, n, peak):
        for i in range(n + 1):
            v = peak * math.sin(math.pi * i / n) if i < n else 0.0
            t = h0 + i * 0.25
            rows.append(f"{name} {date} {int(t):02d}:{int(round((t % 1) * 60)):02d} {v:.3f}")
    storm("06/28/2025", 6.0, 24, 1.2)
    storm("07/02/2025", 14.0, 12, 2.0)
    storm("07/04/2025", 1.0, 10, 0.8)
    return rows

BASE = """[TITLE]
{title}

[OPTIONS]
FLOW_UNITS           CFS
INFILTRATION         HORTON
FLOW_ROUTING         DYNWAVE
START_DATE           06/27/2025
START_TIME           00:00:00
REPORT_START_DATE    06/27/2025
REPORT_START_TIME    00:00:00
END_DATE             07/06/2025
END_TIME             00:00:00
DRY_DAYS             3
REPORT_STEP          01:00:00
WET_STEP             00:05:00
DRY_STEP             01:00:00
ROUTING_STEP         0:00:10

{climate}

[RAINGAGES]
G1  INTENSITY  0:15  1.0  TIMESERIES {rainseries}

[SUBCATCHMENTS]
S1  G1  J1  4.0   35  400  2.0  0
S2  G1  J1  2.5   60  300  1.5  0
S3  G1  J2  6.0   20  500  3.0  0
S4  G1  J2  3.0   45  250  1.0  0
S5  G1  S4  1.5   10  150  4.0  0
S6  G1  O1  2.0   80  200  1.0  0

[SUBAREAS]
S1  0.012 0.15 0.06 0.20 25 OUTLET
S2  0.015 0.20 0.08 0.25 10 PERVIOUS 50
S3  0.013 0.10 0.05 0.15 0  IMPERVIOUS 30
S4  0.011 0.25 0.07 0.30 50 OUTLET
S5  0.014 0.18 0.09 0.22 20 OUTLET
S6  0.012 0.15 0.06 0.20 30 OUTLET

[INFILTRATION]
S1  3.0  0.5  4.0  7  0     HORTON
S2  4.0  0.3  3.0  5  2.0   MODIFIED_HORTON
S3  4.3  0.4  0.3       GREEN_AMPT
S4  75   0.5  7         CURVE_NUMBER
S5  3.5  0.2  0.25      MODIFIED_GREEN_AMPT
S6  3.0  0.5  4.0  7  0     HORTON

[LID_CONTROLS]
Cell   BC
Cell   SURFACE  6    0.1  0.1  1.0  5
Cell   SOIL     24   0.45 0.20 0.08 1.5  35  3.5
Cell   STORAGE  12   0.70 0.25 0
Cell   DRAIN    0.5  0.5  6    0
Barrel RB
Barrel STORAGE  48   0.75 0    0    NO
Barrel DRAIN    1.0  0.5  0    6
Pave   PP
Pave   SURFACE  0.5  0    0.012 1.0 0
Pave   PAVEMENT 6    0.15 0.1  100  0.3
Pave   STORAGE  12   0.75 0.2  0

[LID_USAGE]
S1  Cell    2  1000 0   10  30  0
S2  Barrel  10 4    0   40  15  0
S3  Pave    1  8000 50  0   20  0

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

{late}
{patterns}
[TIMESERIES]
{series}

[REPORT]
SUBCATCHMENTS ALL
NODES ALL
LINKS ALL
"""

MONTHLY = " ".join(f"{v:.2f}" for v in [0.02,0.04,0.08,0.12,0.16,0.20,0.22,0.19,0.14,0.09,0.05,0.03])

def deck(name, title, climate, patterns="", extra_series=(), rainseries="R1", rain_inline=True, late=""):
    series = (rain_lines("R1") if rain_inline else []) + list(extra_series)
    text = BASE.format(title=title, climate=climate, patterns=patterns, late=late,
                       series="\n".join(series), rainseries=rainseries)
    open(os.path.join(out, name + ".inp"), "w").write(text)

# A: monthly evaporation, dry only, recovery and every adjustment.
deck("climate_monthly", "Monthly evaporation, DRY_ONLY, recovery pattern and monthly adjustments",
f"""[EVAPORATION]
MONTHLY  {MONTHLY}
DRY_ONLY YES
RECOVERY RP

[ADJUSTMENTS]
TEMPERATURE  0 0 0 0 0 0 0 0 0 0 0 0
EVAPORATION  0 0 0 0 0 0.03 -0.05 0 0 0 0 0
RAINFALL     1 1 1 1 1 1.1 0.9 1 1 1 1 1
CONDUCTIVITY 1 1 1 1 1 0.8 1.25 1 1 1 1 1
N-PERV  S1  PN
DSTORE  S2  PD
INFIL   S3  PI
INFIL   S5  PH""",
patterns="""[PATTERNS]
RP  MONTHLY  1 1 1 1 1 0.7 1.6 1 1 1 1 1
PN  MONTHLY  1 1 1 1 1 1.5 0.6 1 1 1 1 1
PD  MONTHLY  1 1 1 1 1 0.5
PD           2.0 1 1 1 1 1
PI  MONTHLY  1 1 1 1 1 1.3 0.7 1 1 1 1 1
PH  HOURLY   1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
""")

# A2: the same adjustments after [SUBCATCHMENTS], where the patterns take effect.
deck("climate_patterns", "Monthly subcatchment adjustment patterns after [SUBCATCHMENTS]",
f"""[EVAPORATION]
MONTHLY  {MONTHLY}
RECOVERY RP""",
late="""[ADJUSTMENTS]
CONDUCTIVITY 1 1 1 1 1 0.8 1.25 1 1 1 1 1
N-PERV  S1  PN
DSTORE  S2  PD
INFIL   S3  PI
INFIL   S5  PH
DSTORE  S4  PZ
N-PERV  S6  PZ
""",
patterns="""[PATTERNS]
RP  MONTHLY  1 1 1 1 1 0.7 1.6 1 1 1 1 1
PN  MONTHLY  1 1 1 1 1 1.5 0.6 1 1 1 1 1
PD  MONTHLY  1 1 1 1 1 0.5
PD           2.0 1 1 1 1 1
PI  MONTHLY  1 1 1 1 1 1.3 0.7 1 1 1 1 1
PZ  MONTHLY  1 1 1 1 1 0 -1 1 1 1 1 1
PH  HOURLY   1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
""")

# B: time series evaporation from a file, rain from a file, temperature series.
evap_rows = []
d0 = 27
for k in range(0, 9 * 24, 6):
    day = d0 + k // 24
    m, d = (6, day) if day <= 30 else (7, day - 30)
    h = k % 24
    v = 0.05 + 0.25 * max(0.0, math.sin(math.pi * (h - 6) / 12))
    if h == 0:
        evap_rows.append(f"{m:02d}/{d:02d}/2025 {h:02d}:00 {v:.4f}")
    else:
        evap_rows.append(f"{h}:00 {v:.4f}")
open(os.path.join(out, "climate_evap.dat"), "w").write(
    "; evaporation, in/day\n" + "\n".join(evap_rows))  # last line without newline
rain_file = "\n".join(" ".join(r.split()[1:]) for r in rain_lines("R")) + "\n; end\n"
open(os.path.join(out, "climate_rain.dat"), "w").write(rain_file)
deck("climate_series", "Evaporation and rainfall from time series files, temperature series",
"""[EVAPORATION]
TIMESERIES  ET
DRY_ONLY    NO

[TEMPERATURE]
TIMESERIES  TT
WINDSPEED MONTHLY 1 2 3 4 5 6 7 8 9 10 11 12""",
extra_series=["ET FILE climate_evap.dat", "RF FILE climate_rain.dat",
              "TT 06/27/2025 0:00 60", "TT 07/01/2025 12:00 85", "TT 07/06/2025 0:00 70"],
rainseries="RF", rain_inline=False)

# Daily temperatures for the climate files: May to July 2025.
def days():
    for m, n in ((5, 31), (6, 30), (7, 31)):
        for d in range(1, n + 1):
            k = (m - 5) * 31 + d
            tmax = 78 + 10 * math.sin(k / 5.0)
            tmin = tmax - 14 - 4 * math.cos(k / 3.0)
            evap = 0.15 + 0.1 * math.sin(k / 4.0)
            wind = 6 + 3 * math.sin(k / 7.0)
            yield m, d, tmax, tmin, evap, wind

# C: user-prepared climate file; Hargreaves evaporation; wind from the file.
lines = []
for m, d, tmax, tmin, evap, wind in days():
    tmn = "*" if (m, d) == (6, 30) else f"{tmin:.1f}"
    lines.append(f"STA01 2025 {m:02d} {d:02d} {tmax:.1f} {tmn} {evap:.3f} {wind:.1f}")
open(os.path.join(out, "climate_user.dat"), "w").write("\n".join(lines) + "\n")
deck("climate_hargreaves", "Hargreaves evaporation from a user-prepared climate file",
"""[EVAPORATION]
TEMPERATURE
DRY_ONLY NO

[TEMPERATURE]
FILE      climate_user.dat
WINDSPEED FILE
SNOWMELT  34 0.5 0.6 500 41.5 -15

[ADJUSTMENTS]
TEMPERATURE  0 0 0 0 0 2 -3 0 0 0 0 0""")

# D: GHCN Daily file (tenths of degrees C and of mm) with pan coefficients.
hdr = "STATION           DATE     TMAX     TMIN     EVAP     AWND    "
rows = [hdr, "-" * len(hdr)]
for m, d, tmax, tmin, evap, wind in days():
    c10 = lambda f: int(round((f - 32) * 5 / 9 * 10))
    ev = "-9999" if (m, d) == (7, 3) else str(int(round(evap * 254)))
    rows.append(f"GHCND:USW00001234 2025{m:02d}{d:02d} {c10(tmax):<8d} {c10(tmin):<8d} {ev:<8s} {int(wind*4.47):<8d}")
open(os.path.join(out, "climate_ghcnd.txt"), "w").write("\n".join(rows) + "\n")
deck("climate_ghcnd", "Pan evaporation from a GHCN Daily climate file",
"""[EVAPORATION]
FILE  0.7 0.7 0.7 0.7 0.7 0.75 0.8 0.7 0.7 0.7 0.7 0.7

[TEMPERATURE]
FILE  climate_ghcnd.txt  05/15/2025  C10""")

# E: NCDC TD-3200 file.
def td(elem, vals, scale):
    rec = f"DLY12345699{elem}HI19{2025:04d}"
    parts = []
    for d, v in vals:
        x = int(round(v * scale))
        sign = "-" if x < 0 else "0"
        parts.append(f"{d:02d}0000{sign}{abs(x):05d}00")
    return lambda m: None
lines = []
for m, n in ((5, 31), (6, 30), (7, 31)):
    ds = [x for x in days() if x[0] == m]
    for elem, idx, scale in (("TMAX", 2, 1), ("TMIN", 3, 1), ("EVAP", 4, 100)):
        head = f"DLY1234569999{elem}IN9999{2025:04d}{m:02d}"  # placeholder, fixed below
        # cols: 0-2 DLY, 3-10 station, 11-14 element, 15-16 units, 17-20 year, 21-22 month,
        # 23-26 9999, 27-29 count; then 12-char day groups: dd hhhh s vvvvv f1 f2
        rec = "DLY" + "12345678" + elem + "HI" + "2025" + f"{m:02d}" + "9999" + f"{len(ds):03d}"
        for x in ds:
            v = int(round(x[idx] * scale))
            sign = "-" if v < 0 else "+"
            flag2 = "1" if (elem, m, x[1]) != ("TMIN", 6, 15) else "5"
            rec += f"{x[1]:02d}00{sign}{abs(v):05d}0{flag2}"
        lines.append(rec)
open(os.path.join(out, "climate_td3200.dat"), "w").write("\n".join(lines) + "\n")
deck("climate_td3200", "Pan evaporation and temperatures from an NCDC TD-3200 climate file",
"""[EVAPORATION]
FILE  1 1 1 1 1 1 1 1 1 1 1 1

[TEMPERATURE]
FILE  climate_td3200.dat""")

# F: Canadian DLY02/DLY04 file (tenths of degrees C and of mm).
lines = []
for m, n in ((5, 31), (6, 30), (7, 31)):
    ds = {x[1]: x for x in days() if x[0] == m}
    for code, idx in (("001", 2), ("002", 3), ("151", 4)):
        rec = "1234567" + "2025" + f"{m:02d}" + code
        for d in range(1, 32):
            if d not in ds or (code == "151" and (m, d) == (6, 20)):
                rec += " 99999M" if d in ds else "      M"
                continue
            v = ds[d][idx]
            x = int(round((v - 32) * 5 / 9 * 10)) if code != "151" else int(round(v * 254))
            rec += ("-" if x < 0 else " ") + f"{abs(x):05d}" + " "
        lines.append(rec)
open(os.path.join(out, "climate_dly.dat"), "w").write("\n".join(lines) + "\n")
deck("climate_dly", "Pan evaporation and temperatures from a Canadian DLY02/DLY04 climate file",
"""[EVAPORATION]
FILE  1 1 1 1 1 0.9 0.8 1 1 1 1 1

[TEMPERATURE]
FILE  climate_dly.dat""")

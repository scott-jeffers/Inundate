"""Writes the snowmelt test decks and their climate file into crates/inundate-io/tests/swmm."""
import math, os, sys
out = sys.argv[1]

def precip(name, si):
    # Winter storms (in/h): snow when cold, rain on snow in the thaw.
    rows = []
    def storm(date, h0, n, peak):
        for i in range(n + 1):
            v = peak * math.sin(math.pi * i / n) if i < n else 0.0
            if si:
                v *= 25.4
            t = h0 + i * 0.25
            rows.append(f"{name} {date} {int(t):02d}:{int(round((t % 1) * 60)):02d} {v:.3f}")
    storm("01/11/2025", 2.0, 40, 0.25)   # cold: snow
    storm("01/14/2025", 8.0, 24, 0.30)   # cold: snow, plowed
    storm("01/18/2025", 12.0, 16, 0.40)  # warm: rain on snow
    storm("01/21/2025", 20.0, 12, 0.15)  # near freezing
    return rows

def temps(si):
    # Hourly air temperature (deg F): cold first week, a thaw, then a cold snap.
    rows = []
    for h in range(0, 16 * 24, 3):
        day = 10 + h // 24
        base = 22 if day < 16 else (42 if day < 20 else 28)
        t = base + 9 * math.sin(math.pi * ((h % 24) - 9) / 12)
        if si:
            t = (t - 32) * 5 / 9
        rows.append(f"TT 01/{day:02d}/2025 {h % 24:02d}:00 {t:.2f}")
    return rows

BASE = """[TITLE]
{title}

[OPTIONS]
FLOW_UNITS           {flow}
INFILTRATION         HORTON
FLOW_ROUTING         DYNWAVE
START_DATE           01/10/2025
START_TIME           00:00:00
REPORT_START_DATE    01/10/2025
REPORT_START_TIME    00:00:00
END_DATE             01/25/2025
END_TIME             00:00:00
DRY_DAYS             2
REPORT_STEP          01:00:00
WET_STEP             00:05:00
DRY_STEP             01:00:00
ROUTING_STEP         0:00:10
{options}
[EVAPORATION]
CONSTANT  {evap}

[TEMPERATURE]
{temperature}
SNOWMELT  {snotmp} 0.5 0.6 {elev} 40.0 -5
ADC IMPERVIOUS 0.10 0.35 0.53 0.66 0.75 0.82 0.87 0.92 0.95 0.98
ADC PERVIOUS   0.05 0.24 0.40 0.53 0.63 0.72 0.79 0.86 0.92 0.97

[RAINGAGES]
G1  INTENSITY  0:15  1.15  TIMESERIES R1

[SUBCATCHMENTS]
S1  G1  J1  {a4}   35  {w400}  2.0  0  SP1
S2  G1  J1  {a25}  60  {w300}  1.5  0  SP2
S3  G1  J2  {a6}   0   {w500}  3.0  0  SP1
S4  G1  J2  {a3}   45  {w250}  1.0  0  SP1
S5  G1  J2  {a2}   100 {w200}  1.0  0  SP3
S6  G1  J2  {a15}  10  {w150}  4.0  0  SP2
S7  G1  J1  {a2}   50  {w200}  2.0  0

[SUBAREAS]
S1  0.012 0.15 {d06} {d20} 25 OUTLET
S2  0.015 0.20 {d08} {d25} 10 PERVIOUS 50
S3  0.013 0.10 {d05} {d15} 0  OUTLET
S4  0.011 0.25 {d07} {d30} 50 OUTLET
S5  0.012 0.15 {d06} {d20} 30 OUTLET
S6  0.014 0.18 {d09} {d22} 20 OUTLET
S7  0.012 0.15 {d06} {d20} 25 OUTLET

[INFILTRATION]
S1  {r30} {r05} 4.0  7  0     HORTON
S2  {r40} {r03} 3.0  5  {d20} MODIFIED_HORTON
S3  {s43} {r04} 0.3       GREEN_AMPT
S4  75   {r05} 7         CURVE_NUMBER
S5  {r30} {r05} 4.0  7  0     HORTON
S6  {s35} {r20} 0.25      GREEN_AMPT
S7  {r30} {r05} 4.0  7  0     HORTON

[LID_CONTROLS]
Pave   PP
Pave   SURFACE  {d05}  0    0.012 1.0 0
Pave   PAVEMENT {d6}   0.15 0.1  {r100} 0.3
Pave   STORAGE  {d12}  0.75 {r02}  0

[LID_USAGE]
S4  Pave  1  {l8000} 0   20  0  0

[SNOWPACKS]
;Name Surface    Cmin    Cmax    Tbase FWF  SD0   FW0   SNN0/SD100
SP1  PLOWABLE   {c001}  {c002}  {tb32} 0.10 {d0}  {d0}  0.6
SP1  IMPERVIOUS {c001}  {c002}  {tb32} 0.10 {d05} {d002} {d08}
SP1  PERVIOUS   {c0005} {c001}  {tb30} 0.20 {d10} {d01}  {d20}
SP1  REMOVAL    {d10}   0.1  0.2  0.3  0.1  0.2  S6
SP2  PLOWABLE   {c0008} {c0015} {tb32} 0.05 {d0}  {d0}  0.0
SP2  IMPERVIOUS {c0008} {c0015} {tb32} 0.05 {d0}  {d0}  {d0}
SP2  PERVIOUS   {c0006} {c0012} {tb31} 0.15 {d20} {d01}  {d05}
SP3  PLOWABLE   {c001}  {c002}  {tb32} 0.10 {d10} {d01}  1.0
SP3  IMPERVIOUS {c001}  {c002}  {tb32} 0.10 {d0}  {d0}   {d0}
SP3  PERVIOUS   {c001}  {c002}  {tb32} 0.10 {d0}  {d0}   {d0}
SP3  REMOVAL    {d05}   0.5  0    0    0.3  0

[JUNCTIONS]
J1   {e85}  {e8}  0  0  0
J2   {e84}  {e8}  0  0  0

[OUTFALLS]
O1   {e80}   FREE  NO

[CONDUITS]
C1   J1  J2  {e400}  0.013  0  0  0  0
C2   J2  O1  {e400}  0.013  0  0  0  0

[XSECTIONS]
C1   CIRCULAR  {e2}    0  0  0  1
C2   CIRCULAR  {e25}   0  0  0  1

[TIMESERIES]
{series}

[REPORT]
SUBCATCHMENTS ALL
NODES ALL
LINKS ALL
"""

def deck(name, title, si, options="", temp_file=False):
    L = 0.3048 if si else 1.0
    D = 25.4 if si else 1.0
    A = 0.4047 if si else 1.0
    f = lambda v, k: f"{v * k:.6g}"
    # melt coefficients: in/h/degF -> mm/h/degC
    C = 25.4 * 1.8 if si else 1.0
    tb = lambda v: f"{(v - 32) * 5 / 9:.4g}" if si else f"{v:g}"
    series = precip("R1", si)
    if temp_file:
        temperature = "FILE snow_climate.dat\nWINDSPEED FILE"
    else:
        series += temps(si)
        temperature = "TIMESERIES TT\nWINDSPEED MONTHLY 12 11 10 9 8 7 6 6 7 8 10 11"
    vals = dict(
        title=title, flow="CMS" if si else "CFS", options=options, temperature=temperature,
        evap=f(0.02, D), snotmp=tb(34), elev=f(500, L),
        a4=f(4.0, A), a25=f(2.5, A), a6=f(6.0, A), a3=f(3.0, A), a2=f(2.0, A), a15=f(1.5, A),
        w400=f(400, L), w300=f(300, L), w500=f(500, L), w250=f(250, L), w200=f(200, L), w150=f(150, L),
        d0=f(0, D), d002=f(0.02, D), d01=f(0.1, D), d05=f(0.5, D), d06=f(0.06, D), d07=f(0.07, D),
        d08=f(0.08, D), d09=f(0.09, D), d10=f(1.0, D), d15=f(0.15, D), d20=f(0.20, D),
        d22=f(0.22, D), d25=f(0.25, D), d30=f(0.30, D), d6=f(6, D), d12=f(12, D),
        r02=f(0.2, D), r03=f(0.3, D), r04=f(0.4, D), r05=f(0.5, D), r20=f(2.0, D), r30=f(3.0, D),
        r40=f(4.0, D), r100=f(100, D), s35=f(3.5, D), s43=f(4.3, D),
        c0005=f(0.0005, C), c0006=f(0.0006, C), c0008=f(0.0008, C), c001=f(0.001, C),
        c0012=f(0.0012, C), c0015=f(0.0015, C), c002=f(0.002, C),
        tb30=tb(30), tb31=tb(31), tb32=tb(32),
        e2=f(2, L), e25=f(2.5, L), e8=f(8, L), e80=f(80, L), e84=f(84, L), e85=f(85, L),
        e400=f(400, L), l8000=f(8000, L * L),
        series="\n".join(series),
    )
    open(os.path.join(out, name + ".inp"), "w").write(BASE.format(**vals))

# User-prepared climate file for January 2025, for the SI deck: daily max/min (deg C), no
# evaporation, wind (km/h).
lines = []
c = lambda t: (t - 32) * 5 / 9
for d in range(1, 32):
    base = 22 if d < 16 else (42 if d < 20 else 28)
    lines.append(f"STA01 2025 01 {d:02d} {c(base + 9 + 2 * math.sin(d)):.1f} "
                 f"{c(base - 9 + 2 * math.cos(d)):.1f} * {13 + 6 * math.sin(d / 3):.1f}")
open(os.path.join(out, "snow_climate.dat"), "w").write("\n".join(lines) + "\n")

deck("snow", "Snowmelt: three snow packs, plowing between subareas, out of the system, to "
     "melt and to another subcatchment, areal depletion, rain on snow, an LID", False)
deck("snow_si", "Snowmelt in SI units, temperatures from a climate file", True, temp_file=True)
deck("snow_ignored", "Snowmelt ignored", False, "IGNORE_SNOWMELT      YES\n")

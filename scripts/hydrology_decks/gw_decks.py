"""Writes the groundwater test decks into crates/inundate-io/tests/swmm."""
import math, os, sys
out = sys.argv[1]

def rain_lines(name):
    # Three storms: 6/28 06:00-12:00, 7/2 14:00-17:00, 7/4 01:00-03:30, 15-min intensities.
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
REPORT_STEP          01:00:00
WET_STEP             00:05:00
DRY_STEP             01:00:00
ROUTING_STEP         0:00:10
{options}
[EVAPORATION]
MONTHLY  {evap}

[RAINGAGES]
G1  INTENSITY  0:15  1.0  TIMESERIES R1

[SUBCATCHMENTS]
S1  G1  J1  {a4}   35  {w400}  2.0  0
S2  G1  J1  {a25}  60  {w300}  1.5  0
S3  G1  J2  {a6}   20  {w500}  3.0  0
S4  G1  J2  {a3}   45  {w250}  1.0  0
S5  G1  O1  {a2}   30  {w200}  1.0  0
S6  G1  J2  {a15}  10  {w150}  4.0  0

[SUBAREAS]
S1  0.012 0.15 {d06} {d20} 25 OUTLET
S2  0.015 0.20 {d08} {d25} 10 PERVIOUS 50
S3  0.013 0.10 {d05} {d15} 0  IMPERVIOUS 30
S4  0.011 0.25 {d07} {d30} 50 OUTLET
S5  0.012 0.15 {d06} {d20} 30 OUTLET
S6  0.014 0.18 {d09} {d22} 20 OUTLET

[INFILTRATION]
S1  {r30} {r05} 4.0  7  0     HORTON
S2  {r40} {r03} 3.0  5  {d20} MODIFIED_HORTON
S3  {s43} {r04} 0.3       GREEN_AMPT
S4  75   {r05} 7         CURVE_NUMBER
S5  {r30} {r05} 4.0  7  0     HORTON
S6  {s35} {r20} 0.25      GREEN_AMPT

[LID_CONTROLS]
Cell   BC
Cell   SURFACE  {d6}  0.1  0.1  1.0  5
Cell   SOIL     {d24} 0.45 0.20 0.08 {r15} 35  {s35}
Cell   STORAGE  {d12} 0.70 {r025} 0
Cell   DRAIN    0.5  0.5  {d6}  0

[LID_USAGE]
S4  Cell    2  {l1000} 0   10  30  0

[AQUIFERS]
;Name Por  WP   FC   Ksat  Kslope Tslope ETu  ETs   Seep  Ebot  Egw   Umc  [ETupat]
A1    0.50 0.15 0.30 {r50} 10     {t15}  0.35 {e14} {r002} {e80} {e92} 0.30
A2    0.46 0.13 0.23 {r30} 12     {t10}  0.50 {e6}  {r001} {e80} {e95} 0.28 EP
A3    0.40 0.10 0.25 {r10} 8      {t20}  0.20 {e3}  {r0}   {e80} {e99} 0.35

[GROUNDWATER]
;Sub Aquifer Node Esurf A1     B1  A2     B2  A3      Dsw  Egwt  Ebot  Egw   Umc
S1   A1      J1   {e100} {g0008} 1.8 0     0   0       0    *
S2   A2      J1   {e100} 0      0   0      0   0       0    *
S3   A1      J2   {e101} {g0008} 1.8 {g0005} 1   {g00001} {e4} {e86} {e78} {e93} 0.35
S4   A2      J2   {e100} {g0006} 1.5 0     0   0       0    *     *     {e91}
S5   A1      O1   {e100} {g0008} 1.8 0     0   0       0    *
S6   A3      J2   {e100} {g0004} 2.0 0     0   0       0    {e85}

[GWF]
S2   LATERAL  {lat}
S2   DEEP     {deep}
S6   DEEP     {deep6}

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

[PATTERNS]
EP  MONTHLY  1 1 1 1 1 0.6 1.4 1 1 1 1 1

[TIMESERIES]
{series}

[REPORT]
SUBCATCHMENTS ALL
NODES ALL
LINKS ALL
"""

EVAP = [0.02, 0.04, 0.08, 0.12, 0.16, 0.20, 0.22, 0.19, 0.14, 0.09, 0.05, 0.03]

def deck(name, title, si, options=""):
    # US values, converted for SI decks (not exactly the same model, just plausible values).
    L = 0.3048 if si else 1.0          # ft -> m
    D = 25.4 if si else 1.0            # in -> mm
    A = 0.4047 if si else 1.0          # ac -> ha
    G = 0.02832 / 0.4047 if si else 1.0  # cfs/ac -> cms/ha per unit head^b (approximate)
    f = lambda v, k: f"{v * k:.6g}"
    rain = rain_lines("R1")
    if si:
        rain = [" ".join(r.split()[:3] + [f"{float(r.split()[3]) * 25.4:.2f}"]) for r in rain]
    vals = dict(
        title=title, flow="CMS" if si else "CFS", options=options,
        evap=" ".join(f(v, D) for v in EVAP),
        a4=f(4.0, A), a25=f(2.5, A), a6=f(6.0, A), a3=f(3.0, A), a2=f(2.0, A), a15=f(1.5, A),
        w400=f(400, L), w300=f(300, L), w500=f(500, L), w250=f(250, L), w200=f(200, L), w150=f(150, L),
        d05=f(0.05, D), d06=f(0.06, D), d07=f(0.07, D), d08=f(0.08, D), d09=f(0.09, D),
        d15=f(0.15, D), d20=f(0.20, D), d22=f(0.22, D), d25=f(0.25, D), d30=f(0.30, D),
        d6=f(6, D), d12=f(12, D), d24=f(24, D),
        r0=f(0.0, D), r001=f(0.001, D), r002=f(0.002, D), r025=f(0.25, D), r03=f(0.3, D),
        r04=f(0.4, D), r05=f(0.5, D), r10=f(1.0, D), r15=f(1.5, D), r20=f(2.0, D), r30=f(3.0, D),
        r40=f(4.0, D), r50=f(5.0, D),
        s35=f(3.5, D), s43=f(4.3, D),
        t10=f(10, 1 / L), t15=f(15, 1 / L), t20=f(20, 1 / L),
        e2=f(2, L), e25=f(2.5, L), e3=f(3, L), e4=f(4, L), e6=f(6, L), e8=f(8, L), e14=f(14, L),
        e78=f(78, L), e80=f(80, L), e84=f(84, L), e85=f(85, L), e86=f(86, L), e91=f(91, L),
        e92=f(92, L), e93=f(93, L), e95=f(95, L), e99=f(99, L), e100=f(100, L), e101=f(101, L),
        e400=f(400, L),
        l1000=f(1000, L * L),
        g0008=f(0.0008, G), g0006=f(0.0006, G), g0005=f(0.0005, G), g0004=f(0.0004, G),
        g00001=f(0.00001, G),
        lat=f"{0.0003 * G:.6g}*STEP(HGW-HCB)*(HGW-HCB)^1.5*THETA/PHI+{1e-5 * G:.3g}*K*FU/KS",
        deep=f"{0.001 * D:.6g}*KS*HGW/HGS+{1e-6:.3g}*A*FI",
        deep6="0.0001*KS*THETA",
        series="\n".join(rain),
    )
    open(os.path.join(out, name + ".inp"), "w").write(BASE.format(**vals))

deck("gw", "Groundwater: aquifers, flow equations, custom flow expressions, a fixed surface "
     "water depth, an LID over an aquifer, a shallow water table and flow to an outfall", False)
deck("gw_si", "Groundwater in SI units", True)
deck("gw_ignored", "Groundwater ignored", False, "IGNORE_GROUNDWATER   YES\n")

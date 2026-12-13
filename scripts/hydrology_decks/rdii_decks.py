"""Writes the RDII test decks into crates/inundate-io/tests/swmm."""
import math, os, sys
out = sys.argv[1]

def storms(name, si, scale=1.0, shift=0.0):
    rows = []
    def storm(date, h0, n, peak, step=0.25):
        for i in range(n + 1):
            v = scale * peak * math.sin(math.pi * i / n) if i < n else 0.0
            if si:
                v *= 25.4
            t = h0 + shift + i * step
            rows.append(f"{name} {date} {int(t):02d}:{int(round((t % 1) * 60)):02d} {v:.3f}")
    storm("03/29/2025", 4.0, 20, 0.6)
    storm("03/31/2025", 18.0, 16, 1.0)   # runs over midnight into April
    storm("04/02/2025", 10.0, 8, 0.4)
    return rows

BASE = """[TITLE]
{title}

[OPTIONS]
FLOW_UNITS           {flow}
INFILTRATION         HORTON
FLOW_ROUTING         DYNWAVE
START_DATE           03/28/2025
START_TIME           00:00:00
REPORT_START_DATE    03/28/2025
REPORT_START_TIME    00:00:00
END_DATE             04/04/2025
END_TIME             00:00:00
DRY_DAYS             2
REPORT_STEP          01:00:00
WET_STEP             00:05:00
DRY_STEP             01:00:00
ROUTING_STEP         0:00:30
{options}
[ADJUSTMENTS]
RAINFALL     1 1 1.2 0.85 1 1 1 1 1 1 1 1

[RAINGAGES]
G1  INTENSITY  0:15  1.0  TIMESERIES R1
G2  INTENSITY  0:15  1.0  TIMESERIES R2
G3  INTENSITY  0:15  1.0  TIMESERIES R1

[SUBCATCHMENTS]
S1  G1  J1  {a4}   35  {w400}  2.0  0
S2  G2  J1  {a25}  60  {w300}  1.5  0

[SUBAREAS]
S1  0.012 0.15 {d06} {d20} 25 OUTLET
S2  0.015 0.20 {d08} {d25} 10 OUTLET

[INFILTRATION]
S1  {r30} {r05} 4.0  7  0     HORTON
S2  {r40} {r03} 3.0  5  0     HORTON

[HYDROGRAPHS]
;Group Month   Type    R     T     K    Dmax   Drec   D0
UH1  G1
UH1  ALL     SHORT   0.03  0.05  2.0  {d01}  {d005} {d002}
UH1  ALL     MEDIUM  0.05  2.0   3.0  {d02}  {d01}  0
UH1  ALL     LONG    0.04  6.0   5.0
UH1  APRIL   SHORT   0.06  0.5   1.5  {d0}   {d0}   {d0}
UH2  G3
UH2  ALL     0.02 1.0 2.0  0.03 3.0 4.0  0.01 8.0 6.0
UH2  MAR     0.03 0.75 2.5 0.02 2.0 3.0  0 1 1  {d03} {d02} {d01}
UH3  ALL     SHORT   0.08  0.25  2.0

[RDII]
J2   UH1  {a20}
J3   UH2  {a35}
J4   UH3  {a10}
J4   UH1  {a12}
O1   UH2  {a5}

[JUNCTIONS]
J1   {e86}  {e8}  0  0  0
J2   {e85}  {e8}  0  0  0
J3   {e84}  {e8}  0  0  0
J4   {e83}  {e8}  0  0  0

[OUTFALLS]
O1   {e80}   FREE  NO

[CONDUITS]
C1   J1  J2  {e400}  0.013  0  0  0  0
C2   J2  J3  {e400}  0.013  0  0  0  0
C3   J3  J4  {e400}  0.013  0  0  0  0
C4   J4  O1  {e400}  0.013  0  0  0  0

[XSECTIONS]
C1   CIRCULAR  {e2}    0  0  0  1
C2   CIRCULAR  {e25}   0  0  0  1
C3   CIRCULAR  {e25}   0  0  0  1
C4   CIRCULAR  {e3}    0  0  0  1

[TIMESERIES]
{series}

[REPORT]
SUBCATCHMENTS ALL
NODES ALL
LINKS ALL
"""

def deck(name, title, si, options=""):
    L = 0.3048 if si else 1.0
    D = 25.4 if si else 1.0
    A = 0.4047 if si else 1.0
    f = lambda v, k: f"{v * k:.6g}"
    series = storms("R1", si) + storms("R2", si, 0.7, 0.5)
    vals = dict(
        title=title, flow="CMS" if si else "CFS", options=options,
        a4=f(4.0, A), a25=f(2.5, A), a20=f(20, A), a35=f(35, A), a10=f(10, A), a12=f(12, A),
        a5=f(5, A), w400=f(400, L), w300=f(300, L),
        d0=f(0, D), d002=f(0.02, D), d005=f(0.05, D), d01=f(0.1, D), d02=f(0.2, D),
        d03=f(0.3, D), d06=f(0.06, D), d08=f(0.08, D), d20=f(0.2, D), d25=f(0.25, D),
        r03=f(0.3, D), r05=f(0.5, D), r30=f(3.0, D), r40=f(4.0, D),
        e2=f(2, L), e25=f(2.5, L), e3=f(3, L), e8=f(8, L), e80=f(80, L), e83=f(83, L),
        e84=f(84, L), e85=f(85, L), e86=f(86, L), e400=f(400, L),
        series="\n".join(series),
    )
    open(os.path.join(out, name + ".inp"), "w").write(BASE.format(**vals))

deck("rdii", "RDII: three unit hydrograph groups (new and old line formats, monthly sets, "
     "initial abstraction), shared and default gages, rainfall adjustments over a month's end", False)
deck("rdii_si", "RDII in SI units", True)

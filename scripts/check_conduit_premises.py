#!/usr/bin/env python3
"""Check which geometry EPA SWMM's conduit premises use, from EPA SWMM's own state.

``crates/inundate-io/tests/swmm/expressions.inp`` reads conduit DEPTH and VELOCITY in
control rules (probes R2, R3, R4, R14 and R15). EPA SWMM evaluates the rules for the step
that ends at ``t`` on its state at ``t - 5 s``; each probe's setting, and so the premise's
value, follows from its flow and depth at ``t``. This script recomputes those values from
the state at ``t - 5 s`` with EPA SWMM's formula (``dwflow.c``: ``findSurfArea`` and
``getFlowClass``; ``link.c``: ``link_getVelocity``) twice: with EPA SWMM's own critical
depth, normal depth and circle area (``scripts/swmm_flow_depths.c``), and with the exact
ones Inundate uses (Section 3.3 of the spec). It prints the largest difference of each
from EPA SWMM's value.

Usage::

    sed 's/^REPORT_STEP 00:05:00/REPORT_STEP 00:00:05/' \
        crates/inundate-io/tests/swmm/expressions.inp > fine.inp
    python scripts/swmm_reference.py report fine.inp fine.csv
    python scripts/check_conduit_premises.py fine.csv path/to/swmm_flow_depths
"""

import csv
import math
import subprocess
import sys

FUDGE = 0.0001  # ft, EPA SWMM's FUDGE
G = 32.2  # ft/s², EPA SWMM's GRAVITY
PHI = 1.486


def load(path):
    d = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            v = r["h"] if r["element_type"] == "node" else r["Q"]
            d.setdefault(int(float(r["t"])), {})[r["element_id"]] = float(v)
    return d


def setting(d, t, k, lo, hi):
    """Probe k's premise value at t: its setting from flow and depth, through curve Kk."""
    s = d[t][f"R{k}"] / (10.0 * math.sqrt(d[t][f"P{k}"]))
    return lo + (s - 0.2) / 0.8 * (hi - lo)


class Swmm:
    """EPA SWMM's own functions for one circular conduit."""

    def __init__(self, exe, diameter, n, slope):
        self.args = [exe, str(diameter), str(n), str(slope)]

    def ask(self, kind, values):
        text = "".join(f"{kind} {v!r}\n" for v in values)
        out = subprocess.run(self.args, input=text, capture_output=True, text=True, check=True)
        return [float(x) for x in out.stdout.split()]


class Exact:
    """The exact circle: area, critical depth and normal depth by bisection; above the
    largest Manning flow the normal depth is the depth that carries it (Inundate's
    ``normal_depth``)."""

    def __init__(self, diameter, n, slope):
        self.d, self.n, self.s = diameter, n, slope

    def area(self, y):
        y = min(max(y, 0.0), self.d)
        th = 2.0 * math.acos(1.0 - 2.0 * y / self.d)
        return self.d * self.d / 8.0 * (th - math.sin(th))

    def width(self, y):
        return 2.0 * math.sqrt(max(y * (self.d - y), 0.0))

    def manning(self, y):
        th = 2.0 * math.acos(1.0 - 2.0 * y / self.d)
        a, p = self.area(y), self.d * th / 2.0
        return PHI / self.n * a * (a / p) ** (2.0 / 3.0) * math.sqrt(self.s) if p > 0 else 0.0

    def bisect(self, f, lo, hi):
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if f(mid) else (lo, mid)
        return 0.5 * (lo + hi)

    def ycrit(self, q):
        if q <= 0:
            return 0.0
        return min(self.bisect(lambda y: q * q * self.width(y) > G * self.area(y) ** 3, 0.0, self.d), self.d)

    def ynorm(self, q):
        if q <= 0:
            return 0.0
        top = self.bisect(lambda y: self.manning(y + 1e-9) > self.manning(y), 0.0, self.d)
        if self.manning(top) <= q:
            return top
        return self.bisect(lambda y: self.manning(y) < q, 0.0, top)


def conduit_depth(y1, y2, full, off2, q, fall):
    """dwflow.c for a conduit flowing from end 1 to end 2 with offset off2 at end 2."""
    y1 = min(max(y1, FUDGE), full)
    y2 = min(max(y2, FUDGE), full)
    if not (y1 >= full and y2 >= full) and off2 > 0.0:
        if y1 > FUDGE and y2 > FUDGE:
            if y2 < fall(q):
                y2 = max(fall(q), FUDGE)
        elif y1 > FUDGE:
            y2 = max(fall(q), FUDGE)
    return min(0.5 * (y1 + y2), full)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    d = load(sys.argv[1])
    exe = sys.argv[2]
    # (probe, conduit, diameter, length, slope, upstream node, its invert below the
    # conduit's, downstream node, its depth below the conduit's invert, curve range)
    s1 = 1.0 / math.sqrt(400.0**2 - 1.0)
    s3 = 2.0 / math.sqrt(200.0**2 - 2.0**2)
    times = [t for t in sorted(d) if t % 600 == 0 and 0 < t < 43_200]
    for name, conduit, dia, slope, up, down_drop, depth_probe, vel_probe, sign in [
        ("C1", "C1", 1.5, s1, "SA", 1.0, (2, 0.0, 1.5), (3, 0.0, 10.0), 1.0),
        ("C3", "C3", 1.0, s3, "SA", None, (14, 0.0, 1.0), (15, 0.0, 20.0), 1.0),
    ]:
        sw, ex = Swmm(exe, dia, 0.013, slope), Exact(dia, 0.013, slope)
        q = [abs(d[t - 5][conduit]) for t in times]
        yc, yn = sw.ask("c", q), sw.ask("n", q)
        swmm_fall = dict(zip(q, (min(a, b) for a, b in zip(yc, yn))))
        exact_fall = {v: min(ex.ycrit(v), ex.ynorm(v)) for v in q}
        for label, fall, area in [
            ("EPA SWMM's geometry", swmm_fall, None),
            ("exact geometry", exact_fall, ex.area),
        ]:
            depths = []
            for t, qt in zip(times, q):
                if conduit == "C1":
                    y1 = d[t - 5]["SA"]
                    y2 = d[t - 5]["SB"] - down_drop
                else:
                    y1 = d[t - 5]["SA"] - 0.5
                    y2 = 0.0  # O6 sits at its invert, below C3's outlet offset
                depths.append(conduit_depth(y1, y2, dia, 1.0 if conduit == "C1" else 0.5, qt, lambda v: fall[v]))
            areas = sw.ask("a", depths) if area is None else [area(y) for y in depths]
            k, lo, hi = depth_probe
            errs = [(abs(min(setting(d, t, k, lo, hi), hi) - y), t) for t, y in zip(times, depths)]
            dd = max(e for e, _ in errs)
            off = [t for e, t in errs if e > 1e-4]
            k, lo, hi = vel_probe
            dv = max(
                abs(setting(d, t, k, lo, hi) - sign * d[t - 5][conduit] / a)
                for t, a in zip(times, areas)
            )
            print(f"{name} with {label}: depth {dd:.2e} ft, velocity {dv:.2e} ft/s; "
                  f"depth off by more than 1e-4 ft at {off or 'no'} s of {len(times)} times")
    # C2 is adverse, so EPA SWMM reverses it; both ends are wet and unoffset.
    sw, ex = Swmm(exe, 2.0, 0.013, 0.01), Exact(2.0, 0.013, 0.01)
    depths = [0.5 * (min(d[t - 5]["SB"], 2.0) + min(max(d[t - 5]["SA"], FUDGE), 2.0)) for t in times]
    for label, areas in [("EPA SWMM's geometry", sw.ask("a", depths)), ("exact geometry", [ex.area(y) for y in depths])]:
        dv = max(abs(setting(d, t, 4, -10.0, 10.0) + d[t - 5]["C2"] / a) for t, a in zip(times, areas))
        dd = max(abs(min(setting(d, t, 16, 0.0, 2.0), 2.0) - y) for t, y in zip(times, depths))
        print(f"C2 with {label}: depth {dd:.2e} ft, velocity {dv:.2e} ft/s")


if __name__ == "__main__":
    main()

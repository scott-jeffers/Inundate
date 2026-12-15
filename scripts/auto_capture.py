"""Give every manhole of a coupled model an HEC-22 grate capture, from its own street (spec 7).

For each manhole this reads the ground around it from the model's bed and finds the street:
a first guess of the longitudinal slope SL from the mean gradient over a window of --window m
(at least 2.5 pixels), then SL and the cross slope Sx together by least squares of
z = a + g.o + Sx |t| (t the distance from the street line through the manhole; pixels within
3/4 of a pixel of the line are left out, since they average the V's bottom). A valley, the
ground rising away from the manhole on both sides, is a two-sided (V) street. It takes the
roughness at the manhole and a square grate of the manhole's opening (or --grate-length and
--grate-width). It then fits the capture curve for that street on the inlet probe
(`scripts/small1d2d/calibrate_capture.py`), once per street (streets within --tol, 5 %, in
SL and Sx share a fit), and writes `capture` and `capture_radius` into the manhole. Fits are
kept in --work (default: capture_fits beside OUT) and reused by later runs.

A manhole where the ground shows no valley (a plane, a sag, a one-sided street whose curb the
bed does not show) keeps its law, with a note, unless --sides 1 and --sx are given; --sl and
--sx override the measured slopes for every manhole.

    python scripts/auto_capture.py coupling.json OUT.json --inundate BIN [--work DIR]
        [--radius 2.0] [--window 5.0] [--tol 0.05]
        [--grate P_BAR-50] [--sl S] [--sx S] [--sides 1|2]
"""
import argparse, json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "small1d2d"))
import calibrate_capture  # noqa: E402


def read_asc(path):
    head, rows = {}, []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            if parts[0].replace("_", "").isalpha():
                head[parts[0].lower()] = float(parts[1])
            else:
                rows.append([float(v) for v in parts])
    nodata = head.get("nodata_value", -9999.0)
    grid = list(reversed(rows))  # row 0 at the bottom (y increasing)
    return head["xllcorner"], head["yllcorner"], head["cellsize"], grid, nodata


def bed_sampler(cfg, folder):
    """The bed as f(x, y), and its pixel size (None for an analytic bed)."""
    b = cfg["surface"]["bed"]
    kind = b["type"]
    if kind == "flat":
        return (lambda x, y: b["z"]), None
    if kind == "plane":
        z0, sx, sy = b["z0"], b.get("slope_x", 0.0), b.get("slope_y", 0.0)
        x0, y0 = cfg["surface"]["x0"], cfg["surface"]["y0"]
        return (lambda x, y: z0 - sx * (x - x0) - sy * (y - y0)), None
    if kind == "ascii_grid":
        x0, y0, d, g, nodata = read_asc(os.path.join(folder, b["path"]))

        def at(x, y):
            i, j = math.floor((x - x0) / d), math.floor((y - y0) / d)
            if 0 <= j < len(g) and 0 <= i < len(g[0]) and g[j][i] != nodata:
                return g[j][i]
            return None
        return at, d
    raise SystemExit(f"bed type {kind} is not read here")


def n_at(cfg, folder, x, y):
    n = cfg["surface"]["manning_n"]
    if isinstance(n, (int, float)):
        return float(n)
    x0, y0, d, g, _ = read_asc(os.path.join(folder, n["ascii_grid"]))
    return g[math.floor((y - y0) / d)][math.floor((x - x0) / d)]


def street(at, d, x, y, window):
    """(SL, Sx, sides) of the ground around (x, y), or None where it shows no valley."""
    d = d or 0.5
    window = max(window, 2.5 * d)
    k = max(2, math.ceil(window / d))
    edges = []  # (unit direction, slope along it, midpoint offset)
    for j in range(-k, k + 1):
        for i in range(-k, k + 1):
            px, py = x + i * d, y + j * d
            if math.hypot(i * d, j * d) > window:
                continue
            z = at(px, py)
            if z is None:
                continue
            for (ex, ey) in ((1.0, 0.0), (0.0, 1.0)):
                z2 = at(px + ex * d, py + ey * d)
                if z2 is not None:
                    edges.append(((ex, ey), (z2 - z) / d, (i * d + ex * d / 2, j * d + ey * d / 2)))
    gx = [s for (e, s, _) in edges if e[0] == 1.0]
    gy = [s for (e, s, _) in edges if e[1] == 1.0]
    if not gx or not gy:
        return None
    mx, my = sum(gx) / len(gx), sum(gy) / len(gy)  # mean gradient (rising direction)
    sl = math.hypot(mx, my)
    if sl < 1e-4:
        return None  # flat: a sag or a pond, not an on-grade inlet
    px_, py_ = -my / sl, mx / sl  # across the street
    dev, sides_seen = [], [0, 0]
    for (ex, ey), s, (ox, oy) in edges:
        c = ex * px_ + ey * py_
        if abs(c) < 0.7:
            continue
        r = (s - (mx * ex + my * ey)) / c  # cross slope along +p at this edge
        dev.append(abs(r))
        side = ox * px_ + oy * py_  # which side of the manhole the edge lies on
        if abs(side) > d / 2 and abs(r) > 1e-4:
            # Rising away from the manhole on this side: a valley wall.
            if (r > 0) == (side > 0):
                sides_seen[0 if side < 0 else 1] += 1
    if not dev:
        return None
    # Refine SL and Sx together: least squares of z = a + g.(o) + Sx |t| over the window, where t
    # is the distance from the street line through the manhole, leaving out pixels within 3/4 of
    # a pixel of it (a pixel on the line averages the V's bottom and reads it too high).
    # Iterated, since the line's direction comes from g.
    pix = []
    for j in range(-k, k + 1):
        for i in range(-k, k + 1):
            ox, oy = i * d, j * d
            if math.hypot(ox, oy) <= window:
                z = at(x + ox, y + oy)
                if z is not None:
                    pix.append((ox, oy, z))
    sx = sum(dev) / len(dev)
    for _ in range(4):
        rows = [(1.0, ox, oy, abs(ox * px_ + oy * py_), z) for ox, oy, z in pix
                if abs(ox * px_ + oy * py_) >= 0.75 * d]
        if len(rows) < 6:
            break
        sol = lstsq([r[:4] for r in rows], [r[4] for r in rows])
        if sol is None:
            break
        _, gx_, gy_, sx = sol
        sl = math.hypot(gx_, gy_)
        if sl < 1e-4:
            return None
        px_, py_ = -gy_ / sl, gx_ / sl
    if sx < 0.002 or min(sides_seen) == 0:
        return None
    return sl, sx, 2


def lstsq(a, b):
    """Least squares by the normal equations (small, well-posed systems only)."""
    n = len(a[0])
    m = [[sum(r[i] * r[j] for r in a) for j in range(n)] + [sum(r[i] * v for r, v in zip(a, b))]
         for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[p][c]) < 1e-12:
            return None
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r != c:
                f = m[r][c] / m[c][c]
                m[r] = [u - f * w for u, w in zip(m[r], m[c])]
    return [m[i][n] / m[i][i] for i in range(n)]


def sig2(v):
    return float(f"{v:.2g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("coupling")
    ap.add_argument("out")
    ap.add_argument("--inundate", required=True)
    ap.add_argument("--work", default=None, help="fits are kept here (default OUT's folder)")
    ap.add_argument("--radius", type=float, default=2.0)
    ap.add_argument("--window", type=float, default=5.0)
    ap.add_argument("--tol", type=float, default=0.05,
                    help="relative SL and Sx difference within which streets share a fit")
    ap.add_argument("--grate", default="P_BAR-50")
    ap.add_argument("--grate-length", type=float, default=None)
    ap.add_argument("--grate-width", type=float, default=None)
    ap.add_argument("--sl", type=float, default=None)
    ap.add_argument("--sx", type=float, default=None)
    ap.add_argument("--sides", type=int, default=None, choices=[1, 2])
    a = ap.parse_args()
    folder = os.path.dirname(os.path.abspath(a.coupling))
    cfg = json.load(open(a.coupling))
    at, d = bed_sampler(cfg, folder)
    work = a.work or os.path.join(os.path.dirname(os.path.abspath(a.out)), "capture_fits")
    # Fits already made in WORK (by an earlier run, on this model or another) are reused.
    fits = {}
    if os.path.isdir(work):
        for name in sorted(os.listdir(work)):
            saved = os.path.join(work, name, "fit.json")
            if os.path.exists(saved):
                f = json.load(open(saved))
                fits[tuple(f["key"])] = (f["curve"], f["worst"])
    for m in cfg["manholes"]:
        s = street(at, d, m["x"], m["y"], a.window)
        sl = a.sl if a.sl is not None else (s[0] if s else None)
        sx = a.sx if a.sx is not None else (s[1] if s else None)
        sides = a.sides or (s[2] if s else None)
        if sl is None or sx is None or sides is None:
            print(f"{m['id']}: no street found around it; its law is kept", file=sys.stderr)
            continue
        n = n_at(cfg, folder, m["x"], m["y"])
        side = math.sqrt(m["area"])
        lg, wg = a.grate_length or side, a.grate_width or side
        key = (sig2(sl), sig2(sx), round(n, 4), sides, round(lg, 3), round(wg, 3), a.grate,
               a.radius)
        # Streets within --tol of one already fitted share its curve (HEC-22 capture changes
        # slowly with SL and Sx; each fit costs minutes).
        for k2 in fits:
            if (k2[2:] == key[2:] and abs(math.log(k2[0] / key[0])) <= a.tol
                    and abs(math.log(k2[1] / key[1])) <= a.tol):
                key = k2
                break
        if key not in fits:
            name = "_".join(str(v) for v in key)
            print(f"fitting street {key} for {m['id']}", file=sys.stderr, flush=True)
            curve, res, worst = calibrate_capture.fit(
                os.path.join(work, name), a.inundate, key[0], key[1], key[2], sides, lg, wg,
                a.grate, a.radius, log=lambda t: print("  " + t, file=sys.stderr, flush=True))
            fits[key] = (curve, worst)
            json.dump({"key": list(key), "curve": curve, "worst": worst},
                      open(os.path.join(work, name, "fit.json"), "w"))
        curve, worst = fits[key]
        m["capture"] = curve
        m["capture_radius"] = a.radius
        print(f"{m['id']}: SL {key[0]}, Sx {key[1]}, n {key[2]}, {sides}-sided, grate "
              f"{lg:.2f} x {wg:.2f} m: fitted within {worst:.1%} of HEC-22")
    json.dump(cfg, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()

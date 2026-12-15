"""Inlet capture probe: one manhole on a short street, at several cell sizes.

A stretch (40 m by default) of street, by default plane_h5's (ground
z = 100 - SL x + Sx |y - 100| with SL = Sx = 0.01, the street line along y = 100),
carries a steady inflow from its upstream edge to Manning sheet-flow outflows (slope SL)
along its downstream edge. With --sides 1 the street is one-sided: a curb (wall) along
y = 100 and the ground rising by Sx away from it, the grate against the curb. One manhole
(1 m² opening, orifice c_o 0.65, as plane_h5's) sits on the street line at x = 20 and drains
through a 0.6 m pipe to a free outfall, so it never surcharges: the capture is the inlet's
alone.

    python scripts/small1d2d/inlet_probe.py WORK --inundate BIN [--cells 2.6 1.3 0.64 0.32]
        [--q 0.05] [--cw 0.5] [--capture curve.json] [--footprint] [--duration 1200]

Prints, per cell size, the steady intake (mean over the last 300 s), its share of the
inflow, and the depth in the manhole's cell.
"""
import argparse, csv, json, math, os, subprocess, time

NET = """[OPTIONS]
FLOW_UNITS CMS
FLOW_ROUTING DYNWAVE
LINK_OFFSETS DEPTH
START_DATE 01/01/2024
START_TIME 00:00:00
END_DATE 01/01/2024
END_TIME 01:00:00
ROUTING_STEP 0:00:05
[JUNCTIONS]
M1 {inv:.4f} 2.0 0 0 0
[OUTFALLS]
OF1 {out:.4f} FREE NO
[CONDUITS]
P1 M1 OF1 80.0 0.013 0 0 0 0
[XSECTIONS]
P1 CIRCULAR 0.6 0 0 0 1
"""


def ground(x, y, a):
    sl, sx = getattr(a, "sl", 0.01), getattr(a, "sx", 0.01)
    return 100.0 - sl * x + sx * abs(y - 100.0)


def case(work, d, a):
    sides = getattr(a, "sides", 2)
    nx = round(a.length / d)
    d = a.length / nx
    if sides == 2:
        ny = round(a.width / d) | 1  # odd, so the street line runs mid-cell as in plane_h5
        y0 = 100.0 - ny * d / 2
        ym = 100.0
    else:
        ny = max(1, round(a.width / 2 / d))
        y0 = 100.0  # the curb
        ym = 100.0 + math.sqrt(getattr(a, "area", 1.0)) / 2  # the grate against the curb
    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, "bed.asc"), "w") as f:
        f.write(f"ncols {nx}\nnrows {ny}\nxllcorner 0\nyllcorner {y0}\ncellsize {d}\n"
                "NODATA_value -9999\n")
        for j in reversed(range(ny)):
            f.write(" ".join(f"{ground((i + 0.5) * d, y0 + (j + 0.5) * d, a):.6f}"
                             for i in range(nx)) + "\n")
    rim = ground(a.x, ym, a)
    open(os.path.join(work, "network.inp"), "w").write(NET.format(inv=rim - 2.0, out=rim - 2.8))
    mh = {"id": "M1", "x": a.x, "y": ym, "crest": rim, "area": getattr(a, "area", 1.0),
          "perimeter": 2 * math.sqrt(math.pi), "co": 0.65}
    if a.cw is not None:
        mh["cw"] = a.cw
    if a.capture:
        mh["capture"] = json.load(open(a.capture))
    if getattr(a, "capture_radius", None):
        mh["capture_radius"] = a.capture_radius
    c = {"surface": {"x0": 0.0, "x1": a.length, "y0": y0, "y1": y0 + ny * d, "cell_size": d,
                     "sub": 1, "manning_n": getattr(a, "n", 0.015),
                     "bed": {"type": "ascii_grid", "path": "bed.asc"},
                     "boundaries": {"left": {"type": "inflow", "series": [[0, a.q], [1e9, a.q]]},
                                    "right": "wall", "top": "wall", "bottom": "wall"}},
         "outflows": [{"x": a.length - d / 2, "y": y0 + (j + 0.5) * d, "width": d,
                      "slope": getattr(a, "sl", 0.01)}
                      for j in range(ny)],
         "manholes": [mh], "network_inp": "network.inp",
         "duration_s": a.duration, "output_interval_s": 30}
    if a.footprint:
        c["inlet_footprint"] = True
    json.dump(c, open(os.path.join(work, "coupling.json"), "w"), indent=1)
    t0 = time.time()
    r = subprocess.run([a.inundate, "couple", "coupling.json", "--threads", "1",
                        # the surface its recorded results used
                        "--implicit-surface", "--out",
                        "out.csv"], cwd=work, capture_output=True, text=True)
    wall = time.time() - t0
    if r.returncode:
        raise SystemExit(r.stderr)
    ex, h = [], []
    cx, cy = int(a.x // d), int((ym - y0) // d)
    cell = f"c{cy * nx + cx}"
    for row in csv.DictReader(open(os.path.join(work, "out.csv"))):
        t = float(row["t"])
        if t < a.duration - 300 - 1e-9:
            continue
        if row["element_type"] == "exchange":
            ex.append(-float(row["Q"]))
        elif row["element_id"] == cell:
            h.append(float(row["h"]))
    q = sum(ex) / len(ex)
    return d, q, q / a.q, sum(h) / len(h), wall


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--inundate", required=True)
    ap.add_argument("--cells", type=float, nargs="+", default=[2.6, 1.3, 0.64, 0.32])
    ap.add_argument("--q", type=float, default=0.05)
    ap.add_argument("--cw", type=float, default=None)
    ap.add_argument("--capture", default=None,
                    help="JSON capture curve for the manhole (scripts/hec22_capture.py --json)")
    ap.add_argument("--x", type=float, default=20.0, help="manhole position along the street (m)")
    ap.add_argument("--length", type=float, default=40.0, help="domain length (m)")
    ap.add_argument("--width", type=float, default=20.0, help="domain width across the street (m)")
    ap.add_argument("--footprint", action="store_true")
    ap.add_argument("--area", type=float, default=1.0, help="manhole opening area (m²)")
    ap.add_argument("--n", type=float, default=0.015, help="Manning's n of the ground")
    ap.add_argument("--sl", type=float, default=0.01, help="longitudinal slope")
    ap.add_argument("--sx", type=float, default=0.01, help="cross slope")
    ap.add_argument("--sides", type=int, default=2, choices=[1, 2],
                    help="2: V street (plane_h5's); 1: curb on one side")
    ap.add_argument("--capture-radius", type=float, default=None,
                    help="spread the capture curve over a disc of this radius (m)")
    ap.add_argument("--duration", type=float, default=1200.0)
    a = ap.parse_args()
    print("| cell (m) | intake (m³/s) | share of inflow | depth in manhole cell (m) | wall (s) |")
    print("| ---: | ---: | ---: | ---: | ---: |")
    for d in a.cells:
        r = case(os.path.join(a.work, f"d{d}"), d, a)
        print(f"| {r[0]:.3f} | {r[1]:.5f} | {r[2]:.3f} | {r[3]:.4f} | {r[4]:.1f} |", flush=True)


if __name__ == "__main__":
    main()

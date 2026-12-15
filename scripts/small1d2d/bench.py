#!/usr/bin/env python3
"""Time OpenSWMM 6 and Inundate on the small coupled 1D/2D models (``make_models.py``).

usage: bench.py MODELS_DIR WORK_DIR --inundate BIN [--models plane_h20,plane_h10,plane_h5]
                [--threads 1,4] [--repeat 1] [--quick] [--explicit] [--explicit-only]

Each model ``MODELS_DIR/NAME`` is copied to ``WORK_DIR/NAME`` (all outputs go there), and it runs, one after the other (never two at once:
OpenSWMM's threads spin-wait and slow down badly when another job holds a core):

- OpenSWMM 6 (``openswmm.engine.run``) coupled, with ``THREADS`` set to each ``--threads``;
- the deck converted by ``scripts/openswmm2d.py NAME.inp mesh inundate/ --runoff inundate``
  with square cells sized so that their number matches the triangles' (and the street line
  y = 100 m falls mid-cell), each cell one subgrid pixel;
- Inundate ``couple --implicit-surface`` coupled, then on the surface alone (no manholes), and ``run`` on the
  pipes alone, with ``--threads`` set to each ``--threads``.

With ``--explicit`` it also runs ``couple --explicit-surface`` (spec 4.5, the default since
15 Dec 2026); with
``--explicit-only`` only OpenSWMM and that.

It prints a Markdown table of wall times (best of ``--repeat``) and Inundate's work counts,
and writes it to ``WORK_DIR/bench.md``. ``--quick`` runs only the coupled cases.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CONVERT = os.path.join(HERE, "..", "openswmm2d.py")
LY = 200.0


def openswmm(inp, threads, repeat):
    src = open(inp).read()
    path = inp[:-4] + f"_t{threads}.inp"
    open(path, "w").write(re.sub(r"(\[OPTIONS\]\n)", rf"\1THREADS {threads}\n", src, count=1))
    best = None
    for _ in range(repeat):
        # Timed inside the child, so Python's start-up is not counted.
        r = subprocess.run([sys.executable, "-c",
                            "import sys, time, openswmm.engine as e; t = time.perf_counter(); "
                            "e.run(sys.argv[1], sys.argv[2], sys.argv[3]); "
                            "print('WALL', time.perf_counter() - t)",
                            path, path[:-4] + ".rpt", path[:-4] + ".out"],
                           capture_output=True, text=True)
        if r.returncode:
            sys.exit(f"OpenSWMM failed on {path}:\n{r.stderr}")
        dt = float(re.search(r"WALL (\S+)", r.stdout).group(1))
        best = dt if best is None else min(best, dt)
    rpt = open(path[:-4] + ".rpt").read()
    steps = re.search(r"Internal Steps \.+\s+(\d+)", rpt)
    return best, int(steps.group(1)) if steps else None


def inundate(cmd, cwd, repeat):
    best, log = None, ""
    for _ in range(repeat):
        t0 = time.perf_counter()
        r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
        dt = time.perf_counter() - t0
        if r.returncode:
            sys.exit(f"{' '.join(cmd)} failed:\n{r.stdout}\n{r.stderr}")
        if best is None or dt < best:
            best, log = dt, r.stdout + r.stderr
    work = {}
    m = re.search(r"in (\d+) steps", log)
    work["steps"] = int(m.group(1)) if m else None
    m = re.search(r"(\d+) linear solves, (\d+) cg iterations", log)
    if m:
        work["linear"], work["cg"] = int(m.group(1)), int(m.group(2))
    return best, work


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("models")
    ap.add_argument("work")
    ap.add_argument("--inundate", required=True)
    ap.add_argument("--models-list", dest="names", default="plane_h20,plane_h10,plane_h5")
    ap.add_argument("--threads", default="1,4")
    ap.add_argument("--repeat", type=int, default=1)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--explicit", action="store_true")
    ap.add_argument("--explicit-only", action="store_true")
    a = ap.parse_args()
    exe = os.path.abspath(a.inundate)
    threads = [int(t) for t in a.threads.split(",")]
    rows = []
    for name in a.names.split(","):
        d = os.path.join(os.path.abspath(a.work), name)
        shutil.copytree(os.path.join(a.models, name), d, dirs_exist_ok=True)
        inp = os.path.join(d, name + ".inp")
        ntri = sum(1 for _ in open(os.path.join(d, name + ".2dm"))
                   if re.match(r"\s*\d+\s+\d+\s+\d+\s+[0-9.]+\s*$", _))
        # Cells as many as triangles, an odd number across the 200 m width.
        k = round(LY / (80000.0 / ntri) ** 0.5)
        k += (k + 1) % 2
        cell = LY / k
        out = os.path.join(d, "inundate")
        subprocess.run([sys.executable, CONVERT, inp, "mesh", out, "--cell", repr(cell),
                        "--cell-px", "1", "--runoff", "inundate", "--output-interval", "60"],
                       check=True, capture_output=True)
        cj = json.load(open(os.path.join(out, "coupling.json")))
        ncell = sum(1 for line in open(os.path.join(out, "rain_RG1.asc")).read().split("\n")[6:]
                    for v in line.split() if float(v) > 0)
        surf = dict(cj, manholes=[])
        json.dump(surf, open(os.path.join(out, "surface_only.json"), "w"), indent=1)
        for t in threads:
            ow, osteps = openswmm(inp, t, a.repeat)
            row = {"model": name, "triangles": ntri, "cells": ncell, "cell_m": cell,
                   "threads": t, "openswmm_s": ow, "openswmm_steps": osteps}
            if not a.explicit_only:
                iw, iwork = inundate([exe, "couple", "coupling.json", "--threads", str(t),
                                      "--implicit-surface", "--out", "coupled.csv"], out, a.repeat)
                row.update({"inundate_s": iw, **{f"coupled_{k}": v for k, v in iwork.items()}})
            if a.explicit or a.explicit_only:
                ew, ework = inundate([exe, "couple", "coupling.json", "--threads", str(t),
                                      "--explicit-surface", "--out", "explicit.csv"],
                                     out, a.repeat)
                row.update({"explicit_s": ew, "explicit_steps": ework.get("steps")})
            if not (a.quick or a.explicit_only):
                sw, swork = inundate([exe, "couple", "surface_only.json", "--threads", str(t),
                                      "--implicit-surface", "--out", "surface.csv"], out, a.repeat)
                pw, pwork = inundate([exe, "run", "network.inp", "--threads", str(t),
                                      "--out", "pipes.csv"], out, a.repeat)
                row.update({"surface_s": sw, "pipes_s": pw,
                            **{f"surface_{k}": v for k, v in swork.items()}})
            rows.append(row)
            print(json.dumps(row), flush=True)
    lines = ["| model | triangles / cells | threads | OpenSWMM s | Inundate coupled s | ratio "
             "| Inundate explicit s | ratio "
             "| Inundate surface only s | Inundate pipes only s | Inundate steps "
             "| linear solves coupled / surface | CG iterations coupled / surface |",
             "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: "
             "| ---: | ---: |"]
    for r in rows:
        f = lambda k: f"{r[k]:.2f}" if r.get(k) is not None else ""  # noqa: E731
        ratio = lambda k: (f"{r[k] / r['openswmm_s']:.2f}x"  # noqa: E731
                           if r.get(k) is not None else "")
        lines.append(
            f"| {r['model']} | {r['triangles']:,} / {r['cells']:,} | {r['threads']} "
            f"| {f('openswmm_s')} | {f('inundate_s')} | {ratio('inundate_s')} "
            f"| {f('explicit_s')} | {ratio('explicit_s')} "
            f"| {f('surface_s')} | {f('pipes_s')} | {r.get('coupled_steps', '')} "
            f"| {r.get('coupled_linear', '')} / {r.get('surface_linear', '')} "
            f"| {r.get('coupled_cg', '')} / {r.get('surface_cg', '')} |")
    table = "\n".join(lines) + "\n"
    print(table)
    open(os.path.join(a.work, "bench.md"), "w").write(table)


if __name__ == "__main__":
    main()

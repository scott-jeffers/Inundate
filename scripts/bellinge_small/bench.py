#!/usr/bin/env python3
"""Time EPA SWMM 5.2.4 and Inundate on small Bellinge decks and compare their node depths.

usage: bench.py INUNDATE_BIN WORK DECK.inp [DECK.inp ...] [--repeat N]

Each deck is copied into WORK and run there. EPA SWMM 5.2.4 runs through swmm-toolkit
(`swmm_run`, read, route, report and binary output); Inundate runs `run DECK --out CSV`. Each
engine's wall time is the best of N runs (default 3), one engine after the other: time on an
otherwise idle machine. Depths are compared at EPA SWMM's report times (60 s): for each node,
the peak depth and the RMS difference; printed are the median, 99th percentile and maximum over
nodes. EPA SWMM is a second opinion, not the truth.
"""
import csv
import os
import shutil
import subprocess
import sys
import time

import numpy as np
from swmm.toolkit import output, shared_enum, solver


def best_of(n, fn):
    best = float("inf")
    for _ in range(n):
        t = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t)
    return best


def swmm_depths(out_path):
    h = output.init()
    output.open(h, out_path)
    n = output.get_times(h, shared_enum.Time.NUM_PERIODS)
    step = output.get_times(h, shared_enum.Time.REPORT_STEP)
    depths = {}
    for i in range(output.get_proj_size(h)[1]):
        name = output.get_elem_name(h, shared_enum.ElementType.NODE, i)
        depths[name] = np.array(
            output.get_node_series(h, i, shared_enum.NodeAttribute.INVERT_DEPTH, 0, n - 1))
    output.close(h)
    return step, depths


def inundate_depths(csv_path):
    series = {}
    with open(csv_path) as f:
        for row in csv.DictReader(f):
            if row["element_type"] == "node" and row["h"]:
                series.setdefault(row["element_id"], {})[float(row["t"])] = float(row["h"])
    return series


def main():
    args = sys.argv[1:]
    repeat = 3
    if "--repeat" in args:
        i = args.index("--repeat")
        repeat = int(args[i + 1])
        del args[i:i + 2]
    binary, work, decks = os.path.abspath(args[0]), args[1], args[2:]
    os.makedirs(work, exist_ok=True)
    for deck in decks:
        name = os.path.splitext(os.path.basename(deck))[0]
        inp = os.path.join(work, name + ".inp")
        shutil.copy(deck, inp)
        rpt, out = os.path.join(work, name + ".rpt"), os.path.join(work, name + ".out")
        csv_path = os.path.join(work, name + "_ind.csv")
        t_swmm = best_of(repeat, lambda: solver.swmm_run(inp, rpt, out))
        log = []

        def run_inundate():
            p = subprocess.run([binary, "run", inp, "--out", csv_path],
                               capture_output=True, text=True, check=True)
            log[:] = [p.stderr]

        t_ind = best_of(repeat, run_inundate)
        steps = next((l.split(" in ")[1].split(" steps")[0] for l in log[0].splitlines()
                      if " steps (" in l), "?")
        step, swmm = swmm_depths(out)
        ind = inundate_depths(csv_path)
        peaks, rms = [], []
        for node, s in swmm.items():
            if node not in ind:
                continue
            times = [step * (k + 1) for k in range(len(s))]
            mine = np.array([ind[node].get(t, np.nan) for t in times])
            ok = ~np.isnan(mine)
            if not ok.any():
                continue
            peaks.append(abs(mine[ok].max() - s[ok].max()))
            rms.append(float(np.sqrt(np.mean((mine[ok] - s[ok]) ** 2))))
        peaks, rms = np.array(peaks), np.array(rms)
        print(f"{name}: EPA SWMM {t_swmm:.3f} s, Inundate {t_ind:.3f} s ({t_ind / t_swmm:.1f}x, "
              f"{steps} steps); {len(peaks)} nodes: |peak diff| median {np.median(peaks):.4f} m, "
              f"p99 {np.percentile(peaks, 99):.4f}, max {peaks.max():.4f}; RMS diff median "
              f"{np.median(rms):.4f} m, p99 {np.percentile(rms, 99):.4f}, max {rms.max():.4f}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Run an EPA SWMM 5 .inp file through EPA SWMM 5.2.4 and write reference values for
Inundate's .inp tests and parity runs.

Needs swmm-toolkit 0.17.0 (EPA SWMM 5.2.4): ``pip install swmm-toolkit==0.17.0``.

Modes:

``latflow OUT.csv [--every S] [--stride N] [--nodes A,B]``
    Each node's external (lateral) inflow at the start of every routing step (or of those
    that start on a multiple of ``S`` seconds), in the file's
    flow units: ``t,node,Q`` with ``t`` in seconds after the simulation start. EPA SWMM
    evaluates external inflows at the start of each routing step (``routing.c``,
    ``routing_execute``), so these are the values its inflow time series give at ``t``.
    ``--stride N`` keeps every Nth routing step only (EPA SWMM's first step is shorter, so
    later steps need not start on round times), and ``--nodes`` only the nodes named.

``report OUT.csv``
    EPA SWMM's own report-time results in Inundate's results contract
    (``t,element_id,element_type,h,Q``): node depth and link flow in the file's units. EPA
    SWMM saves only the elements its ``[REPORT]`` section names, so the deck needs
    ``NODES ALL`` and ``LINKS ALL`` there.

``storage OUT.csv [--every S]``
    Each storage unit's depth and stored volume at the end of every routing step (or of the
    first step to end at or after each multiple of ``S`` seconds; EPA SWMM's first step is
    shorter), in the file's units: ``t,node,depth,volume``.
    EPA SWMM computes the volume from the depth with its own storage geometry (``node.c``,
    ``storage_getVolume``), so the pairs record that geometry.

``runoff OUT.csv``
    Every subcatchment's report-time results from EPA SWMM's binary output, in the file's
    units and EPA SWMM's single precision: ``t,subcatchment,rainfall,evap,infil,runoff``
    (rainfall and infiltration per hour, evaporation per day, runoff in flow units, including
    LID drain flow). Then one line per runoff continuity total from the report file, in
    ``# name value`` form (acre-feet or hectare-metres, as EPA SWMM prints them).
    With ``--snow``, a ``snow_depth`` column (in or mm) after ``runoff``.
    With ``--gw``, three more columns ``gw_flow,gw_elev,soil_moist`` (groundwater flow to the
    node, water table elevation and upper zone moisture) and the groundwater continuity
    totals as ``# gw name value``.
"""

import argparse
import csv
import os
import sys
import tempfile

from swmm.toolkit import output, shared_enum, solver


def latflow(inp, out, every, stride=1, only=None):
    with tempfile.TemporaryDirectory() as tmp:
        rpt, bout = os.path.join(tmp, "m.rpt"), os.path.join(tmp, "m.out")
        solver.swmm_open(inp, rpt, bout)
        solver.swmm_start(0)
        nodes = [
            solver.project_get_id(shared_enum.ObjectType.NODE, i)
            for i in range(solver.project_get_count(shared_enum.ObjectType.NODE))
        ]
        rows, before, k = [], 0.0, -1
        while True:
            after = solver.swmm_step()
            if after == 0.0:
                break
            k += 1
            t = round(before * 86400.0, 3)
            if (every and abs(t / every - round(t / every)) > 1e-9) or k % stride:
                before = after
                continue
            for i, n in enumerate(nodes):
                if only and n not in only:
                    continue
                q = solver.node_get_result(i, shared_enum.NodeResult.LATERAL_INFLOW)
                rows.append((t, n, repr(q)))
            before = after
        solver.swmm_end()
        solver.swmm_close()
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["t", "node", "Q"])
        w.writerows(rows)


def storage(inp, out, every):
    with tempfile.TemporaryDirectory() as tmp:
        rpt, bout = os.path.join(tmp, "m.rpt"), os.path.join(tmp, "m.out")
        solver.swmm_open(inp, rpt, bout)
        solver.swmm_start(0)
        n = solver.project_get_count(shared_enum.ObjectType.NODE)
        units = [
            (i, solver.project_get_id(shared_enum.ObjectType.NODE, i))
            for i in range(n)
            if solver.node_get_type(i) == shared_enum.NodeType.STORAGE
        ]
        rows, next_t = [], 0.0
        while True:
            after = solver.swmm_step()
            if after == 0.0:
                break
            t = round(after * 86400.0, 3)
            if every:
                if t < next_t:
                    continue
                next_t = (t // every + 1) * every
            for i, name in units:
                d = solver.node_get_result(i, shared_enum.NodeResult.DEPTH)
                v = solver.node_get_result(i, shared_enum.NodeResult.VOLUME)
                rows.append((t, name, repr(d), repr(v)))
        solver.swmm_end()
        solver.swmm_close()
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["t", "node", "depth", "volume"])
        w.writerows(rows)


def report(inp, out):
    with tempfile.TemporaryDirectory() as tmp:
        rpt, bout = os.path.join(tmp, "m.rpt"), os.path.join(tmp, "m.out")
        solver.swmm_run(inp, rpt, bout)
        h = output.init()
        output.open(h, bout)
        try:
            n_per = output.get_times(h, shared_enum.Time.NUM_PERIODS)
            step = output.get_times(h, shared_enum.Time.REPORT_STEP)
            size = output.get_proj_size(h)  # subcatchments, nodes, links, pollutants
            nn, nl = size[1], size[2]
            if nn == 0 and nl == 0:
                sys.exit("the deck saves no node or link results: add [REPORT] NODES ALL, LINKS ALL")
            node_ids = [output.get_elem_name(h, shared_enum.ElementType.NODE, i) for i in range(nn)]
            link_ids = [output.get_elem_name(h, shared_enum.ElementType.LINK, i) for i in range(nl)]
            with open(out, "w", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["t", "element_id", "element_type", "h", "Q"])
                for p in range(n_per):
                    t = (p + 1) * step
                    depth = output.get_node_attribute(h, p, shared_enum.NodeAttribute.INVERT_DEPTH)
                    flow = output.get_link_attribute(h, p, shared_enum.LinkAttribute.FLOW_RATE)
                    for i, n in enumerate(node_ids):
                        w.writerow([t, n, "node", repr(depth[i]), ""])
                    for i, n in enumerate(link_ids):
                        w.writerow([t, n, "link", "", repr(flow[i])])
        finally:
            output.close(h)


def continuity(text, title):
    if title not in text:
        return
    block = text.split(title, 1)[1].split("Continuity Error", 1)[0]
    for line in block.splitlines()[2:]:
        if "...." in line:
            yield line.split("..")[0].strip(), line.split()[-2]


def runoff(inp, out, gw=False, snow=False):
    with tempfile.TemporaryDirectory() as tmp:
        rpt, bout = os.path.join(tmp, "m.rpt"), os.path.join(tmp, "m.out")
        solver.swmm_run(inp, rpt, bout)
        h = output.init()
        output.open(h, bout)
        try:
            n_per = output.get_times(h, shared_enum.Time.NUM_PERIODS)
            step = output.get_times(h, shared_enum.Time.REPORT_STEP)
            ns = output.get_proj_size(h)[0]
            if ns == 0:
                sys.exit("the deck saves no subcatchment results: add [REPORT] SUBCATCHMENTS ALL")
            ids = [output.get_elem_name(h, shared_enum.ElementType.SUBCATCH, i) for i in range(ns)]
            A = shared_enum.SubcatchAttribute
            with open(out, "w", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                attrs = [A.RAINFALL, A.EVAP_LOSS, A.INFIL_LOSS, A.RUNOFF_RATE]
                head = ["t", "subcatchment", "rainfall", "evap", "infil", "runoff"]
                if snow:
                    attrs += [A.SNOW_DEPTH]
                    head += ["snow_depth"]
                if gw:
                    attrs += [A.GW_OUTFLOW_RATE, A.GW_TABLE_ELEV, A.SOIL_MOISTURE]
                    head += ["gw_flow", "gw_elev", "soil_moist"]
                w.writerow(head)
                for p in range(n_per):
                    t = (p + 1) * step
                    cols = [output.get_subcatch_attribute(h, p, a) for a in attrs]
                    for i, n in enumerate(ids):
                        w.writerow([t, n] + [repr(c[i]) for c in cols])
                # Runoff continuity totals as the report file prints them.
                with open(rpt) as r:
                    text = r.read()
                for name, v in continuity(text, "Runoff Quantity Continuity"):
                    f.write(f"# {name},{v}\n")
                if gw:
                    for name, v in continuity(text, "Groundwater Continuity"):
                        f.write(f"# gw {name},{v}\n")
        finally:
            output.close(h)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("mode", choices=["latflow", "report", "storage", "runoff"])
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--snow", action="store_true", help="runoff: add a snow depth column")
    ap.add_argument("--gw", action="store_true", help="runoff: add groundwater columns and totals")
    ap.add_argument("--stride", type=int, default=1, help="latflow: keep every Nth routing step")
    ap.add_argument("--nodes", default="", help="latflow: only these nodes (comma separated)")
    ap.add_argument("--every", type=float, default=0.0, help="latflow, storage: keep steps starting on multiples of this many seconds")
    a = ap.parse_args()
    if solver.swmm_version_info() != "5.2.4":
        sys.exit(f"expected EPA SWMM 5.2.4, found {solver.swmm_version_info()}")
    if a.mode == "latflow":
        only = set(a.nodes.split(",")) if a.nodes else None
        latflow(os.path.abspath(a.inp), a.out, a.every, a.stride, only)
    elif a.mode == "storage":
        storage(os.path.abspath(a.inp), a.out, a.every)
    elif a.mode == "runoff":
        runoff(os.path.abspath(a.inp), a.out, a.gw, a.snow)
    else:
        report(os.path.abspath(a.inp), a.out)


if __name__ == "__main__":
    main()

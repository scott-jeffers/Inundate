"""Benchmark1D2D A1P-001 (Darcy-Weisbach single pipe) and A1P-010 (two-loop Hazen-Williams
network) as Inundate networks, and their results in the benchmark's contract.

    python3 scripts/a1p_inputs.py make BENCH OUT_DIR
    python3 scripts/a1p_inputs.py post CASE NETWORK.json RUN.csv OUT.csv

`make` writes A1P-001.json and A1P-010.json from the cases' inputs (spec 3.3, force mains):

- A1P-001: a 100 m reservoir (a fixed-head outfall) feeding a horizontal 1,000 m pipe of
  0.3 m with 0.15 mm wall roughness, Darcy-Weisbach with the case's viscosity, drawn off at
  the far end. The pipe is ten 100 m pipes, so heads are reported along it, as the case's
  EPANET file does. The pipe lies at z = 0.
- A1P-010: the network as given, each junction's invert at its elevation, the reservoir a
  fixed-head outfall, Hazen-Williams C on every pipe.

Demands are negative inflows, ramped in after the pipes have filled from empty. Both run long enough to be steady. Manning's n (0.011) applies
only while a pipe is not yet full.

`post` writes the final report time as the benchmark's results: `h` is the piezometric head
(depth plus invert), as the contract asks of pressurized networks; A1P-001's rows carry `x`
along the pipe.
"""

import csv
import json
import sys
from pathlib import Path

N_PART = 0.011  # Manning's n while a pipe fills; the full pipe takes its own law.


def demand(node, q):
    """A withdrawal, started once the pipes have filled from the reservoir (from empty)."""
    return {"node": node, "series": [[0.0, 0.0], [FILL_S, 0.0], [2.0 * FILL_S, -q]]}


FILL_S = 1800.0


def a1p001(bench):
    p = json.loads((bench / "test_catalog/track_a/1d_pressurized/A1P-001_darcy_weisbach_single_pipe/inputs/params.json").read_text())
    pipe, fluid, bnd = p["pipe"], p["fluid"], p["boundaries"]
    n = 10
    dl = pipe["L_m"] / n
    junctions = [{"id": f"N{i}", "invert": 0.0, "max_depth": 300.0} for i in range(1, n + 1)]
    conduits = []
    for i in range(n):
        conduits.append({
            "id": f"P{i + 1}", "from": "R" if i == 0 else f"N{i}", "to": f"N{i + 1}",
            "length": dl, "D": pipe["D_m"], "n": N_PART,
            "friction": {"darcy_weisbach": {"roughness": pipe["roughness_m"],
                                            "viscosity": fluid["kinematic_viscosity_m2s"]}},
        })
    # The reservoir is the pipe's upstream end; Inundate's fixed heads are outfalls.
    conduits[0]["from"], conduits[0]["to"] = "N1", "R"
    return {
        "units": "SI",
        "junctions": junctions,
        "outfalls": [{"id": "R", "invert": 0.0, "type": "FIXED", "stage": bnd["upstream"]["head_m"]}],
        "conduits": conduits,
        "inflows": [demand(f"N{n}", bnd["downstream"]["flow_m3s"])],
        "duration_s": 14400.0,
        "report_step_s": 600.0,
    }


def a1p010(bench):
    net = json.loads((bench / "test_catalog/track_a/1d_pressurized/A1P-010_todini_multiloop/inputs/network.json").read_text())
    assert net["headloss"] == "hazen-williams"
    (res,) = net["reservoirs"]
    elev = {j["id"]: j["elevation"] for j in net["junctions"]}
    low = min(elev.values())
    conduits = []
    for p in net["pipes"]:
        a, b = p["from"], p["to"]
        if a == res["id"]:  # the outfall at the downstream end, as Inundate's fixed heads are
            a, b = b, a
        conduits.append({"id": p["id"], "from": a, "to": b, "length": p["L"], "D": p["D"], "n": N_PART,
                         "friction": {"hazen_williams": {"C": p["C"]}}})
    return {
        "units": "SI",
        "junctions": [{"id": j, "invert": z, "max_depth": 300.0} for j, z in elev.items()],
        "outfalls": [{"id": res["id"], "invert": low, "type": "FIXED", "stage": res["head"]}],
        "conduits": conduits,
        "inflows": [demand(j["id"], j["demand_m3s"]) for j in net["junctions"] if j["demand_m3s"]],
        "duration_s": 14400.0,
        "report_step_s": 600.0,
    }


def post(case, network, run, out):
    net = json.loads(Path(network).read_text())
    invert = {j["id"]: j["invert"] for j in net["junctions"]}
    invert.update({o["id"]: o["invert"] for o in net["outfalls"]})
    flipped = {c["id"] for c in net["conduits"] if c["to"] in {o["id"] for o in net["outfalls"]}}
    rows = list(csv.DictReader(open(run)))
    t_end = max(float(r["t"]) for r in rows)
    final = [r for r in rows if float(r["t"]) == t_end and "#seg" not in r["element_id"]]
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["t", "x", "h", "u", "Q", "element_id", "element_type"])
        for r in final:
            e = r["element_id"]
            if r["element_type"] == "node":
                head = float(r["h"]) + invert[e]
                x = 0.0 if e == "R" else 100.0 * int(e[1:]) if case == "A1P-001" else 0.0
                if case == "A1P-001" or e in invert:
                    w.writerow([1.0, x, repr(head), "", "", e, "node"])
            elif case == "A1P-010":
                q = float(r["Q"])
                # Pipes turned round to end at the reservoir report the case's direction.
                w.writerow([1.0, 0.0, "", "", repr(-q if e in flipped else q), e, "link"])


if __name__ == "__main__":
    if sys.argv[1] == "make":
        bench, out = Path(sys.argv[2]), Path(sys.argv[3])
        out.mkdir(parents=True, exist_ok=True)
        (out / "A1P-001.json").write_text(json.dumps(a1p001(bench), indent=1))
        (out / "A1P-010.json").write_text(json.dumps(a1p010(bench), indent=1))
    else:
        post(*sys.argv[2:6])

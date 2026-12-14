"""Tests of the QA/QC dashboard's readers, comparison and API. Engine runs are skipped where
the engine is not installed."""

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

from qaqc import compare, engines, inp, results, swmmout
from qaqc.workspace import Workspace, spec_for

DATA = Path(__file__).resolve().parent / "data"
HAS_SWMM = importlib.util.find_spec("swmm") is not None
HAS_OPENSWMM = importlib.util.find_spec("openswmm") is not None
INUNDATE = engines.find_inundate()


def test_inp_geometry_and_offsets():
    net = inp.parse(DATA / "tiny.inp")
    assert net.flow_units == "CMS" and net.length_unit == "m"
    assert set(net.nodes) == {"J1", "J2", "O1", "S1"}
    assert net.nodes["S1"].kind == "storage" and net.nodes["S1"].max_depth == 4.0
    assert net.nodes["J1"].x == 0 and net.nodes["S1"].y == 50
    c1, c2 = net.links["C1"], net.links["C2"]
    assert c1.vertices == [(50.0, 5.0)] and c1.geom1 == 1.0 and c1.shape == "CIRCULAR"
    # LINK_OFFSETS ELEVATION: offsets are levels; "*" is the node's invert.
    assert net.link_inverts(c1) == (10.2, 9.0)
    assert net.link_inverts(c2) == (9.0, 8.0)
    assert net.links["W1"].kind == "weir"
    assert net.start().hour == 6
    j = net.to_json()
    assert len(j["links"]) == 3 and j["polygons"][0]["id"] == "SC1"


def test_inp_depth_offsets():
    net = inp.parse(DATA / "extran1.inp")
    assert not net.offsets_are_elevations
    assert len(net.nodes) == 10 and len(net.links) == 9
    lk = net.links["1030"]
    up, dn = net.link_inverts(lk)
    assert up == net.nodes[lk.from_node].invert + float(lk.in_offset)


def _synthetic(shift=0.0, scale=1.0):
    t = np.arange(0, 3600 + 1, 60.0)
    d = np.stack([np.sin(t / 3600 * math.pi) * scale, np.full_like(t, 0.5)], axis=1)
    q = np.stack([np.sin((t - shift) / 3600 * math.pi) * 2.0], axis=1)
    return results.Results(t, ["N1", "N2"], ["L1"], {"depth": d}, {"flow": q})


def test_compare_identical_and_shifted():
    a = _synthetic()
    same = compare.compare(a, _synthetic(), "node", "depth")
    row = {r["id"]: r for r in same["rows"]}
    assert row["N1"]["max_abs_diff"] == 0 and row["N1"]["nse"] == 1.0
    assert row["N2"]["nse"] is None  # A is flat: NSE undefined
    late = compare.compare(a, _synthetic(shift=300), "link", "flow")
    r = late["rows"][0]
    assert r["d_t_peak"] == pytest.approx(300, abs=60)
    assert r["max_abs_diff"] > 0.1 and r["nse"] < 1


def test_compare_resamples_other_report_times():
    a = _synthetic()
    b = _synthetic()
    keep = np.arange(0, len(b.times), 2)  # B reports every 120 s
    b = results.Results(b.times[keep], b.node_ids, b.link_ids, {"depth": b.node["depth"][keep]}, {"flow": b.link["flow"][keep]})
    r = compare.compare(a, b, "node", "depth")["rows"][0]
    assert r["max_abs_diff"] < 2e-3  # linear interpolation of a sine at 120 s


def test_results_roundtrip_and_interpolation(tmp_path):
    a = _synthetic()
    a.save(tmp_path / "r.npz")
    b = results.Results.load(tmp_path / "r.npz")
    assert b.node_ids == a.node_ids and np.allclose(b.node["depth"], a.node["depth"], atol=1e-6)
    v = b.at("node", "depth", 90.0)
    assert v[1] == pytest.approx(0.5)
    assert np.isnan(b.at("node", "depth", 1e6)).all()
    assert b.envelope("link", "flow", "absmax")[0] == pytest.approx(2.0, abs=1e-3)


def test_inundate_csv(tmp_path):
    net = inp.parse(DATA / "tiny.inp")
    f = tmp_path / "r.csv"
    f.write_text("t,element_id,element_type,h,Q\n60,J1,node,0.5,\n60,C1,link,,1.5\n120,J1,node,0.7,\n120,C1,link,,1.8\n")
    r = results.from_inundate_csv(f, net)
    assert list(r.times) == [60, 120]
    assert r.series("node", "J1", "head").tolist() == [10.5, 10.7]
    assert r.series("link", "C1", "flow").tolist() == [1.5, 1.8]


def test_inundate_summary_and_rpt_parsing(tmp_path):
    s = engines.parse_inundate_summary(
        "inundate: 28800 s in 2880 steps (0 Courant-limited); total |mass error| 2.0e-6 m³; inflow 40000.0 m³, outflow (outfalls and flooding) 39000.0 m³"
    )
    assert s["steps"] == 2880 and s["mass_error_pct"] == pytest.approx(5e-9)
    rpt = tmp_path / "m.rpt"
    rpt.write_text("  Flow Routing Continuity        acre-feet\n  Flooding Loss ............         2.636\n  Continuity Error (%) .....         0.011\n")
    c = engines.parse_rpt_continuity(rpt)
    assert c["routing_continuity_pct"] == 0.011 and c["flooding_volume"] == 2.636


@pytest.mark.skipif(not HAS_SWMM, reason="swmm-toolkit not installed")
def test_swmmout_matches_swmm_toolkit(tmp_path):
    from swmm.toolkit import output, shared_enum, solver

    solver.swmm_run(str(DATA / "extran1.inp"), str(tmp_path / "m.rpt"), str(tmp_path / "m.out"))
    o = swmmout.read(tmp_path / "m.out")
    h = output.init()
    output.open(h, str(tmp_path / "m.out"))
    try:
        n = len(o.dates)
        for i in range(len(o.node_ids)):
            ref = np.array(output.get_node_series(h, i, shared_enum.NodeAttribute.INVERT_DEPTH, 0, n - 1))
            assert np.array_equal(ref.astype(np.float32), o.node["depth"][:, i].astype(np.float32))
        for i in range(len(o.link_ids)):
            ref = np.array(output.get_link_series(h, i, shared_enum.LinkAttribute.FLOW_RATE, 0, n - 1))
            assert np.array_equal(ref.astype(np.float32), o.link["flow"][:, i].astype(np.float32))
    finally:
        output.close(h)
    r = results.from_swmm_out(tmp_path / "m.out", inp.parse(DATA / "extran1.inp").start())
    assert r.times[0] == pytest.approx(30.0) and r.times[-1] == pytest.approx(28800.0)


@pytest.mark.skipif(not (HAS_SWMM and HAS_OPENSWMM and INUNDATE), reason="needs all three engines")
def test_all_engines_through_workspace(tmp_path):
    ws = Workspace(tmp_path / "ws")
    key = ws.add_model(DATA / "extran1.inp")
    jid = ws.submit(key, [spec_for("swmm5"), spec_for("openswmm"), spec_for("inundate", "--swmm5")])
    import time

    for _ in range(600):
        if ws.jobs[jid]["status"] == "done":
            break
        time.sleep(0.1)
    done = ws.jobs[jid]["done"]
    assert [d["status"] for d in done] == ["ok", "ok", "ok"], done
    runs = {m["engine"]: m["id"] for m in ws.runs(key)}
    a, b = ws.results(key, runs["swmm5"]), ws.results(key, runs["inundate-swmm5"])
    c = compare.compare(a, b, "node", "depth")
    assert c["summary"]["common"] == 10
    assert c["summary"]["median_nse"] > 0.9  # B-EXTRAN-001: close but not equal (STATUS.md)


@pytest.mark.skipif(not HAS_SWMM, reason="swmm-toolkit not installed")
def test_api(tmp_path):
    from fastapi.testclient import TestClient

    from qaqc.server import create_app

    ws = Workspace(tmp_path / "ws")
    c = TestClient(create_app(ws))
    assert c.get("/api/status").json()["engines"]["swmm5"]["ok"]
    key = c.post("/api/models", json={"path": str(DATA / "extran1.inp")}).json()["key"]
    assert len(c.get(f"/api/models/{key}/network").json()["nodes"]) == 10
    jid = c.post(f"/api/models/{key}/run", json={"engines": ["swmm5"]}).json()["job"]
    import time

    for _ in range(300):
        if c.get(f"/api/jobs/{jid}").json()["status"] == "done":
            break
        time.sleep(0.1)
    run = c.get(f"/api/models/{key}/runs").json()[0]
    assert run["status"] == "ok", run
    f = c.get("/api/frame", params={"model": key, "run": run["id"], "kind": "node", "var": "depth", "t": 3600}).json()
    assert len(f["ids"]) == 10 and all(v is not None for v in f["values"])
    s = c.get("/api/series", params={"model": key, "kind": "link", "id": "1030", "var": "flow", "runs": run["id"]}).json()
    assert len(s["series"][0]["values"]) == 960
    assert c.get("/").status_code == 200
    assert c.post("/api/models", json={"path": str(tmp_path / "nope.inp")}).status_code == 400


# ---- 2D surfaces ---------------------------------------------------------------------------
from qaqc import coupling, surface  # noqa: E402


def test_crs_detection(tmp_path):
    f = tmp_path / "m.inp"
    f.write_text(";; SOURCE_CRS: EPSG:25832\n[OPTIONS]\nFLOW_UNITS CMS\n[JUNCTIONS]\nJ1 1 2\n")
    assert inp.parse(f).crs == "EPSG:25832"
    f.write_text("[OPTIONS]\nFLOW_UNITS CMS\nCRS EPSG:2272\n[JUNCTIONS]\nJ1 1 2\n")
    assert inp.parse(f).crs == "EPSG:2272"
    net = inp.parse(DATA / "plane2d.inp")
    assert net.has_2d and net.crs is None and net.options_2d["OUTPUT_FILE"] == "plane2d.2d.h5"


def test_coupling_network_and_transform():
    c = coupling.parse(DATA / "tiny_coupling.json")
    assert set(c.network.nodes) == {"J0", "M1", "CAP"}
    assert (c.network.nodes["M1"].x, c.network.nodes["M1"].y) == (5.0, 2.0)
    assert c.network.nodes["J0"].x is None  # no manhole, no position
    assert c.cell_size == 2.0 and c.extent == (0.0, 0.0, 20.0, 4.0)
    t = coupling.parse(DATA / "tiny_coupling.json", origin_x=1000.0, origin_y=2000.0, metres_per_unit=0.3048)
    assert t.network.nodes["M1"].x == pytest.approx(1000 + 5 / 0.3048)
    assert t.extent[2] == pytest.approx(1000 + 20 / 0.3048)


def test_surface_from_inundate_cells(tmp_path):
    f = tmp_path / "c.csv"
    f.write_text(
        "t,element_id,element_type,x,y,h,u,v,p,z,Q,V\n"
        "0,c0,cell,1,1,0.0,0,0,0,1.0,,\n0,c1,cell,3,1,0.0,0,0,0,0.9,,\n0,J1,node,,,0.2,,,,,,\n"
        "60,c0,cell,1,1,0.1,0.3,0.4,0,1.0,,\n60,c1,cell,3,1,0.05,0,0,0,0.9,,\n"
    )
    s = surface.from_inundate_cells(f, 2.0)
    assert s.n_faces == 2 and list(s.times) == [0, 60]
    assert s.fields["speed"][1, 0] == pytest.approx(0.5)
    assert s.fields["head"][1, 1] == pytest.approx(0.95)
    assert (s.node_x[s.faces[0]].min(), s.node_x[s.faces[0]].max()) == (0.0, 2.0)
    assert s.at("depth", 30.0)[0] == pytest.approx(0.05)
    assert s.peak("depth").tolist() == pytest.approx([0.1, 0.05])
    s.save(tmp_path / "s.npz")
    assert surface.Surface.load(tmp_path / "s.npz").fields["depth"].shape == (2, 2)


@pytest.mark.skipif(not INUNDATE, reason="needs the inundate binary")
def test_inundate_coupled_run(tmp_path):
    ws = Workspace(tmp_path / "ws")
    key = ws.add_model(DATA / "tiny_coupling.json")
    assert ws.models()[key]["kind"] == "coupling"
    meta = engines.run(spec_for("inundate"), DATA / "tiny_coupling.json", tmp_path / "run", INUNDATE, ws.settings(key))
    assert meta["status"] == "ok", meta
    assert meta["surface"]["faces"] == 20 and meta["mass_error_pct"] < 1e-6
    s = surface.Surface.load(tmp_path / "run" / "surface.npz")
    assert np.nanmax(s.fields["depth"]) > 0.01
    bad = engines.run(spec_for("swmm5"), DATA / "tiny_coupling.json", tmp_path / "run2", INUNDATE)
    assert bad["status"] == "error" and "coupling" in bad["message"]


@pytest.mark.skipif(not HAS_OPENSWMM, reason="openswmm not installed")
def test_openswmm_2d_run(tmp_path):
    import shutil

    model = tmp_path / "plane2d.inp"
    shutil.copy(DATA / "plane2d.inp", model)
    meta = engines.run(spec_for("openswmm"), model, tmp_path / "run", None)
    assert meta["status"] == "ok", meta
    assert meta["surface"]["faces"] == 18
    assert not (tmp_path / "plane2d.2d.h5").exists()  # moved into the run folder
    s = surface.Surface.load(tmp_path / "run" / "surface.npz")
    assert s.times[0] >= 0 and s.times[-1] <= 1800
    assert np.nanmax(s.fields["depth"]) > 0.001  # J1 surcharges onto the plane
    fx, fy = s.centroids()
    assert 0 < fx.min() and fx.max() < 30


@pytest.mark.skipif(not INUNDATE, reason="needs the inundate binary")
def test_surface_api(tmp_path):
    import time

    from fastapi.testclient import TestClient

    from qaqc.server import create_app

    ws = Workspace(tmp_path / "ws")
    c = TestClient(create_app(ws))
    key = c.post("/api/models", json={"path": str(DATA / "tiny_coupling.json")}).json()["key"]
    net = c.get(f"/api/models/{key}/network").json()
    assert net["kind"] == "coupling" and net["surface_extent"] == [0.0, 0.0, 20.0, 4.0]
    jid = c.post(f"/api/models/{key}/run", json={"engines": ["inundate"]}).json()["job"]
    for _ in range(300):
        if c.get(f"/api/jobs/{jid}").json()["status"] == "done":
            break
        time.sleep(0.1)
    run = c.get(f"/api/models/{key}/runs").json()[0]["id"]
    body = c.get("/api/surface/mesh", params={"model": key, "run": run}).content
    nl = body.index(b"\n")
    import json as _json

    head = _json.loads(body[:nl])
    assert head["n_faces"] == 20 and (nl + 1) % 8 == 0
    assert len(body) - nl - 1 == 16 * head["n_nodes"] + 16 * head["n_faces"]
    v = np.frombuffer(c.get("/api/surface/frame", params={"model": key, "run": run, "how": "max"}).content, "<f4")
    assert len(v) == 20 and np.nanmax(v) > 0.01
    d = np.frombuffer(c.get("/api/surface/frame", params={"model": key, "run": run, "ref": run, "t": 120}).content, "<f4")
    assert np.nanmax(np.abs(d)) == 0
    s = c.get("/api/surface/series", params={"model": key, "run": run, "face": 3}).json()
    assert len(s["times"]) == len(s["values"]) == 6


def test_import_inundate_run(tmp_path):
    """Results made outside the dashboard join a model's runs: an Inundate CSV becomes a run
    of the .inp, with its summary read from the log."""
    from qaqc.workspace import Workspace

    ws = Workspace(tmp_path / "ws")
    key = ws.add_model(DATA / "tiny.inp")
    f = tmp_path / "r.csv"
    f.write_text("t,element_id,element_type,h,Q\n60,J1,node,0.5,\n60,C1,link,,1.5\n120,J1,node,0.7,\n120,C1,link,,1.8\n")
    log = tmp_path / "log.txt"
    log.write_text(
        "inundate: 28800 s in 2880 steps (0 Courant-limited); total |mass error| 2.0e-6 m³; inflow 40000.0 m³, outflow (outfalls and flooding) 39000.0 m³"
    )
    run = ws.import_run(key, "inundate", f, log=log, label="Inundate elsewhere", wall_s=12.5)
    meta = next(m for m in ws.runs(key) if m["id"] == run)
    assert meta["status"] == "ok" and meta["label"] == "Inundate elsewhere" and meta["wall_s"] == 12.5
    assert meta["steps"] == 2880
    assert ws.results(key, run).series("link", "C1", "flow").tolist() == pytest.approx([1.5, 1.8], rel=1e-6)
    with pytest.raises(ValueError):
        ws.import_run(key, "hec-ras", f)


def test_coupled_results_take_a_us_models_units(tmp_path):
    """`inundate couple` writes SI; read against a US .inp its depths become feet and its
    flows the file's flow units, while `inundate run` rows (already in the file's units) stay."""
    from qaqc import inp as inp_mod
    from qaqc.results import from_inundate_csv

    us = tmp_path / "us.inp"
    us.write_text((DATA / "tiny.inp").read_text().replace("FLOW_UNITS           CMS", "FLOW_UNITS           CFS"))
    net = inp_mod.parse(us)
    coupled = tmp_path / "c.csv"
    coupled.write_text("t,element_id,element_type,x,y,h,u,v,p,z,Q,V\n60,J1,node,0,0,0.3048,,,,,,\n60,C1,link,0,0,,,,,,1.0,\n")
    r = from_inundate_csv(coupled, net)
    assert r.series("node", "J1", "depth").tolist() == pytest.approx([1.0])
    assert r.series("node", "J1", "head").tolist() == pytest.approx([11.0])
    assert r.series("link", "C1", "flow").tolist() == pytest.approx([35.31467])
    plain = tmp_path / "r.csv"
    plain.write_text("t,element_id,element_type,h,Q\n60,J1,node,0.5,\n60,C1,link,,1.5\n")
    r = from_inundate_csv(plain, net)
    assert r.series("node", "J1", "depth").tolist() == pytest.approx([0.5])
    assert r.series("link", "C1", "flow").tolist() == pytest.approx([1.5])

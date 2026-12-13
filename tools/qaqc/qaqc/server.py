"""The dashboard's web server: a JSON API over a :class:`~qaqc.workspace.Workspace`, and the
single-page app in ``static/``. Meant to run on the engineer's own machine (it reads and
runs model files by path), so it listens on 127.0.0.1 unless told otherwise."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from fastapi import Body, FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, PlainTextResponse, Response
from fastapi.staticfiles import StaticFiles

from . import compare as cmp
from . import engines
from .workspace import Workspace, spec_for

STATIC = Path(__file__).resolve().parent / "static"


def _clean(a: np.ndarray | None) -> list | None:
    """A float array as JSON: NaN and infinities become null, six significant figures."""
    if a is None:
        return None
    return [None if not math.isfinite(v) else float(f"{v:.6g}") for v in np.asarray(a, dtype=float).tolist()]


def create_app(ws: Workspace) -> FastAPI:
    app = FastAPI(title="Inundate QA/QC dashboard")

    def _nf(fn, *a, **k):
        try:
            return fn(*a, **k)
        except KeyError as e:
            raise HTTPException(404, f"not found: {e}") from e
        except FileNotFoundError as e:
            raise HTTPException(404, str(e)) from e
        except ValueError as e:
            raise HTTPException(400, str(e)) from e

    @app.get("/api/status")
    def status():
        return {
            "workspace": str(ws.root),
            "engines": engines.availability(ws.inundate_bin),
            "presets": [{"key": p.key, "label": p.label, "kind": p.kind} for p in engines.PRESETS],
        }

    # ---- models ---------------------------------------------------------------------------
    @app.get("/api/models")
    def models():
        out = []
        for k, v in ws.models().items():
            out.append({"key": k, **v, "exists": Path(v["path"]).is_file(), "n_runs": len(ws.runs(k))})
        return sorted(out, key=lambda m: m["name"].lower())

    @app.post("/api/models")
    def add_model(body: dict = Body(...)):
        key = _nf(ws.add_model, body.get("path", ""), body.get("name"))
        return {"key": key}

    @app.post("/api/models/upload")
    async def upload_model(request: Request, name: str):
        data = await request.body()
        if not data:
            raise HTTPException(400, "empty file")
        return {"key": _nf(ws.upload_model, name, data)}

    @app.patch("/api/models/{key}")
    def patch_model(key: str, body: dict = Body(...)):
        return _nf(ws.update_model, key, **body)

    @app.delete("/api/models/{key}")
    def delete_model(key: str, runs: bool = False):
        ws.remove_model(key, runs)
        return {"ok": True}

    @app.get("/api/models/{key}/network")
    def network(key: str):
        return _nf(ws.model_json, key)

    @app.get("/api/models/{key}/inp", response_class=PlainTextResponse)
    def inp_text(key: str):
        return _nf(ws.model_path, key).read_text(errors="replace")

    # ---- runs -----------------------------------------------------------------------------
    @app.get("/api/models/{key}/runs")
    def runs(key: str):
        return ws.runs(key)

    @app.post("/api/models/{key}/run")
    def start_run(key: str, body: dict = Body(...)):
        names = body.get("engines") or []
        extra = body.get("inundate_args", "") or ""
        try:
            specs = [spec_for(n, extra if n == "inundate" else "") for n in names]
        except KeyError as e:
            raise HTTPException(400, f"unknown engine {e}") from e
        if not specs:
            raise HTTPException(400, "pick at least one engine")
        return {"job": _nf(ws.submit, key, specs)}

    @app.get("/api/jobs/{jid}")
    def job(jid: str):
        return _nf(ws.job, jid)

    @app.get("/api/runs/{key}/{run}/log", response_class=PlainTextResponse)
    def run_log(key: str, run: str):
        d = _nf(ws.run_dir, key, run)
        parts = []
        for name in ("log.txt", "model.rpt"):
            f = d / name
            if f.is_file():
                parts.append(f"===== {name} =====\n" + f.read_text(errors="replace"))
        return "\n\n".join(parts) or "(no log)"

    @app.delete("/api/runs/{key}/{run}")
    def delete_run(key: str, run: str):
        _nf(ws.delete_run, key, run)
        return {"ok": True}

    # ---- results --------------------------------------------------------------------------
    @app.get("/api/series")
    def series(model: str, kind: str, id: str, var: str, runs: str):
        out = []
        for run in [r for r in runs.split(",") if r]:
            res = _nf(ws.results, model, run)
            v = res.series(kind, id, var)
            out.append({"run": run, "times": _clean(res.times) if v is not None else None, "values": _clean(v)})
        return {"series": out}

    @app.get("/api/frame")
    def frame(model: str, run: str, kind: str, var: str, t: float | None = None, ref: str | None = None, how: str = "value"):
        """Every element's value of ``var``: at time ``t`` (``how=value``) or its peak over
        the run (``how=max`` / ``absmax``). With ``ref``, the difference run - ref."""
        res = _nf(ws.results, model, run)

        def pick(r):
            if how == "value":
                return r.at(kind, var, t if t is not None else float(r.times[-1]))
            return r.envelope(kind, var, how)

        v = pick(res)
        if v is None:
            return {"ids": [], "values": []}
        if ref:
            rr = _nf(ws.results, model, ref)
            w = pick(rr)
            if w is None:
                return {"ids": [], "values": []}
            ri = rr.index(kind)
            ids = [e for e in res.ids(kind) if e in ri]
            ia = res.index(kind)
            vals = np.array([v[ia[e]] - w[ri[e]] for e in ids])
            return {"ids": ids, "values": _clean(vals)}
        return {"ids": res.ids(kind), "values": _clean(v)}

    @app.get("/api/compare")
    def compare(model: str, a: str, b: str, kind: str, var: str):
        ra = _nf(ws.results, model, a)
        rb = _nf(ws.results, model, b)
        return cmp.compare(ra, rb, kind, var)

    # ---- 2D surface -----------------------------------------------------------------------
    @app.get("/api/surface/mesh")
    def surface_mesh(model: str, run: str):
        """The mesh as little-endian binary: a JSON header line, then node x and y (float64)
        and face vertex indices (int32, 4 per face, -1 for a triangle's fourth)."""
        s = _nf(ws.surface, model, run)
        import json as _json

        head = _json.dumps(
            {"n_nodes": len(s.node_x), "n_faces": s.n_faces, "fields": sorted(s.fields), "times": s.times.tolist()}
        ).encode()
        body = (
            np.ascontiguousarray(s.node_x, dtype="<f8").tobytes()
            + np.ascontiguousarray(s.node_y, dtype="<f8").tobytes()
            + np.ascontiguousarray(s.faces, dtype="<i4").tobytes()
        )
        pad = (-(len(head) + 1)) % 8  # keep the arrays 8-byte aligned
        return Response(content=head + b" " * pad + b"\n" + body, media_type="application/octet-stream")

    @app.get("/api/surface/frame")
    def surface_frame(model: str, run: str, field: str = "depth", t: float | None = None, how: str = "value", ref: str | None = None):
        """Every face's value as little-endian float32 (NaN for none); with ``ref``, run - ref
        (the two runs must share the mesh)."""
        s = _nf(ws.surface, model, run)

        def pick(x):
            return x.peak(field) if how != "value" else x.at(field, t if t is not None else float(x.times[-1]))

        v = pick(s)
        if v is None:
            raise HTTPException(404, f"no field {field}")
        if ref:
            r = _nf(ws.surface, model, ref)
            if r.n_faces != s.n_faces:
                raise HTTPException(400, "the two runs' surfaces have different meshes")
            w = pick(r)
            if w is None:
                raise HTTPException(404, f"no field {field} in the reference run")
            v = v - w
        return Response(content=np.ascontiguousarray(v, dtype="<f4").tobytes(), media_type="application/octet-stream")

    @app.get("/api/surface/series")
    def surface_series(model: str, run: str, face: int, field: str = "depth"):
        s = _nf(ws.surface, model, run)
        a = s.fields.get(field)
        if a is None or not 0 <= face < s.n_faces:
            raise HTTPException(404, "no such face or field")
        return {"times": _clean(s.times), "values": _clean(a[:, face])}

    @app.get("/")
    def index():
        return FileResponse(STATIC / "index.html")

    app.mount("/static", StaticFiles(directory=STATIC), name="static")
    return app

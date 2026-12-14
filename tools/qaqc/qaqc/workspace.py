"""The dashboard's working folder: the registered models, their runs, and the run queue.

Layout::

    WORKSPACE/models.json             registered models: key -> {path, name, epsg}
    WORKSPACE/uploads/                .inp files uploaded through the browser
    WORKSPACE/runs/<model>/<run>/     meta.json, results.npz, log.txt, model.rpt
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import threading
import time
import uuid
from collections import OrderedDict
from pathlib import Path

from . import coupling, engines
from .inp import Network, parse
from .results import Results
from .surface import Surface


def _slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s).strip("_-")[:40] or "model"


class Workspace:
    def __init__(self, root: str | Path, inundate_bin: str | None = None):
        self.root = Path(root).expanduser().resolve()
        (self.root / "runs").mkdir(parents=True, exist_ok=True)
        (self.root / "uploads").mkdir(exist_ok=True)
        self.inundate_bin = engines.find_inundate(inundate_bin)
        self._lock = threading.Lock()
        self._cache: OrderedDict[Path, Results] = OrderedDict()
        self._nets: dict[str, tuple[float, Network]] = {}
        self.jobs: dict[str, dict] = {}
        self._queue: list[str] = []
        self._worker: threading.Thread | None = None

    # ---- models ---------------------------------------------------------------------------
    @property
    def _models_file(self) -> Path:
        return self.root / "models.json"

    def models(self) -> dict[str, dict]:
        if not self._models_file.is_file():
            return {}
        return json.loads(self._models_file.read_text())

    def _save_models(self, m: dict) -> None:
        self._models_file.write_text(json.dumps(m, indent=1))

    def add_model(self, path: str | Path, name: str | None = None) -> str:
        p = Path(path).expanduser().resolve()
        if not p.is_file() or p.suffix.lower() not in (".inp", ".json"):
            raise ValueError(f"not an .inp or coupling .json file: {p}")
        # Fail now if it cannot be read.
        net = coupling.parse(p).network if coupling.is_coupling(p) else parse(p)
        key = f"{_slug(p.stem)}-{hashlib.sha1(str(p).encode()).hexdigest()[:6]}"
        with self._lock:
            m = self.models()
            entry = m.get(key, {})
            entry.update(path=str(p), name=name or entry.get("name") or p.stem)
            entry["kind"] = "coupling" if coupling.is_coupling(p) else "inp"
            if "epsg" not in entry and net.crs:
                entry["epsg"] = net.crs.split(":")[1]
            entry.setdefault("added", time.strftime("%Y-%m-%d %H:%M:%S"))
            m[key] = entry
            self._save_models(m)
        return key

    def upload_model(self, filename: str, data: bytes) -> str:
        name = _slug(Path(filename).name)
        if not name.lower().endswith(".inp"):
            name += ".inp"
        d = self.root / "uploads" / uuid.uuid4().hex[:8]
        d.mkdir(parents=True)
        p = d / name
        p.write_bytes(data)
        return self.add_model(p, Path(filename).stem)

    def update_model(self, key: str, **fields) -> dict:
        with self._lock:
            m = self.models()
            if key not in m:
                raise KeyError(key)
            m[key].update({k: v for k, v in fields.items() if k in ("name", "epsg", "origin_x", "origin_y", "metres_per_unit")})
            self._nets.pop(key, None)
            self._save_models(m)
            return m[key]

    def remove_model(self, key: str, delete_runs: bool = False) -> None:
        with self._lock:
            m = self.models()
            m.pop(key, None)
            self._save_models(m)
        if delete_runs:
            shutil.rmtree(self.root / "runs" / key, ignore_errors=True)

    def model_path(self, key: str) -> Path:
        m = self.models()
        if key not in m:
            raise KeyError(key)
        return Path(m[key]["path"])

    def settings(self, key: str) -> dict:
        """A model's map transform for coupled surfaces (see :mod:`qaqc.coupling`)."""
        m = self.models().get(key, {})
        f = lambda k, d: float(m.get(k) if m.get(k) not in (None, "") else d)  # noqa: E731
        return {"origin_x": f("origin_x", 0.0), "origin_y": f("origin_y", 0.0), "metres_per_unit": f("metres_per_unit", 1.0) or 1.0}

    def network(self, key: str) -> Network:
        return self.model_json(key, raw=True)

    def model_json(self, key: str, raw: bool = False):
        p = self.model_path(key)
        mt = p.stat().st_mtime
        hit = self._nets.get(key)
        if not (hit and hit[0] == mt):
            if coupling.is_coupling(p):
                c = coupling.parse(p, **self.settings(key))
                net, extra = c.network, {"kind": "coupling", "surface_extent": c.extent, "cell_size": c.cell_size}
            else:
                net, extra = parse(p), {"kind": "inp"}
            hit = (mt, net, extra)
            self._nets[key] = hit
        if raw:
            return hit[1]
        return {**hit[1].to_json(), **hit[2]}

    # ---- runs -----------------------------------------------------------------------------
    def run_dir(self, key: str, run: str) -> Path:
        d = (self.root / "runs" / key / run).resolve()
        if not str(d).startswith(str(self.root / "runs")) or not d.is_dir():
            raise KeyError(run)
        return d

    def runs(self, key: str) -> list[dict]:
        base = self.root / "runs" / key
        out = []
        if not base.is_dir():
            return out
        for d in sorted(base.iterdir(), reverse=True):
            mf = d / "meta.json"
            if mf.is_file():
                try:
                    meta = json.loads(mf.read_text())
                except json.JSONDecodeError:
                    continue
                meta["id"] = d.name
                out.append(meta)
        return out

    def delete_run(self, key: str, run: str) -> None:
        d = self.run_dir(key, run)
        self._cache.pop(d, None)
        self._cache.pop(d / "surface.npz", None)
        shutil.rmtree(d)

    def results(self, key: str, run: str) -> Results:
        d = self.run_dir(key, run)
        f = d / "results.npz"
        with self._lock:
            if d in self._cache:
                self._cache.move_to_end(d)
                return self._cache[d]
        r = Results.load(f)
        with self._lock:
            self._cache[d] = r
            while len(self._cache) > 12:
                self._cache.popitem(last=False)
        return r

    def surface(self, key: str, run: str) -> Surface:
        d = self.run_dir(key, run)
        ck = d / "surface.npz"
        with self._lock:
            if ck in self._cache:
                self._cache.move_to_end(ck)
                return self._cache[ck]
        if not ck.is_file():
            raise KeyError(f"{run} has no 2D surface")
        s = Surface.load(ck)
        with self._lock:
            self._cache[ck] = s
            while len(self._cache) > 12:
                self._cache.popitem(last=False)
        return s

    # ---- queue ----------------------------------------------------------------------------
    def submit(self, key: str, specs: list[engines.EngineSpec]) -> str:
        self.model_path(key)
        jid = uuid.uuid4().hex[:10]
        self.jobs[jid] = {
            "id": jid,
            "model": key,
            "engines": [s.label for s in specs],
            "specs": specs,
            "status": "queued",
            "done": [],
            "current": None,
        }
        with self._lock:
            self._queue.append(jid)
            if self._worker is None or not self._worker.is_alive():
                self._worker = threading.Thread(target=self._drain, daemon=True)
                self._worker.start()
        return jid

    def job(self, jid: str) -> dict:
        j = self.jobs[jid]
        return {k: v for k, v in j.items() if k != "specs"}

    def _drain(self) -> None:
        while True:
            with self._lock:
                if not self._queue:
                    self._worker = None
                    return
                jid = self._queue.pop(0)
            job = self.jobs[jid]
            job["status"] = "running"
            model = self.model_path(job["model"])
            for spec in job["specs"]:
                job["current"] = spec.label
                stamp = time.strftime("%Y%m%d-%H%M%S")
                run_id = f"{stamp}-{_slug(spec.key)}"
                d = self.root / "runs" / job["model"] / run_id
                n = 1
                while d.exists():
                    n += 1
                    d = self.root / "runs" / job["model"] / f"{run_id}-{n}"
                meta = engines.run(spec, model, d, self.inundate_bin, self.settings(job["model"]))
                job["done"].append({"run": d.name, "label": spec.label, "status": meta["status"], "message": meta.get("message")})
            job["current"] = None
            job["status"] = "done"


    def import_run(self, key: str, kind: str, results: str | Path, **kw) -> str:
        """Add results made outside the dashboard as a run of model ``key``
        (:func:`engines.import_run`); returns the run id."""
        model = self.model_path(key)
        run_id = f"{time.strftime('%Y%m%d-%H%M%S')}-{_slug(kind)}-imported"
        d = self.root / "runs" / key / run_id
        n = 1
        while d.exists():
            n += 1
            d = self.root / "runs" / key / f"{run_id}-{n}"
        engines.import_run(kind, model, d, Path(results), settings=self.settings(key), **kw)
        return d.name


def spec_for(key: str, extra_args: str = "") -> engines.EngineSpec:
    """A preset engine, or Inundate with extra flags (``inundate:--swmm5 --max-segment none``)."""
    import shlex

    for p in engines.PRESETS:
        if p.key == key:
            if extra_args and p.kind == "inundate":
                args = tuple(p.args) + tuple(shlex.split(extra_args))
                return engines.EngineSpec(f"inundate-{_slug(' '.join(args))}", f"Inundate {' '.join(args)}", "inundate", args)
            return p
    raise KeyError(key)

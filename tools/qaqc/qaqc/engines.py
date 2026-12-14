"""The engines the dashboard runs, each turned into a :class:`~qaqc.results.Results`.

- ``swmm5``: EPA SWMM 5.2.4 through swmm-toolkit 0.17.0.
- ``openswmm``: OpenSWMM 6 through its ``openswmm`` Python package (``openswmm.engine.run``).
- ``inundate``: the Inundate CLI, ``inundate run MODEL.inp --out results.csv``, with any extra
  flags (``--swmm5``, ``--max-segment none``, ...).

Every engine runs in its own process, with the model's folder as its working directory so
that files the ``.inp`` names by relative path are found.
"""

from __future__ import annotations

import importlib.util
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

from . import coupling
from . import inp as inp_mod
from . import surface as surf
from .results import Results, from_inundate_csv, from_swmm_out

REPO = Path(__file__).resolve().parents[3]  # the Inundate checkout this tool lives in


@dataclass
class EngineSpec:
    key: str
    label: str
    kind: str  # "swmm5" | "openswmm" | "inundate"
    args: tuple[str, ...] = ()


PRESETS = [
    EngineSpec("swmm5", "EPA SWMM 5.2.4", "swmm5"),
    EngineSpec("openswmm", "OpenSWMM 6", "openswmm"),
    EngineSpec("inundate", "Inundate", "inundate"),
    EngineSpec("inundate-swmm5", "Inundate --swmm5", "inundate", ("--swmm5",)),
]


def find_inundate(explicit: str | None = None) -> str | None:
    """The Inundate binary: ``explicit``, ``$INUNDATE_BIN``, this checkout's release or debug
    build, or ``inundate`` on the PATH."""
    exe = "inundate.exe" if os.name == "nt" else "inundate"
    for c in (explicit, os.environ.get("INUNDATE_BIN")):
        if c and Path(c).is_file():
            return str(Path(c).resolve())
    for sub in ("release", "debug"):
        p = REPO / "target" / sub / exe
        if p.is_file():
            return str(p)
    return shutil.which("inundate")


def availability(inundate_bin: str | None) -> dict[str, dict]:
    out = {
        "swmm5": {"ok": importlib.util.find_spec("swmm") is not None, "hint": "pip install swmm-toolkit==0.17.0"},
        "openswmm": {
            "ok": importlib.util.find_spec("openswmm") is not None,
            "hint": "pip install openswmm==6.0.0a4.dev3",
        },
        "inundate": {
            "ok": inundate_bin is not None,
            "path": inundate_bin,
            "hint": "cargo build --release -p inundate-cli, or start with --inundate PATH",
        },
    }
    return out


def _git_rev(path: Path) -> str | None:
    try:
        r = subprocess.run(
            ["git", "-C", str(path), "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=5
        )
        return r.stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def parse_rpt_continuity(rpt: Path) -> dict:
    """Flow-routing and runoff continuity errors (%) and the flooding volume from a SWMM report."""
    out: dict = {}
    if not rpt.is_file():
        return out
    text = rpt.read_text(errors="replace")
    for name, key in (("Flow Routing Continuity", "routing_continuity_pct"), ("Runoff Quantity Continuity", "runoff_continuity_pct")):
        m = re.search(re.escape(name) + r".*?Continuity Error \(%\)\s*\.*\s*(-?[\d.]+)", text, re.S)
        if m:
            out[key] = float(m.group(1))
    m = re.search(r"Flow Routing Continuity.*?Flooding Loss\s*\.*\s*(-?[\d.]+)", text, re.S)
    if m:
        out["flooding_volume"] = float(m.group(1))
    errs = re.findall(r"ERROR \d+:.*", text)
    if errs:
        out["errors"] = errs[:20]
    return out


def parse_inundate_summary(log: str) -> dict:
    out: dict = {}
    m = re.search(
        r"in (\d+) steps .*?total \|mass error\| ([-\d.eE+]+) m³; inflow ([-\d.eE+]+) m³, outflow \(outfalls and flooding\) ([-\d.eE+]+) m³",
        log,
    )
    if m:
        steps, err, qin, qout = int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))
        out.update(steps=steps, mass_error_m3=err, inflow_m3=qin, outflow_m3=qout)
        if qin > 0:
            out["mass_error_pct"] = 100.0 * err / qin
        return out
    # `inundate couple`: "... in N steps (...), W s wall; total |mass error| E m³; in A m³, out B m³, stored C m³ ..."
    m = re.search(r"in (\d+) steps .*?total \|mass error\| ([-\d.eE+]+) m³; in ([-\d.eE+]+) m³, out ([-\d.eE+]+) m³", log)
    if m:
        steps, err, qin, qout = int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))
        out.update(steps=steps, mass_error_m3=err, inflow_m3=qin, outflow_m3=qout)
        if qin > 0:
            out["mass_error_pct"] = 100.0 * err / qin
    return out


def _openswmm_surface(model: Path, run_dir: Path, start_wall: float, net) -> surf.Surface | None:
    """OpenSWMM writes ``<model>.2d.h5`` beside the ``.inp``; move this run's into the run
    folder and read it."""
    named = net.options_2d.get("OUTPUT_FILE")
    cands = [model.parent / named.strip('"')] if named else []
    cands.append(model.with_suffix(".2d.h5"))
    cands += sorted(model.parent.glob("*.h5"), key=lambda q: -q.stat().st_mtime)
    fresh = [c for c in cands if c.is_file() and c.stat().st_mtime >= start_wall - 1]
    if not fresh:
        return None
    h5 = fresh[0]
    dest = run_dir / "model.2d.h5"
    shutil.move(str(h5), dest)
    return surf.from_openswmm_h5(dest, net.start())


def run(
    spec: EngineSpec,
    model: Path,
    run_dir: Path,
    inundate_bin: str | None,
    settings: dict | None = None,
    timeout: float | None = None,
) -> dict:
    """Run ``spec`` on ``model``; write ``results.npz`` (and ``surface.npz`` for a 2D run),
    ``log.txt`` and ``meta.json`` into ``run_dir`` and return the metadata."""
    run_dir.mkdir(parents=True, exist_ok=True)
    settings = settings or {}
    coupled = coupling.is_coupling(model)
    cpl = coupling.parse(model, **settings) if coupled else None
    net = cpl.network if cpl else inp_mod.parse(model)
    sfc = None
    meta: dict = {
        "engine": spec.key,
        "label": spec.label,
        "kind": spec.kind,
        "args": list(spec.args),
        "model": str(model),
        "started": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": "running",
    }
    (run_dir / "meta.json").write_text(json.dumps(meta, indent=1))
    t0 = time.perf_counter()
    wall0 = time.time()
    log = ""
    try:
        if coupled and spec.kind != "inundate":
            raise RuntimeError(f"{spec.label} runs EPA SWMM .inp models; this is an Inundate coupling file")
        if spec.kind in ("swmm5", "openswmm"):
            rpt, out = run_dir / "model.rpt", run_dir / "model.out"
            cmd = [sys.executable, "-m", "qaqc._worker", spec.kind, str(model), str(rpt), str(out)]
            env = dict(os.environ)
            env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1]) + os.pathsep + env.get("PYTHONPATH", "")
            p = subprocess.run(cmd, cwd=model.parent, capture_output=True, text=True, timeout=timeout, env=env)
            log = p.stdout + p.stderr
            meta["wall_s"] = time.perf_counter() - t0
            m = re.search(r"version: (.*)", log)
            meta["version"] = m.group(1).strip() if m else None
            meta.update(parse_rpt_continuity(rpt))
            if p.returncode != 0 or not out.is_file() or out.stat().st_size < 64:
                raise RuntimeError(f"{spec.label} failed (exit {p.returncode}); see the log and report")
            res = from_swmm_out(out, net.start())
            out.unlink()  # results.npz keeps what the dashboard needs
            if spec.kind == "openswmm":
                sfc = _openswmm_surface(model, run_dir, wall0, net)
        else:
            if not inundate_bin:
                raise RuntimeError("Inundate binary not found: build it with cargo build --release -p inundate-cli")
            csv_path = run_dir / "results.csv"
            cmd = [inundate_bin, "couple" if coupled else "run", str(model), *spec.args, "--out", str(csv_path)]
            meta["command"] = " ".join(shlex.quote(c) for c in cmd)
            p = subprocess.run(cmd, cwd=model.parent, capture_output=True, text=True, timeout=timeout)
            log = p.stdout + p.stderr
            meta["wall_s"] = time.perf_counter() - t0
            rev = _git_rev(Path(inundate_bin).parent)
            meta["version"] = f"Inundate {rev}" if rev else "Inundate"
            meta.update(parse_inundate_summary(log))
            if p.returncode != 0 or not csv_path.is_file():
                raise RuntimeError(f"Inundate failed (exit {p.returncode}); see the log")
            res = from_inundate_csv(csv_path, net)
            if cpl:
                sfc = surf.from_inundate_cells(csv_path, cpl.cell_size)
                if sfc is not None:
                    sfc = surf.transform(sfc, **settings)
            csv_path.unlink()
        res.save(run_dir / "results.npz")
        if sfc is not None:
            sfc.save(run_dir / "surface.npz")
            meta["surface"] = {"faces": sfc.n_faces, "fields": sorted(sfc.fields), "n_times": len(sfc.times)}
        meta.update(
            status="ok",
            n_times=len(res.times),
            t_start=float(res.times[0]) if len(res.times) else None,
            t_end=float(res.times[-1]) if len(res.times) else None,
            node_vars=sorted(res.node),
            link_vars=sorted(res.link),
        )
    except subprocess.TimeoutExpired:
        meta.update(status="error", message=f"timed out after {timeout} s", wall_s=time.perf_counter() - t0)
    except Exception as e:  # noqa: BLE001 - every failure is reported in the run's metadata
        why = meta.get("errors", [])[:1] or [ln.strip() for ln in log.strip().splitlines()[-1:] if ln.strip()]
        meta.update(status="error", message=str(e) + (f": {why[0]}" if why else ""))
        meta.setdefault("wall_s", time.perf_counter() - t0)
    (run_dir / "log.txt").write_text(log)
    (run_dir / "meta.json").write_text(json.dumps(meta, indent=1))
    return meta


def import_run(
    kind: str,
    model: Path,
    run_dir: Path,
    results: Path,
    surface: Path | None = None,
    coupling_file: Path | None = None,
    log: Path | None = None,
    label: str | None = None,
    wall_s: float | None = None,
    settings: dict | None = None,
) -> dict:
    """Turn results an engine wrote elsewhere into a run of ``model``, as :func:`run` would
    have written it: ``kind`` ``swmm5`` or ``openswmm`` from a ``.out`` (and, for OpenSWMM, its
    ``.2d.h5`` as ``surface``), ``inundate`` from a results CSV (with the cells drawn when
    ``coupling_file``, the ``coupling.json`` it ran, is given). This is how a long run made on
    another machine, or an Inundate coupled run of a model converted from an OpenSWMM ``.inp``,
    joins that ``.inp``'s runs so the two can be compared node by node and link by link."""
    if kind not in ("swmm5", "openswmm", "inundate"):
        raise ValueError(f"unknown engine kind {kind}")
    run_dir.mkdir(parents=True, exist_ok=True)
    settings = settings or {}
    coupled = coupling.is_coupling(model)
    net = coupling.parse(model, **settings).network if coupled else inp_mod.parse(model)
    text = log.read_text(errors="replace") if log else ""
    meta: dict = {
        "engine": kind,
        "label": label or {"swmm5": "EPA SWMM 5.2.4", "openswmm": "OpenSWMM 6", "inundate": "Inundate"}[kind],
        "kind": kind,
        "args": [],
        "model": str(model),
        "started": time.strftime("%Y-%m-%d %H:%M:%S"),
        "imported_from": str(results),
    }
    sfc = None
    if kind == "inundate":
        meta.update(parse_inundate_summary(text))
        res = from_inundate_csv(results, net)
        if coupling_file is not None:
            cell = float(json.loads(Path(coupling_file).read_text())["surface"]["cell_size"])
            sfc = surf.from_inundate_cells(results, cell)
            if sfc is not None:
                sfc = surf.transform(sfc, **settings)
    else:
        rpt = Path(log) if log and Path(log).suffix.lower() == ".rpt" else None
        if rpt:
            meta.update(parse_rpt_continuity(rpt))
            shutil.copy(rpt, run_dir / "model.rpt")
        res = from_swmm_out(results, net.start())
        if surface is not None:
            dest = run_dir / "model.2d.h5"
            shutil.copy(surface, dest)
            sfc = surf.from_openswmm_h5(dest, net.start())
    if wall_s is not None:
        meta["wall_s"] = wall_s
    res.save(run_dir / "results.npz")
    if sfc is not None:
        sfc.save(run_dir / "surface.npz")
        meta["surface"] = {"faces": sfc.n_faces, "fields": sorted(sfc.fields), "n_times": len(sfc.times)}
    meta.update(
        status="ok",
        n_times=len(res.times),
        t_start=float(res.times[0]) if len(res.times) else None,
        t_end=float(res.times[-1]) if len(res.times) else None,
        node_vars=sorted(res.node),
        link_vars=sorted(res.link),
    )
    (run_dir / "log.txt").write_text(text)
    (run_dir / "meta.json").write_text(json.dumps(meta, indent=1))
    return meta

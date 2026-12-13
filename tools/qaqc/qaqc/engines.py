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

from . import inp as inp_mod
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


def run(spec: EngineSpec, model: Path, run_dir: Path, inundate_bin: str | None, timeout: float | None = None) -> dict:
    """Run ``spec`` on ``model``; write ``results.npz``, ``log.txt`` and ``meta.json`` into
    ``run_dir`` and return the metadata."""
    run_dir.mkdir(parents=True, exist_ok=True)
    net = inp_mod.parse(model)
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
    log = ""
    try:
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
        else:
            if not inundate_bin:
                raise RuntimeError("Inundate binary not found: build it with cargo build --release -p inundate-cli")
            csv_path = run_dir / "results.csv"
            cmd = [inundate_bin, "run", str(model), *spec.args, "--out", str(csv_path)]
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
            csv_path.unlink()
        res.save(run_dir / "results.npz")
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
        meta.update(status="error", message=str(e))
        meta.setdefault("wall_s", time.perf_counter() - t0)
    (run_dir / "log.txt").write_text(log)
    (run_dir / "meta.json").write_text(json.dumps(meta, indent=1))
    return meta

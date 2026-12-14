"""``python -m qaqc``: the QA/QC dashboard and its command-line runner.

    python -m qaqc serve [--workspace DIR] [--inundate PATH] [--port 8765] [--host 127.0.0.1] [--no-browser]
    python -m qaqc run MODEL.inp [--engines swmm5,openswmm,inundate] [--inundate-args "--swmm5"] [--workspace DIR]
    python -m qaqc compare MODEL.inp RUN_A RUN_B [--kind node --var depth] [--workspace DIR]
    python -m qaqc import MODEL.inp --engine openswmm|swmm5|inundate --results FILE
        [--surface MODEL.2d.h5] [--coupling coupling.json] [--log FILE] [--label TEXT] [--wall-s S]
"""

from __future__ import annotations

import argparse
import json
import sys
import threading
import time
import webbrowser
from pathlib import Path

DEFAULT_WS = Path.home() / "inundate-qaqc"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="qaqc", description="Run EPA SWMM 5, OpenSWMM 6 and Inundate on one model and compare them.")
    ap.add_argument("--workspace", default=str(DEFAULT_WS), help=f"working folder (default {DEFAULT_WS})")
    ap.add_argument("--inundate", help="path to the inundate binary (default: this checkout's target/release)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("serve", help="start the dashboard")
    s.add_argument("--host", default="127.0.0.1")
    s.add_argument("--port", type=int, default=8765)
    s.add_argument("--no-browser", action="store_true")
    s.add_argument("--model", action="append", default=[], help="register a model at start (repeatable)")
    r = sub.add_parser("run", help="run engines on a model without the browser")
    r.add_argument("model")
    r.add_argument("--engines", default="swmm5,openswmm,inundate")
    r.add_argument("--inundate-args", default="")
    c = sub.add_parser("compare", help="print the comparison of two runs")
    c.add_argument("model")
    c.add_argument("a")
    c.add_argument("b")
    c.add_argument("--kind", default="node", choices=["node", "link"])
    c.add_argument("--var", default="depth")
    im = sub.add_parser("import", help="add results made outside the dashboard as a run of a model")
    im.add_argument("model")
    im.add_argument("--engine", required=True, choices=["swmm5", "openswmm", "inundate"])
    im.add_argument("--results", required=True, help="a .out file (EPA SWMM, OpenSWMM) or Inundate results CSV")
    im.add_argument("--surface", help="OpenSWMM's .2d.h5")
    im.add_argument("--coupling", help="the coupling.json an Inundate coupled run used (draws its cells)")
    im.add_argument("--log", help="the engine's log, or its .rpt for EPA SWMM and OpenSWMM")
    im.add_argument("--label")
    im.add_argument("--wall-s", type=float)
    a = ap.parse_args(argv)

    from .workspace import Workspace, spec_for

    ws = Workspace(a.workspace, a.inundate)

    if a.cmd == "serve":
        import uvicorn

        from .server import create_app

        for m in a.model:
            ws.add_model(m)
        url = f"http://{a.host}:{a.port}/"
        print(f"QA/QC dashboard at {url}  (workspace {ws.root}; Ctrl+C stops it)")
        if not a.no_browser:
            threading.Timer(1.0, lambda: webbrowser.open(url)).start()
        uvicorn.run(create_app(ws), host=a.host, port=a.port, log_level="warning")
        return 0

    if a.cmd == "run":
        key = ws.add_model(a.model)
        specs = [spec_for(e.strip(), a.inundate_args if e.strip() == "inundate" else "") for e in a.engines.split(",") if e.strip()]
        jid = ws.submit(key, specs)
        while ws.jobs[jid]["status"] != "done":
            time.sleep(0.2)
        for d in ws.jobs[jid]["done"]:
            print(f"{d['label']:<24} {d['status']:<6} {d['run']}  {d.get('message') or ''}")
        print(f"model key: {key}")
        return 0 if all(d["status"] == "ok" for d in ws.jobs[jid]["done"]) else 1

    if a.cmd == "import":
        key = ws.add_model(a.model)
        run = ws.import_run(
            key,
            a.engine,
            a.results,
            surface=Path(a.surface) if a.surface else None,
            coupling_file=Path(a.coupling) if a.coupling else None,
            log=Path(a.log) if a.log else None,
            label=a.label,
            wall_s=a.wall_s,
        )
        print(f"model key: {key}\nrun: {run}")
        return 0

    if a.cmd == "compare":
        from .compare import compare

        key = ws.add_model(a.model)
        res = compare(ws.results(key, a.a), ws.results(key, a.b), a.kind, a.var)
        print(json.dumps(res["summary"], indent=1))
        rows = sorted(res["rows"], key=lambda r: -(r["max_abs_diff"] or 0))[:20]
        print(f"{'element':<16}{'peak A':>12}{'peak B':>12}{'max|B-A|':>12}{'NSE':>9}")
        for row in rows:
            nse = "" if row["nse"] is None else f"{row['nse']:.3f}"
            print(f"{row['id']:<16}{row['peak_a']:>12.4g}{row['peak_b']:>12.4g}{row['max_abs_diff']:>12.4g}{nse:>9}")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())

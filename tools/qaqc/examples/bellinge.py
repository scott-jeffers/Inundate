#!/usr/bin/env python3
"""Fetch OpenSWMM's bundled Bellinge 1D/2D example and make a 1D deck all three engines run.

usage: python bellinge.py OUT_DIR [--no-download]

The example (pinned to commit a4dda4c; Bellinge, Odense; storm of 29 June 2012, 03:00 to 09:00) comes from
HydroCouple/hydrocouple.github.io, openswmm/examples/bellinge. It is downloaded, not copied
into this repository (that repository is LGPL; the model data are the DTU Bellinge dataset,
CC BY 4.0, Pedersen et al. 2021). Written to OUT_DIR:

- ``openswmm2d/BellingeSWMM_v021_nopervious.inp`` (+ ``.2dm``, rain file): the example as
  published, a coupled 1D/2D model for OpenSWMM 6 only (FLOW_ROUTING FV, a 27,628-cell mesh,
  rain scaled by 30 in [RAINGAGES]).
- ``swmm5/bellinge_2012.inp``: the same network for EPA SWMM 5: the [2D_*] sections, OpenSWMM's
  own options and the x30 rain scaling removed, FLOW_ROUTING DYNWAVE.
- ``swmm5/runs/B2012_compat.inp``: the deck every engine routes. As in
  ``scripts/bellinge/README.md``: EPA SWMM 5.2.4 runs ``bellinge_2012.inp`` with its own
  runoff, its node lateral inflows become [INFLOWS] (``bellinge_decks.py``), then
  ``compat.py`` makes the Inundate-compatible variant and lists each change in
  ``B2012_compat_changes.txt``. The IGNORE_* options, which Inundate does not read and which
  change nothing in a deck without hydrology, are then dropped.

Add ``B2012_compat.inp`` (all engines) and the OpenSWMM 2D ``.inp`` to the dashboard.
"""

import argparse
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/HydroCouple/hydrocouple.github.io/a4dda4c427f09fa70775b1157152b89b4cc911be/openswmm/examples/bellinge/"
FILES = ["BellingeSWMM_v021_nopervious.inp", "BellingeSWMM_v021_nopervious.2dm", "rg_bellinge_2012-06-28_30.dat"]
RAIN = FILES[2]
SCRIPTS = Path(__file__).resolve().parents[3] / "scripts" / "bellinge"
SWMM5_OPTIONS = {
    "FLOW_UNITS", "INFILTRATION", "FLOW_ROUTING", "LINK_OFFSETS", "MIN_SLOPE", "ALLOW_PONDING",
    "SKIP_STEADY_STATE", "IGNORE_RAINFALL", "IGNORE_SNOWMELT", "IGNORE_GROUNDWATER", "IGNORE_RDII",
    "IGNORE_ROUTING", "IGNORE_QUALITY", "START_DATE", "START_TIME", "REPORT_START_DATE",
    "REPORT_START_TIME", "END_DATE", "END_TIME", "SWEEP_START", "SWEEP_END", "DRY_DAYS",
    "REPORT_STEP", "WET_STEP", "DRY_STEP", "ROUTING_STEP", "RULE_STEP", "INERTIAL_DAMPING",
    "NORMAL_FLOW_LIMITED", "FORCE_MAIN_EQUATION", "SURCHARGE_METHOD", "VARIABLE_STEP",
    "LENGTHENING_STEP", "MIN_SURFAREA", "MAX_TRIALS", "HEAD_TOLERANCE", "SYS_FLOW_TOL",
    "LAT_FLOW_TOL", "MINIMUM_STEP", "THREADS",
}


def swmm5_deck(src: Path, dst: Path) -> None:
    out, sec, drop = [], None, False
    for line in src.read_text(encoding="latin-1").splitlines():
        m = re.match(r"\s*\[([^\]]+)\]", line)
        if m:
            sec = m.group(1).upper()
            drop = sec.startswith("2D_")
            if not drop:
                out.append(line)
            continue
        if drop:
            continue
        s = line.strip()
        if sec == "OPTIONS" and s and not s.startswith(";"):
            key = s.split()[0].upper()
            if key not in SWMM5_OPTIONS:
                continue
            if key == "FLOW_ROUTING":
                line = "FLOW_ROUTING         DYNWAVE"
        if sec == "RAINGAGES" and s and not s.startswith(";"):
            line = re.sub(r"(MM\s+\*)\s+30\s*$", r"\1", line)  # OpenSWMM's x30 rain scale
        out.append(line)
    dst.write_text("\n".join(out) + "\n", encoding="latin-1")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--no-download", action="store_true", help="use the files already in OUT/openswmm2d")
    a = ap.parse_args()
    out = Path(a.out).resolve()
    o2d, s5, runs = out / "openswmm2d", out / "swmm5", out / "swmm5" / "runs"
    for d in (o2d, s5, runs):
        d.mkdir(parents=True, exist_ok=True)
    if not a.no_download:
        for f in FILES:
            print(f"downloading {f}")
            urllib.request.urlretrieve(BASE + f, o2d / f)
    for d in (s5, runs):
        (d / RAIN).write_bytes((o2d / RAIN).read_bytes())
    swmm5_deck(o2d / FILES[0], s5 / "bellinge_2012.inp")
    py = [sys.executable, "-I"]
    subprocess.run(
        py + [str(SCRIPTS / "bellinge_decks.py"), str(s5 / "bellinge_2012.inp"), str(s5 / RAIN), str(runs), "B2012",
              "2012-06-29 03:00", "2012-06-29 09:00"],
        check=True, cwd=s5,
    )
    compat = runs / "B2012_compat.inp"
    subprocess.run(
        py + [str(SCRIPTS / "compat.py"), str(runs / "B2012_hyd.inp"), str(compat), str(runs / "B2012_compat_changes.txt")],
        check=True,
    )
    lines = [ln for ln in compat.read_text().splitlines() if not ln.strip().upper().startswith("IGNORE_")]
    compat.write_text("\n".join(lines) + "\n")
    print(f"\nall engines:   {compat}\nOpenSWMM 2D:   {o2d / FILES[0]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

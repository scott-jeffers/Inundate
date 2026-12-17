"""The verification gate over Benchmark1D2D scorecards: every case Inundate is expected to
pass must have a scorecard that the scorer marks verified (accurate, and convergent where the
case has a convergence test). Known failures are listed with the results file that
explains them; a known failure that starts passing is reported so the list is updated.

    python3 scripts/check_scorecards.py OUT_DIR [VERSION]

GATE_SURFACE=implicit (set by scripts/score_benchmark1d2d.sh when COUPLE_FLAGS holds
--implicit-surface) selects the cases that pass on the implicit surface only.

With VERSION (the solver version the run passed to the scorer), a scorecard for another
version is an error: it is left over from an earlier run.
"""

import json
import os
import sys
from pathlib import Path

EXPECTED_PASS = [
    "A1D-001", "A1D-002", "A1D-003", "A1D-004", "A1D-005", "A1P-001", "A1P-010",
    "A2A-001", "A2A-010", "A2A-020",
    "A12-010", "A12-011", "A12-012",
    "A1F-001", "A1F-043", "A1F-040", "A1F-020", "A1F-041",
    "A2C-EA1", "A2C-EA2",
]
# Optional (slow) cases: checked when their scorecard exists.
OPTIONAL_PASS = ["A2C-EA4"]
# Cases slow on the implicit surface only: expected on the explicit one, optional on the implicit
# (A2C-EA5: 60 s explicit, 410 s implicit; docs/results/ea5-valley.md).
SLOW_ON_IMPLICIT = ["A2C-EA5"]
# Accurate on their finest grid, convergence not yet verified: the gate fails if any of their
# cards is not accurate, and notes when one becomes verified.
ACCURATE_ONLY = {
    "A1F-010": "docs/results/stage2a-wetting-front.md",
    "A1F-011": "docs/results/benchmark1d2d-audit.md",
    "A1F-042": "docs/results/benchmark1d2d-audit.md",
}
KNOWN_FAILING = {
    "B-EXTRAN-001": "docs/results/stage1b-extran.md",
    "B-RTC-001": "docs/results/rtc-parity.md",
}

# Cases that pass on one surface only (GATE_SURFACE, `explicit` by default, as `inundate
# couple`): expected to pass on that one, known failures on the other.
SURFACE = os.environ.get("GATE_SURFACE", "explicit")
ONE_SURFACE: dict[str, tuple[str, str]] = {}
for cid, (passes_on, why) in ONE_SURFACE.items():
    if SURFACE == passes_on:
        EXPECTED_PASS.append(cid)
    else:
        KNOWN_FAILING[cid] = why

for cid in SLOW_ON_IMPLICIT:
    (OPTIONAL_PASS if SURFACE == "implicit" else EXPECTED_PASS).append(cid)

version = sys.argv[2] if len(sys.argv) > 2 else None
cards = {}
accurate = {}
stale = []
for path in Path(sys.argv[1]).rglob("*.scorecard.json"):
    card = json.loads(path.read_text())
    if version is not None and (card.get("solver") or {}).get("version") != version:
        stale.append(f"{path.name}: scored for {(card.get('solver') or {}).get('version')}, not {version}")
        continue
    cid = card["test_id"].split("_")[0]
    # The finest-grid card is the one scored with --refinement; any card for the id that
    # passed counts, and any that failed is kept to report.
    j = card.get("judgement") or {}
    cards.setdefault(cid, []).append(bool(j.get("verified")))
    accurate.setdefault(cid, []).append(j.get("accurate") == "pass")

bad = [f"stale scorecard {s}" for s in stale]
for cid in EXPECTED_PASS:
    if cid not in cards:
        bad.append(f"{cid}: no scorecard")
    elif not all(cards[cid]):
        bad.append(f"{cid}: not verified")
for cid in OPTIONAL_PASS:
    if cid in cards and not all(cards[cid]):
        bad.append(f"{cid}: failed")
for cid, why in ACCURATE_ONLY.items():
    if cid not in accurate:
        bad.append(f"{cid}: no scorecard")
    elif not all(accurate[cid]):
        bad.append(f"{cid}: not accurate")
    elif all(cards[cid]):
        print(f"note: {cid} now verified; move it to EXPECTED_PASS ({why})")
for cid, why in KNOWN_FAILING.items():
    if cid in cards and all(cards[cid]):
        print(f"note: {cid} now passes; move it out of KNOWN_FAILING ({why})")
for line in bad:
    print(f"FAIL {line}")
print(f"{len(EXPECTED_PASS) - len([b for b in bad if b.split(':')[0] in EXPECTED_PASS])}"
      f"/{len(EXPECTED_PASS)} expected passes; accurate, convergence open: "
      f"{', '.join(ACCURATE_ONLY)}; known failures: {', '.join(KNOWN_FAILING)}")
sys.exit(1 if bad else 0)

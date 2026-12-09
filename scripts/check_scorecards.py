"""The verification gate over Benchmark1D2D scorecards: every case Inundate is expected to
pass must have a scorecard that the scorer marks verified (accurate, and convergent where the
case has a convergence test). Known failures are listed with the results file that
explains them; a known failure that starts passing is reported so the list is updated.

    python3 scripts/check_scorecards.py OUT_DIR [VERSION]

With VERSION (the solver version the run passed to the scorer), a scorecard for another
version is an error: it is left over from an earlier run.
"""

import json
import sys
from pathlib import Path

EXPECTED_PASS = [
    "A1D-001", "A1D-002", "A1D-003", "A1D-004", "A1D-005",
    "A2A-001", "A2A-010",
    "A12-010", "A12-011", "A12-012",
    "A1F-001", "A1F-043",
]
# Optional (slow) cases: checked when their scorecard exists.
OPTIONAL_PASS = ["A2C-EA4"]
KNOWN_FAILING = {
    "B-EXTRAN-001": "docs/results/stage1b-extran.md",
    "A1F-040": "docs/results/stage2a-1d-cases.md",
    "A1F-010": "docs/results/stage2a-1d-cases.md",
}

version = sys.argv[2] if len(sys.argv) > 2 else None
cards = {}
stale = []
for path in Path(sys.argv[1]).rglob("*.scorecard.json"):
    card = json.loads(path.read_text())
    if version is not None and (card.get("solver") or {}).get("version") != version:
        stale.append(f"{path.name}: scored for {(card.get('solver') or {}).get('version')}, not {version}")
        continue
    cid = card["test_id"].split("_")[0]
    # The finest-grid card is the one scored with --refinement; any card for the id that
    # passed counts, and any that failed is kept to report.
    cards.setdefault(cid, []).append(bool((card.get("judgement") or {}).get("verified")))

bad = [f"stale scorecard {s}" for s in stale]
for cid in EXPECTED_PASS:
    if cid not in cards:
        bad.append(f"{cid}: no scorecard")
    elif not all(cards[cid]):
        bad.append(f"{cid}: not verified")
for cid in OPTIONAL_PASS:
    if cid in cards and not all(cards[cid]):
        bad.append(f"{cid}: failed")
for cid, why in KNOWN_FAILING.items():
    if cid in cards and all(cards[cid]):
        print(f"note: {cid} now passes; move it out of KNOWN_FAILING ({why})")
for line in bad:
    print(f"FAIL {line}")
print(f"{len(EXPECTED_PASS) - len([b for b in bad if b.split(':')[0] in EXPECTED_PASS])}"
      f"/{len(EXPECTED_PASS)} expected passes; known failures: {', '.join(KNOWN_FAILING)}")
sys.exit(1 if bad else 0)

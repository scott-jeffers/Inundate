"""Tests for the gate (scripts/check_scorecards.py). Run by scripts/score_benchmark1d2d.sh.

    python3 scripts/test_check_scorecards.py
"""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

GATE = Path(__file__).with_name("check_scorecards.py")
EXPECTED = [
    "A1D-001", "A1D-002", "A1D-003", "A1D-004", "A1D-005", "A2A-001", "A2A-010",
    "A12-010", "A12-011", "A12-012", "A1F-001", "A1F-043", "A1F-040",
]


def gate(cards, version):
    with tempfile.TemporaryDirectory() as d:
        for i, (cid, ver, ok) in enumerate(cards):
            card = {"test_id": f"{cid}_case", "solver": {"version": ver},
                    "judgement": {"verified": ok}}
            Path(d, f"{i}.scorecard.json").write_text(json.dumps(card))
        args = [sys.executable, str(GATE), d] + ([version] if version else [])
        return subprocess.run(args, capture_output=True, text=True).returncode


def main():
    fresh = [(c, "new", True) for c in EXPECTED]
    assert gate(fresh, "new") == 0, "all expected cards of this run pass"
    assert gate(fresh[1:], "new") == 1, "a missing card fails"
    # Issue #19: a scorer crash leaves last run's passing card; it must not count.
    stale = [(EXPECTED[0], "old", True)] + fresh[1:]
    assert gate(stale, "new") == 1, "a stale card from another version fails"
    assert gate(fresh[:-1] + [(EXPECTED[-1], "new", False)], "new") == 1, "a failed card fails"
    print("check_scorecards tests passed")


if __name__ == "__main__":
    main()

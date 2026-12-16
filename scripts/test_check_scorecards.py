"""Tests for the gate (scripts/check_scorecards.py). Run by scripts/score_benchmark1d2d.sh.

    python3 scripts/test_check_scorecards.py
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

GATE = Path(__file__).with_name("check_scorecards.py")
EXPECTED = [
    "A1D-001", "A1D-002", "A1D-003", "A1D-004", "A1D-005", "A1P-001", "A1P-010", "A2A-001", "A2A-010", "A2A-020",
    "A12-010", "A12-011", "A12-012", "A1F-001", "A1F-043", "A1F-040", "A1F-020", "A1F-041",
    "A2C-EA1", "A2C-EA2", "A2C-EA5",
]
ACCURATE_ONLY = ["A1F-010", "A1F-011", "A1F-042"]


def gate(cards, version, surface=None):
    with tempfile.TemporaryDirectory() as d:
        for i, (cid, ver, ok, *acc) in enumerate(cards):
            accurate = acc[0] if acc else ok
            card = {"test_id": f"{cid}_case", "solver": {"version": ver},
                    "judgement": {"verified": ok, "accurate": "pass" if accurate else "fail"}}
            Path(d, f"{i}.scorecard.json").write_text(json.dumps(card))
        args = [sys.executable, str(GATE), d] + ([version] if version else [])
        env = dict(os.environ)
        env.pop("GATE_SURFACE", None)
        if surface:
            env["GATE_SURFACE"] = surface
        return subprocess.run(args, capture_output=True, text=True, env=env).returncode


def main():
    fresh = [(c, "new", True) for c in EXPECTED] + [(c, "new", False, True) for c in ACCURATE_ONLY]
    assert gate(fresh, "new") == 0, "all expected cards of this run pass"
    assert gate(fresh[1:], "new") == 1, "a missing card fails"
    # Issue #19: a scorer crash leaves last run's passing card; it must not count.
    stale = [(EXPECTED[0], "old", True)] + fresh[1:]
    assert gate(stale, "new") == 1, "a stale card from another version fails"
    n = len(EXPECTED)
    assert gate(fresh[:n - 1] + [(EXPECTED[-1], "new", False)] + fresh[n:], "new") == 1, \
        "a failed card fails"
    assert gate(fresh[:n], "new") == 1, "a missing accurate-only card fails"
    assert gate(fresh[:-1] + [(ACCURATE_ONLY[-1], "new", False, False)], "new") == 1, \
        "an inaccurate accurate-only card fails"
    assert gate(fresh, "new", "implicit") == 0, "no case is expected on one surface only"
    no_ea5 = [card for card in fresh if card[0] != "A2C-EA5"]
    assert gate(no_ea5, "new") == 1, "A2C-EA5 is expected on the explicit surface"
    assert gate(no_ea5, "new", "implicit") == 0, "A2C-EA5 is optional on the implicit surface"
    assert gate(no_ea5 + [("A2C-EA5", "new", False)], "new", "implicit") == 1, \
        "a failed optional card fails"
    print("check_scorecards tests passed")


if __name__ == "__main__":
    main()

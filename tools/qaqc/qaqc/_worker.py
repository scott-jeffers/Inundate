"""Run one SWMM-family engine in its own process: ``python -m qaqc._worker ENGINE INP RPT OUT``.

EPA SWMM 5 (swmm-toolkit) and OpenSWMM 6 each load their own native library; running each in
a separate process keeps them apart and keeps a crash in either from taking the dashboard down.
Prints one line ``version: X`` before running.
"""

import sys


def main() -> int:
    engine, inp, rpt, out = sys.argv[1:5]
    if engine == "swmm5":
        from swmm.toolkit import solver

        try:
            v = solver.swmm_version_info()
        except Exception:  # noqa: BLE001
            v = "5.x"
        print(f"version: EPA SWMM {v} (swmm-toolkit)", flush=True)
        solver.swmm_run(inp, rpt, out)
        return 0
    if engine == "openswmm":
        import openswmm
        from openswmm import engine as eng

        print(f"version: OpenSWMM {openswmm.__version__}", flush=True)
        eng.run(inp, rpt, out)
        return 0
    print(f"unknown engine {engine}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())

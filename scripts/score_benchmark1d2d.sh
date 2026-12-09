#!/usr/bin/env bash
# Runs Inundate on the Benchmark1D2D drainage cases it supports and scores each result with
# Benchmark1D2D's own scorer.
#   scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d [out_dir]
set -euo pipefail
BENCH=${1:?path to a benchmark1d2d checkout}
OUT=${2:-target/benchmark1d2d}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
cargo build --release -q -p inundate-cli
INUNDATE=$(pwd)/target/release/inundate
VERSION=$(git rev-parse --short HEAD)
cases=(
  "A1D-001 track_a/1d_drainage/A1D-001_circular_pipe_normal_depth"
  "A1D-002 track_a/1d_drainage/A1D-002_surcharged_pipe_grade_line"
  "A1D-003 track_a/1d_drainage/A1D-003_storage_power_law_outlet"
  "A1D-004 track_a/1d_drainage/A1D-004_pump_on_its_curve"
  "A1D-005 track_a/1d_drainage/A1D-005_backwater_through_manholes"
)
echo "inundate $(git rev-parse --short HEAD), benchmark1d2d $(git -C "$BENCH" rev-parse --short HEAD)"
for c in "${cases[@]}"; do
  set -- $c
  "$INUNDATE" run "$BENCH/test_catalog/$2/inputs/network.json" --out "$OUT/$1.csv"
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score "$1" --results "$OUT/$1.csv" --solver-name Inundate \
    --solver-version "$VERSION")
done

# A2A-001 (2D): four grids, scored with convergence.
cargo run --release -q -p inundate-mesh --example a2a001_thacker -- "$OUT/a2a001"
(cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
  "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
  score A2A-001 --results "$OUT/a2a001/A2A-001_dx0.0125.csv" \
  --refinement "$OUT/a2a001/A2A-001_dx0.1.csv" "$OUT/a2a001/A2A-001_dx0.05.csv" \
  "$OUT/a2a001/A2A-001_dx0.025.csv" "$OUT/a2a001/A2A-001_dx0.0125.csv" \
  --solver-name Inundate --solver-version "$VERSION")

# Coupled 1D-2D cases.
coupled=(
  "A12-010 track_a/coupled_1d2d/A12-010_manhole_surcharge_onto_street"
  "A12-011 track_a/coupled_1d2d/A12-011_flood_draining_into_pipe"
  "A12-012 track_a/coupled_1d2d/A12-012_surcharge_and_return"
)
for c in "${coupled[@]}"; do
  set -- $c
  "$INUNDATE" couple "$BENCH/test_catalog/$2/inputs/coupling.json" --out "$OUT/$1.csv"
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score "$1" --results "$OUT/$1.csv" --solver-name Inundate \
    --solver-version "$VERSION")
done

# Track B: EXTRAN Example 1 against EPA SWMM 5.2.4. Not yet within the parity gate
# (docs/results/stage1b-extran.md), so a failure here does not stop the script.
"$INUNDATE" run "$BENCH/test_catalog/track_b/tier_pr/B-EXTRAN-001_extran_parity/inputs/network.inp" \
  --out "$OUT/B-EXTRAN-001.csv"
(cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
  "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
  score B-EXTRAN-001 --results "$OUT/B-EXTRAN-001.csv" --solver-name Inundate \
  --solver-version "$VERSION") || true

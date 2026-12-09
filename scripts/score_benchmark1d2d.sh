#!/usr/bin/env bash
# Runs Inundate on the Benchmark1D2D cases it supports, scores each result with
# Benchmark1D2D's own scorer, and ends with the gate (scripts/check_scorecards.py), whose exit
# status is the script's.
#   scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d [out_dir]
# INUNDATE_FLAGS adds options to every run, e.g. INUNDATE_FLAGS=--damped-advection or "--theta 0.55".
set -euo pipefail
BENCH=${1:?path to a benchmark1d2d checkout}
OUT=${2:-target/benchmark1d2d}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
python3 scripts/test_check_scorecards.py
# A previous run's results and scorecards must not stand in for this run's: a scorer that
# fails here would otherwise leave an old passing card for the gate to read.
find "$OUT" \( -name '*.scorecard.json' -o -name '*.csv' \) -delete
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
  "$INUNDATE" run "$BENCH/test_catalog/$2/inputs/network.json" ${INUNDATE_FLAGS:-} --out "$OUT/$1.csv"
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score "$1" --results "$OUT/$1.csv" --solver-name Inundate \
    --solver-version "$VERSION") || true
done

# A2A-001 (2D): four grids, scored with convergence.
cargo run --release -q -p inundate-mesh --example a2a001_thacker -- "$OUT/a2a001" ${INUNDATE_FLAGS:-}
(cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
  "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
  score A2A-001 --results "$OUT/a2a001/A2A-001_dx0.0125.csv" \
  --refinement "$OUT/a2a001/A2A-001_dx0.1.csv" "$OUT/a2a001/A2A-001_dx0.05.csv" \
  "$OUT/a2a001/A2A-001_dx0.025.csv" "$OUT/a2a001/A2A-001_dx0.0125.csv" \
  --solver-name Inundate --solver-version "$VERSION") || true

# Coupled 1D-2D cases.
coupled=(
  "A12-010 track_a/coupled_1d2d/A12-010_manhole_surcharge_onto_street"
  "A12-011 track_a/coupled_1d2d/A12-011_flood_draining_into_pipe"
  "A12-012 track_a/coupled_1d2d/A12-012_surcharge_and_return"
)
for c in "${coupled[@]}"; do
  set -- $c
  "$INUNDATE" couple "$BENCH/test_catalog/$2/inputs/coupling.json" ${INUNDATE_FLAGS:-} --out "$OUT/$1.csv"
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score "$1" --results "$OUT/$1.csv" --solver-name Inundate \
    --solver-version "$VERSION") || true
done

# Track B: EXTRAN Example 1 against EPA SWMM 5.2.4. Not yet within the parity gate
# (docs/results/stage1b-extran.md), so a failure here does not stop the script.
"$INUNDATE" run "$BENCH/test_catalog/track_b/tier_pr/B-EXTRAN-001_extran_parity/inputs/network.inp" ${INUNDATE_FLAGS:-} \
  --out "$OUT/B-EXTRAN-001.csv"
(cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
  "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
  score B-EXTRAN-001 --results "$OUT/B-EXTRAN-001.csv" --solver-name Inundate \
  --solver-version "$VERSION") || true

# A2A-010 (MacDonald 2D): four grids from the case's own bed, outlet at the exact depth,
# scored with convergence (docs/results/stage2a-boundaries.md). The gate checks it.
mkdir -p "$OUT/a2a010"
PYTHONPATH="$BENCH" python3 scripts/a2a010_inputs.py "$OUT/a2a010"
for dx in 50.0 25.0 12.5 6.25; do
  "$INUNDATE" couple "$OUT/a2a010/A2A-010_dx$dx.json" ${INUNDATE_FLAGS:-} --out "$OUT/a2a010/A2A-010_dx$dx.csv"
done
(cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
  "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
  score A2A-010 --results "$OUT/a2a010/A2A-010_dx6.25.csv" \
  --refinement "$OUT/a2a010/A2A-010_dx50.0.csv" "$OUT/a2a010/A2A-010_dx25.0.csv" \
  "$OUT/a2a010/A2A-010_dx12.5.csv" "$OUT/a2a010/A2A-010_dx6.25.csv" \
  --solver-name Inundate --solver-version "$VERSION") || true

# 1D free-surface cases as strips one cell wide (scripts/a1f_inputs.py). A1F-010's convergence
# is not yet verified (docs/results/stage2a-wetting-front.md); the gate lists it as a known
# failure.
mkdir -p "$OUT/a1f"
PYTHONPATH="$BENCH" python3 scripts/a1f_inputs.py "$OUT/a1f"
# A1F-010 fixes the Courant number across its refinement study (`fixed_courant: 0.5` in the
# case); the wave limit of spec 4.4 does that.
for f in "$OUT"/a1f/*.json; do
  fixed=()
  case $(basename "$f") in A1F-010_*) fixed=(--wave-courant 0.5) ;; esac
  "$INUNDATE" couple "$f" "${fixed[@]}" ${INUNDATE_FLAGS:-} --out "${f%.json}.csv"
done
score_grids() {
  local id=$1; shift
  local files=()
  for dx in "$@"; do files+=("$OUT/a1f/${id}_dx$dx.csv"); done
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score "$id" --results "${files[-1]}" --refinement "${files[@]}" \
    --solver-name Inundate --solver-version "$VERSION") || true
}
score_grids A1F-001 40.0 20.0 10.0 5.0
score_grids A1F-040 0.2 0.1 0.05
score_grids A1F-043 0.2 0.1 0.05
score_grids A1F-010 10.0 5.0 2.5 1.25

# EA Test 4 (A2C-EA4): 80,000 cells for 5 hours, several minutes. Set SKIP_SLOW=1 to skip.
if [ -z "${SKIP_SLOW:-}" ]; then
  python3 scripts/ea4_inputs.py "$BENCH" "$OUT/ea4"
  "$INUNDATE" couple "$OUT/ea4/A2C-EA4.json" ${INUNDATE_FLAGS:-} --out "$OUT/ea4/A2C-EA4.csv"
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score A2C-EA4 --results "$OUT/ea4/A2C-EA4.csv" --solver-name Inundate \
    --solver-version "$VERSION") || true
fi

# The gate: every expected pass passed (known failures are listed in the script).
python3 scripts/check_scorecards.py "$OUT" "$VERSION"

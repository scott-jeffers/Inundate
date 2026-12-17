#!/usr/bin/env bash
# Runs Inundate on the Benchmark1D2D cases it supports, scores each result with
# Benchmark1D2D's own scorer, and ends with the gate (scripts/check_scorecards.py), whose exit
# status is the script's.
#   scripts/score_benchmark1d2d.sh /path/to/benchmark1d2d [out_dir]
# INUNDATE_FLAGS adds options to every run, e.g. INUNDATE_FLAGS=--damped-advection or "--theta 0.55".
# COUPLE_FLAGS adds options to the 2D and coupled runs (`inundate couple`) only, e.g.
# COUPLE_FLAGS=--implicit-surface (the explicit surface is the default since spec 4.5's change).
# JOBS sets how many cases run at once (default: the number of CPUs). Each case writes its own
# log to OUT/logs/; the logs are printed in a fixed order at the end, then the gate runs.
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
cargo build --release -q -p inundate-mesh --example a2a001_thacker
INUNDATE=$(pwd)/target/release/inundate
THACKER=$(pwd)/target/release/examples/a2a001_thacker
JOBS=${JOBS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2)}
mkdir -p "$OUT/logs"
rm -f "$OUT"/logs/*.log
VERSION=$(git rev-parse --short HEAD)
echo "inundate $VERSION, benchmark1d2d $(git -C "$BENCH" rev-parse --short HEAD), $JOBS jobs"

score() {
  (cd "$BENCH" && PYTHONPATH=runner/python:. python3 -c \
    "import sys; from benchmark1d2d.cli.main import main; sys.exit(main())" \
    score "$@" --solver-name Inundate --solver-version "$VERSION") || true
}

# Each job is a function run in the background with its output in OUT/logs/NAME.log. A solver
# that fails fails the script (as under set -e before); a scorer that fails leaves no
# passing scorecard, which the gate reports.
names=()
pids=()
launch() {
  local name=$1; shift
  while (( $(jobs -rp | wc -l) >= JOBS )); do sleep 0.1; done
  ( set -euo pipefail; "$@" ) > "$OUT/logs/$name.log" 2>&1 &
  names+=("$name")
  pids+=($!)
}

job_1d() {  # id, catalog path
  "$INUNDATE" run "$BENCH/test_catalog/$2/inputs/network.json" ${INUNDATE_FLAGS:-} --out "$OUT/$1.csv"
  score "$1" --results "$OUT/$1.csv"
}
# A1P (pressurized networks, spec 3.3): steady by time-stepping; results carry the piezometric
# head (scripts/a1p_inputs.py). A1P-010 states its physics as friction-only loop balances, which
# is the local inertial equation; full momentum adds the junctions' momentum exchange
# (docs/results/force-mains.md).
job_a1p() {  # id, extra flags
  mkdir -p "$OUT/a1p/$1"
  python3 scripts/a1p_inputs.py make "$BENCH" "$OUT/a1p/$1"
  "$INUNDATE" run "$OUT/a1p/$1/$1.json" ${2:-} ${INUNDATE_FLAGS:-} --out "$OUT/a1p/$1/run.csv"
  python3 scripts/a1p_inputs.py post "$1" "$OUT/a1p/$1/$1.json" "$OUT/a1p/$1/run.csv" "$OUT/$1.csv"
  score "$1" --results "$OUT/$1.csv"
}
job_a2a001() {  # A2A-001 (2D): four grids, scored with convergence.
  "$THACKER" "$OUT/a2a001" ${INUNDATE_FLAGS:-}
  score A2A-001 --results "$OUT/a2a001/A2A-001_dx0.0125.csv" \
    --refinement "$OUT/a2a001/A2A-001_dx0.1.csv" "$OUT/a2a001/A2A-001_dx0.05.csv" \
    "$OUT/a2a001/A2A-001_dx0.025.csv" "$OUT/a2a001/A2A-001_dx0.0125.csv"
}
job_coupled() {  # id, catalog path
  "$INUNDATE" couple "$BENCH/test_catalog/$2/inputs/coupling.json" ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/$1.csv"
  score "$1" --results "$OUT/$1.csv"
}
# Track B: EXTRAN Example 1 against EPA SWMM 5.2.4. Not yet within the parity gate
# (docs/results/stage1b-extran.md); the gate lists it as a known failure.
job_extran() {
  "$INUNDATE" run "$BENCH/test_catalog/track_b/tier_pr/B-EXTRAN-001_extran_parity/inputs/network.inp" ${INUNDATE_FLAGS:-} \
    --out "$OUT/B-EXTRAN-001.csv"
  score B-EXTRAN-001 --results "$OUT/B-EXTRAN-001.csv"
}
# Track B: B-RTC-001, two pump stations switched by control rules, against EPA SWMM 5.2.4.
# Not yet within its parity bands (docs/results/rtc-parity.md); a known failure.
job_rtc() {
  "$INUNDATE" run "$BENCH/test_catalog/track_b/tier_pr/B-RTC-001_pump_station_rules/inputs/network.inp" ${INUNDATE_FLAGS:-} \
    --out "$OUT/B-RTC-001.csv"
  score B-RTC-001 --results "$OUT/B-RTC-001.csv"
}
# A2A-010 (MacDonald 2D): four grids from the case's own bed, outlet at the exact depth,
# scored with convergence (docs/results/stage2a-boundaries.md).
job_a2a010() {
  for dx in 50.0 25.0 12.5 6.25; do
    "$INUNDATE" couple "$OUT/a2a010/A2A-010_dx$dx.json" ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/a2a010/A2A-010_dx$dx.csv"
  done
  score A2A-010 --results "$OUT/a2a010/A2A-010_dx6.25.csv" \
    --refinement "$OUT/a2a010/A2A-010_dx50.0.csv" "$OUT/a2a010/A2A-010_dx25.0.csv" \
    "$OUT/a2a010/A2A-010_dx12.5.csv" "$OUT/a2a010/A2A-010_dx6.25.csv"
}
# A2A-020 (oblique jump): four grids, the case's fixed Courant number.
job_a2a020() {
  local files=()
  for dx in 2.0 1.0 0.5 0.25; do
    "$INUNDATE" couple "$OUT/a2a020/A2A-020_dx$dx.json" --wave-courant 0.45 ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/a2a020/A2A-020_dx$dx.csv"
    files+=("$OUT/a2a020/A2A-020_dx$dx.csv")
  done
  score A2A-020 --results "${files[-1]}" --refinement "${files[@]}"
}
# 1D free-surface cases as strips one cell wide (scripts/a1f_inputs.py). The convergence of
# A1F-010, A1F-011 and A1F-042 is not yet verified (docs/results/stage2a-wetting-front.md,
# docs/results/benchmark1d2d-audit.md); the gate checks their accuracy only. The dam breaks
# fix the Courant number across their refinement studies (`fixed_courant: 0.5` in the case);
# the wave limit of spec 4.4 does that.
job_a1f() {  # id, grids coarse to fine
  local id=$1; shift
  local fixed=() files=()
  case $id in A1F-010|A1F-011) fixed=(--wave-courant 0.5) ;; A1F-020) fixed=(--wave-courant 0.45) ;; esac
  for dx in "$@"; do
    "$INUNDATE" couple "$OUT/a1f/${id}_dx$dx.json" "${fixed[@]}" ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/a1f/${id}_dx$dx.csv"
    files+=("$OUT/a1f/${id}_dx$dx.csv")
  done
  score "$id" --results "${files[-1]}" --refinement "${files[@]}"
}
# EA Test 4 (A2C-EA4): 80,000 cells for 5 hours, the slowest case by far. SKIP_SLOW=1 skips it.
job_ea4() {
  "$INUNDATE" couple "$OUT/ea4/A2C-EA4.json" ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/ea4/A2C-EA4.csv"
  score A2C-EA4 --results "$OUT/ea4/A2C-EA4.csv"
}

# EA tests 1 and 2 (A2C-EA1, A2C-EA2) on the Environment Agency's terrain, which the
# benchmark does not commit: fetch it first with the benchmark's
# `scripts/fetch_inputs.py A2C-EA1` and `A2C-EA2` (scripts/ea_inputs.py).
job_ea() {  # id
  "$INUNDATE" couple "$OUT/ea/$1.json" ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/ea/$1.csv"
  score "$1" --results "$OUT/ea/$1.csv"
}

# EA Test 5 (A2C-EA5, valley flooding; scripts/ea5_inputs.py): about a minute on the explicit
# surface, seven on the implicit one, which SKIP_SLOW skips.
job_ea5() {
  "$INUNDATE" couple "$OUT/ea/A2C-EA5.json" ${INUNDATE_FLAGS:-} ${COUPLE_FLAGS:-} --out "$OUT/ea/A2C-EA5.csv"
  score A2C-EA5 --results "$OUT/ea/A2C-EA5.csv"
}
EA5=1
case " ${COUPLE_FLAGS:-} " in *" --implicit-surface "*) [ -n "${SKIP_SLOW:-}" ] && EA5= ;; esac

# Inputs written by scripts, before any job starts.
mkdir -p "$OUT/a2a010" "$OUT/a2a020" "$OUT/a1f" "$OUT/ea"
python3 scripts/ea_inputs.py "$BENCH" "$OUT/ea"
[ -n "$EA5" ] && python3 scripts/ea5_inputs.py "$BENCH" "$OUT/ea"
PYTHONPATH="$BENCH" python3 scripts/a2a010_inputs.py "$OUT/a2a010"
python3 scripts/a2a020_inputs.py "$OUT/a2a020"
PYTHONPATH="$BENCH" python3 scripts/a1f_inputs.py "$OUT/a1f"
[ -z "${SKIP_SLOW:-}" ] && python3 scripts/ea4_inputs.py "$BENCH" "$OUT/ea4"

# Longest first, so the slowest case starts at once.
[ -z "${SKIP_SLOW:-}" ] && launch A2C-EA4 job_ea4
[ -n "$EA5" ] && launch A2C-EA5 job_ea5
launch A2C-EA2 job_ea A2C-EA2
launch A2A-001 job_a2a001
launch A2A-020 job_a2a020
launch A12-010 job_coupled A12-010 track_a/coupled_1d2d/A12-010_manhole_surcharge_onto_street
launch A1F-040 job_a1f A1F-040 0.2 0.1 0.05
launch A2C-EA1 job_ea A2C-EA1
launch A12-011 job_coupled A12-011 track_a/coupled_1d2d/A12-011_flood_draining_into_pipe
launch A2A-010 job_a2a010
launch A12-012 job_coupled A12-012 track_a/coupled_1d2d/A12-012_surcharge_and_return
launch B-EXTRAN-001 job_extran
launch B-RTC-001 job_rtc
launch A1F-010 job_a1f A1F-010 10.0 5.0 2.5 1.25
launch A1F-001 job_a1f A1F-001 40.0 20.0 10.0 5.0
launch A1F-043 job_a1f A1F-043 0.2 0.1 0.05
launch A1F-042 job_a1f A1F-042 0.2 0.1 0.05
launch A1F-041 job_a1f A1F-041 0.2 0.1 0.05
launch A1F-020 job_a1f A1F-020 2.0 1.0 0.5 0.25
launch A1F-011 job_a1f A1F-011 10.0 5.0 2.5 1.25
launch A1D-001 job_1d A1D-001 track_a/1d_drainage/A1D-001_circular_pipe_normal_depth
launch A1D-002 job_1d A1D-002 track_a/1d_drainage/A1D-002_surcharged_pipe_grade_line
launch A1D-003 job_1d A1D-003 track_a/1d_drainage/A1D-003_storage_power_law_outlet
launch A1D-004 job_1d A1D-004 track_a/1d_drainage/A1D-004_pump_on_its_curve
launch A1D-005 job_1d A1D-005 track_a/1d_drainage/A1D-005_backwater_through_manholes
launch A1P-001 job_a1p A1P-001
launch A1P-010 job_a1p A1P-010 --local-inertial

failed=()
for k in "${!pids[@]}"; do
  wait "${pids[$k]}" || failed+=("${names[$k]}")
done
for name in "${names[@]}"; do
  echo "=== ${name}"
  cat "$OUT/logs/$name.log"
done
if (( ${#failed[@]} )); then
  echo "solver failed: ${failed[*]} (logs in $OUT/logs)" >&2
  exit 1
fi

# The gate: every expected pass passed (known failures are listed in the script).
case " ${COUPLE_FLAGS:-} " in *" --implicit-surface "*) export GATE_SURFACE=implicit ;; esac
python3 scripts/check_scorecards.py "$OUT" "$VERSION"

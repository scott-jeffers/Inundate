#!/bin/bash
# One Bellinge event, end to end, as run for docs/results/bellinge-shakedown.md.
# usage: run_event.sh MODEL_DIR RUNS_DIR INUNDATE_BIN NAME "START" "END"
#   MODEL_DIR holds BellingeSWMM_v021_nopervious.inp and rg_bellinge_Jun2010_Aug2021.dat (DTU item 7).
set -e
H=$(cd "$(dirname "$0")" && pwd)
M=$1; D=$2; B=$3; N=$4; S=$5; E=$6
mkdir -p "$D"
python3 -I "$H/bellinge_decks.py" "$M/BellingeSWMM_v021_nopervious.inp" "$M/rg_bellinge_Jun2010_Aug2021.dat" "$D" "$N" "$S" "$E" > "$D/${N}_decks.log" 2>&1
python3 -I "$H/compat.py" "$D/${N}_hyd.inp" "$D/${N}_compat.inp" "$D/${N}_compat_changes.txt" > /dev/null
for v in hyd compat; do
  python3 -I -c "import sys; from swmm.toolkit import solver; solver.swmm_run(sys.argv[1], sys.argv[2], sys.argv[3])" \
    "$D/${N}_$v.inp" "$D/${N}_swmm_$v.rpt" "$D/${N}_swmm_$v.out" > /dev/null 2>&1
done
"$B" run "$D/${N}_compat.inp" --out "$D/${N}_ind.csv" > "$D/${N}_ind.log" 2>&1 || echo "inundate FAILED $?" >> "$D/${N}_ind.log"

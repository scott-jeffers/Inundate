#!/bin/bash
# Serial wall-clock timing of both engines on one event deck, nothing else running.
# usage: time_serial.sh DECK.inp OUTPREFIX INUNDATE_BIN
D=$1; P=$2; B=$3
t0=$(date +%s.%N)
python3 -I -c "import sys; from swmm.toolkit import solver; solver.swmm_run(sys.argv[1],sys.argv[2],sys.argv[3])" $D $P.swmm.rpt $P.swmm.out > /dev/null 2>&1
t1=$(date +%s.%N)
$B run $D --out $P.ind.csv > $P.ind.log 2>&1
t2=$(date +%s.%N)
echo "swmm $(echo "$t1-$t0"|bc) inundate $(echo "$t2-$t1"|bc)" > $P.times

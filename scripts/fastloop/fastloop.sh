#!/bin/bash
# Fast test loop: speed, accuracy and robustness of an Inundate build in under a minute.
# Speed is the best of REPEAT runs per case (default 3).
# usage: scripts/fastloop/fastloop.sh BIN LABEL [extra inundate flags...]
#   FASTLOOP_DIR (default ~/fastloop) holds model.inp, cases.txt, the snapshots, ref/ and log.csv.
# cases.txt: one case per line: NAME SNAPSHOT SPAN_S   (lines starting with # are skipped)
# ref/NAME.main  : the final state of main (default settings) over the span  -> bit-identity
# ref/NAME.tight : the final state of main at --courant 0.225 --dt-max 0.5   -> accuracy
# Depth differences are reported as the 99th percentile over nodes, in metres. Depths, not
# levels: an empty node's level is any level at or below its bottom (compare_state.py).
# bottoms.txt (each volume's lowest level) is written on the first run if it is missing.
# ref/NAME.speed : main's simulated seconds per second over the span         -> speed-up
# ref/NAME.work  : main's conjugate-gradient iterations over the span        -> work ratio
# Build the refs with: FASTLOOP_REF=1 fastloop.sh MAIN_BIN main-<commit>, and again whenever
# main's results change; ref/LABEL names the build they came from.
# Speed is wall-clock and noisy (about 10 % between runs); work is the solver's own count of
# conjugate-gradient iterations, exact and repeatable. A work ratio above 1 means less work.
set -u
H=$(cd "$(dirname "$0")" && pwd)
BIN=$1; LABEL=$2; shift 2
D=${FASTLOOP_DIR:-$HOME/fastloop}
mkdir -p "$D/ref" "$D/out"
fmt="%-10s %9s %8s %7s %6s  %-9s %12s %14s %9s\n"
[[ -n "${FASTLOOP_REF:-}" ]] && echo "$LABEL" > "$D/ref/LABEL"
echo "reference: $(cat "$D/ref/LABEL" 2>/dev/null || echo unknown)"
[[ -s "$D/bottoms.txt" ]] || "$BIN" bench "$D/model.inp" --state "$D/$(awk '!/^#/ && NF {print $2; exit}' "$D/cases.txt")" --steps 1 --bottoms "$D/bottoms.txt" > /dev/null 2>&1
printf "$fmt" case "sim s/s" speedup "work" steps identical "vs main p99" "vs tight p99" status
logline="$(date -u +%FT%TZ),$LABEL,$*"
prod=1; n=0
while read -r name snap span; do
  [[ -z "$name" || "$name" == \#* ]] && continue
  out="$D/out/$name.$LABEL.state"
  if [[ -n "${FASTLOOP_REF:-}" ]]; then
    "$BIN" bench "$D/model.inp" --state "$D/$snap" --for "$span" --courant 0.225 --dt-max 0.5 --out "$D/ref/$name.tight" > /dev/null 2>&1
  fi
  # Best of REPEAT runs (default 3): timing noise on a shared machine is about 10 %.
  sps=0; msg=""; cg=""
  for ((r = 0; r < ${REPEAT:-3}; r++)); do
    all=$("$BIN" bench "$D/model.inp" --state "$D/$snap" --for "$span" "$@" --out "$out" 2>&1)
    msg=$(grep -E "inundate bench:|failed|error" <<< "$all" | tail -1)
    cg=$(sed -nE 's/^inundate bench work: .*, ([0-9]+) cg iterations$/\1/p' <<< "$all")
    [[ "$msg" != inundate\ bench* ]] && break
    sps=$(python3 -c "print(max($sps, $(sed -E 's/.*, ([0-9.]+) simulated s per s.*/\1/' <<< "$msg")))")
  done
  if [[ "$msg" != inundate\ bench* ]]; then
    printf "$fmt" "$name" - - - - - - - FAIL
    logline+=",$name:FAIL"; continue
  fi
  steps=$(sed -E 's/inundate bench: ([0-9]+) steps.*/\1/' <<< "$msg")
  if [[ -n "${FASTLOOP_REF:-}" ]]; then
    cp "$out" "$D/ref/$name.main"; echo "$sps" > "$D/ref/$name.speed"; echo "$cg" > "$D/ref/$name.work"
  fi
  bw=$(cat "$D/ref/$name.work" 2>/dev/null)
  wr=-
  [[ -n "$cg" && -n "$bw" ]] && wr=$(python3 -c "print(f'{$bw/$cg:.2f}x')")
  base=$(cat "$D/ref/$name.speed" 2>/dev/null || echo "$sps")
  sp=$(python3 -c "print(f'{$sps/$base:.2f}')")
  read -r same _ dmax _ _ <<< "$(python3 -I "$H/compare_state.py" "$out" "$D/ref/$name.main" "$D/bottoms.txt")"
  read -r _ _ tmax _ _ <<< "$(python3 -I "$H/compare_state.py" "$out" "$D/ref/$name.tight" "$D/bottoms.txt")"
  printf "$fmt" "$name" "$sps" "${sp}x" "$wr" "$steps" "$([[ $same == 1 ]] && echo yes || echo no)" "$dmax" "$tmax" ok
  logline+=",$name:${sp}x:work=$wr:same=$same:dmax=$dmax:tight=$tmax"
  prod=$(python3 -c "print($prod*$sp)"); n=$((n+1))
done < "$D/cases.txt"
[[ $n -gt 0 ]] && echo "geometric-mean speed-up vs main: $(python3 -c "print(f'{$prod**(1/$n):.2f}x')")"
echo "$logline" >> "$D/log.csv"

#!/bin/bash
# Fast test loop: speed, accuracy and robustness of an Inundate build in under a minute.
# Speed is the best of REPEAT runs per case (default 3).
# usage: scripts/fastloop/fastloop.sh BIN LABEL [extra inundate flags...]
#   FASTLOOP_DIR (default ~/fastloop) holds model.inp, cases.txt, the snapshots, ref/ and log.csv.
# cases.txt: one case per line: NAME SNAPSHOT SPAN_S   (lines starting with # are skipped)
# ref/NAME.main  : the final state of main (default settings) over the span  -> bit-identity
# ref/NAME.tight : the final state of main at --courant 0.225 --dt-max 0.5   -> accuracy
# Level differences are reported as the 99th percentile over nodes, in metres.
# ref/NAME.speed : main's simulated seconds per second over the span         -> speed-up
# Build the refs once with: FASTLOOP_REF=1 fastloop.sh MAIN_BIN main
set -u
H=$(cd "$(dirname "$0")" && pwd)
BIN=$1; LABEL=$2; shift 2
D=${FASTLOOP_DIR:-$HOME/fastloop}
mkdir -p "$D/ref" "$D/out"
printf "%-10s %9s %8s %6s  %-9s %12s %14s %9s\n" case "sim s/s" speedup steps identical "vs main p99" "vs tight p99" status
logline="$(date -u +%FT%TZ),$LABEL,$*"
prod=1; n=0
while read -r name snap span; do
  [[ -z "$name" || "$name" == \#* ]] && continue
  out="$D/out/$name.$LABEL.state"
  if [[ -n "${FASTLOOP_REF:-}" ]]; then
    "$BIN" bench "$D/model.inp" --state "$D/$snap" --for "$span" --courant 0.225 --dt-max 0.5 --out "$D/ref/$name.tight" > /dev/null 2>&1
  fi
  # Best of REPEAT runs (default 3): timing noise on a shared machine is about 10 %.
  sps=0; msg=""
  for ((r = 0; r < ${REPEAT:-3}; r++)); do
    msg=$("$BIN" bench "$D/model.inp" --state "$D/$snap" --for "$span" "$@" --out "$out" 2>&1 | grep -E "inundate bench|failed|error" | tail -1)
    [[ "$msg" != inundate\ bench* ]] && break
    sps=$(python3 -c "print(max($sps, $(sed -E 's/.*, ([0-9.]+) simulated s per s.*/\1/' <<< "$msg")))")
  done
  if [[ "$msg" != inundate\ bench* ]]; then
    printf "%-10s %9s %8s %6s  %-9s %12s %14s %9s\n" "$name" - - - - - - FAIL
    logline+=",$name:FAIL"; continue
  fi
  steps=$(sed -E 's/inundate bench: ([0-9]+) steps.*/\1/' <<< "$msg")
  if [[ -n "${FASTLOOP_REF:-}" ]]; then cp "$out" "$D/ref/$name.main"; echo "$sps" > "$D/ref/$name.speed"; fi
  base=$(cat "$D/ref/$name.speed" 2>/dev/null || echo "$sps")
  sp=$(python3 -c "print(f'{$sps/$base:.2f}')")
  read -r same _ dmax _ _ <<< "$(python3 -I "$H/compare_state.py" "$out" "$D/ref/$name.main")"
  read -r _ _ tmax _ _ <<< "$(python3 -I "$H/compare_state.py" "$out" "$D/ref/$name.tight")"
  printf "%-10s %9s %8s %6s  %-9s %12s %14s %9s\n" "$name" "$sps" "${sp}x" "$steps" "$([[ $same == 1 ]] && echo yes || echo no)" "$dmax" "$tmax" ok
  logline+=",$name:${sp}x:same=$same:dmax=$dmax:tight=$tmax"
  prod=$(python3 -c "print($prod*$sp)"); n=$((n+1))
done < "$D/cases.txt"
[[ $n -gt 0 ]] && echo "geometric-mean speed-up vs main: $(python3 -c "print(f'{$prod**(1/$n):.2f}x')")"
echo "$logline" >> "$D/log.csv"

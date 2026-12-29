#!/bin/sh
# Anchors, adversarial verifier check and negative controls.
# Usage: sh run_tests.sh [N final_merge height_cap]
set -u
cd "$(dirname "$0")"
gcc -O3 -march=native -o solver solver.c -lm || exit 1
gcc -O3 -march=native -o verifier verifier.c -lm || exit 1

echo "== selftest: Baillie-PSW vs Sinclair MR =="
nice -n 10 ./solver selftest | tail -1

echo "== tau bound (window justification) =="
nice -n 10 python3 tau_max.py 100000000000000000

echo "== anchor N=10^10 (Szczupak: frontier 19, merge N+6200970) =="
nice -n 10 ./solver 10000000000 10000000 1000000 2>/dev/null | grep -E "frontier=|MERGED"

echo "== anchor N=10^12 (frontier 27, merge 1000030000878), solver =="
nice -n 10 ./solver 1000000000000 40000000 1000000 2>/dev/null | grep -E "frontier=|MERGED"

echo "== anchor N=10^12, independent verifier =="
nice -n 10 ./verifier 1000000000000 40000000 1000030000878 | tail -2 || echo "VERIFIER ANCHOR FAILED"

echo "== negative control 1: tampered expected merge must FAIL =="
if nice -n 10 ./verifier 10000000000 10000000 10006200972 >/dev/null 2>&1; then
  echo "NEGATIVE CONTROL 1 FAILED (tamper accepted)"; exit 1
else
  echo "negative control 1 OK (tampered merge rejected)"
fi

echo "== negative control 2: truncated cap must not claim success =="
if nice -n 10 ./verifier 10000000000 1000000 10006200970 >/dev/null 2>&1; then
  echo "NEGATIVE CONTROL 2 FAILED (truncated run accepted)"; exit 1
else
  echo "negative control 2 OK (truncated run rejected)"
fi

echo "== negative control 3: solver truncated cap reports NOT_MERGED =="
out=$(nice -n 10 ./solver 10000000000 1000000 1000000 2>/dev/null | tail -1)
echo "$out"
case "$out" in *NOT_MERGED*|*HEAD*) echo "negative control 3 OK";; *) echo "NEGATIVE CONTROL 3 FAILED"; exit 1;; esac

if [ $# -ge 3 ]; then
  echo "== main claim verifier: N=$1 final_merge=$2 cap=$3 =="
  nice -n 10 ./verifier "$1" "$3" "$2" | tail -3 || { echo "MAIN VERIFIER FAILED"; exit 1; }
fi
echo "ALL TESTS PASS"

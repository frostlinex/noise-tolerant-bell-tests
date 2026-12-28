#!/bin/sh
# Usage: sh verify_all.sh [threads] [--with-T30]     (T30 needs 2 to 4 hours of CPU time; everything else a few minutes)
set -eu
cd "$(dirname "$0")"; TH="${1:-4}"; CXX="${CXX:-c++}"; B=build; mkdir -p "$B"
"$CXX" -O3 -march=native -std=c++17 -pthread -o "$B/prove" verifier/prove.cpp
echo "== brute-force self-test of the prover"; python3 verifier/selftest.py "$B/prove"
run() { # name bound
  echo "== $1"; python3 verifier/prepare.py "spec/$1.json" "verifier/symmetries/$1.json" "$B/$1.txt"
  "$B/prove" "$B/$1.txt" "$2" "$TH" 2>/dev/null
  if "$B/prove" "$B/$1.txt" "$(($2-1))" "$TH" 2>/dev/null; then echo "control failed"; exit 1; fi; }
run T10 12; run T12 96; run T15 336; run T15_noiseless 0; run T18 1788; run T24S 96; run T24 2992; run T24_noiseless 1280
echo "== geometry, coverage numbers, families, local model at 48/97"; python3 verifier/structure.py "$B/prove" "$B" "$TH"
if [ "${2:-}" = "--with-T30" ]; then echo "== T30"; python3 verifier/prepare.py spec/T30.json verifier/symmetries/T30.json "$B/T30.txt"; "$B/prove" "$B/T30.txt" 720 "$TH"; fi
echo "ALL CHECKS PASSED"

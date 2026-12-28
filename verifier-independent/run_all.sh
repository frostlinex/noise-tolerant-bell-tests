#!/bin/bash
# Reproduces every check.  At most 4 threads are used at any time.
#   ./run_all.sh          all nine tests: settings, quantum numbers, proofs, positive controls, validation (5 to 10 min)
#   ./run_all.sh extra    additionally repeats the smaller proofs without symmetry and every proof without the |S|<=|T|
#                         argument (T30: several more minutes)
set -u -o pipefail
cd "$(dirname "$0")" || exit 1
PY=${PYTHON:-python3}      # needs numpy
CXX="c++ -std=c++17 -O3 -march=native -Wall -Wextra -pthread"
SMALL="T10 T12 T15_noiseless T15 T18 T24_noiseless T24 T24S"
mkdir -p build logs
fail=0
need() { if grep -q "$2" "$1"; then echo "  ok    $1: $(grep -m1 "$2" "$1")"; else echo "  FAIL  $1 lacks: $2"; fail=1; fi; }
bound() { head -1 build/$1.tab | awk '{print $5}'; }
T0=$(date +%s); lap() { echo "  [$(( $(date +%s) - T0 )) s]"; }

echo "== 0 build, input checksums"
( cd ../spec && shasum -a 256 SPEC.md *.json ) > logs/input_sha256.txt
$CXX src/prover.cpp -o build/prover & $CXX src/brute.cpp -o build/brute & wait; lap

echo "== 1 settings, quantum numbers, symmetries"
$PY src/check_settings.py > logs/check_settings.log 2>&1
$PY src/check_quantum.py > logs/check_quantum.log 2>&1 & $PY src/find_symmetries.py > logs/find_symmetries.log 2>&1 & wait
$PY src/check_counts.py > logs/check_counts.log 2>&1
need logs/check_settings.log "ALL SETTINGS CHECKS PASSED"; need logs/check_quantum.log "ALL QUANTUM CHECKS PASSED"; lap

echo "== 2 exhaustive proofs (beta = claimed bound) and positive controls (beta = claimed bound - 1)"
for t in $SMALL T30; do
  opt="--ascending"; [ $t = T15_noiseless ] && opt="--smin 1"      # skip the trivial all-no-click strategy there
  ./build/prover --tab build/$t.tab --sym build/$t.sym --threads 4 --csv build/$t.prove.csv > logs/prove_$t.log 2>&1
  ./build/prover --tab build/$t.tab --sym build/$t.sym --threads 4 --beta $(( $(bound $t) - 1 )) $opt > logs/control_$t.log 2>&1
  need logs/prove_$t.log "RESULT $t PROVED"; need logs/control_$t.log "RESULT $t EXCEEDS beta=$(( $(bound $t) - 1 )): value $(bound $t)\$"
done
$PY src/check_strategies.py > logs/check_strategies.log 2>&1; need logs/check_strategies.log "ALL BOUNDS ATTAINED"
$PY src/check_coverage.py > logs/check_coverage.log 2>&1; need logs/check_coverage.log "COVERAGE COMPLETE"
$PY src/negative_tests.py > logs/negative_tests.log 2>&1; need logs/negative_tests.log "NEGATIVE TESTS PASSED"; lap

echo "== 3 prover against brute force on small instances (4 lanes)"
$PY src/validate.py pairs 1 16 > logs/validate_pairs.log 2>&1 &
( $PY src/validate.py alice 3 24 > logs/validate_alice.log 2>&1; $PY src/validate.py random 5 100 > logs/validate_random_b.log 2>&1 ) &
$PY src/validate.py random 2 150 > logs/validate_random_a.log 2>&1 &
$PY src/validate.py large 4 9 > logs/validate_large.log 2>&1 &
wait
for f in pairs alice random_a random_b large; do need logs/validate_$f.log "all equal to brute force"; done; lap

echo "== 4 complete enumeration without any bounding: T10 (all 9^10 strategies), T12 (all up to Pauli relabelling)"
./build/brute alice build/T10.tab 4 > logs/brute_T10.log 2>&1; need logs/brute_T10.log "MAX $(bound T10) strategies_enumerated=3486784401"
./build/brute aliceK build/T12.tab build/T12.sym 4 > logs/brute_T12.log 2>&1; need logs/brute_T12.log "MAX $(bound T12) strategies_enumerated=4412961713"; lap

echo "== 5 heuristic from below + planted strategies on the full-size tables; bounds-checked builds"
./src/planted.sh > logs/planted.log 2>&1
[ "$(grep -c 'missed: 0,' logs/planted.log)" = 9 ] && echo "  ok    planted: 9 tests, 0 missed" || { echo "  FAIL  planted"; fail=1; }
./src/sanitize.sh > logs/sanitize.log 2>&1
[ "$(grep -c 'PROVED' logs/sanitize.log)" = 10 ] && [ "$(grep -c 'missed: 0,' logs/sanitize.log)" = 1 ] && echo "  ok    bounds-checked builds: 10 proofs and the T30 planted sample clean" || { echo "  FAIL  sanitizer"; fail=1; }; lap

if [ "${1:-}" = extra ]; then
  echo "== 6 proofs again without any use of symmetry (T10, T12, T15*: none at all; T18: no setting permutations)"
  for t in T10 T12 T15_noiseless T15; do
    ./build/prover --tab build/$t.tab --threads 4 --nosym --noker > logs/prove_nosym_$t.log 2>&1; need logs/prove_nosym_$t.log "RESULT $t PROVED"
  done
  ./build/prover --tab build/T18.tab --sym build/T18.sym --threads 4 --nosym > logs/prove_nosym_T18.log 2>&1; need logs/prove_nosym_T18.log "RESULT T18 PROVED"; lap
  echo "== 7 proofs again without the |S|<=|T| argument"
  for t in $SMALL T30; do
    ./build/prover --tab build/$t.tab --sym build/$t.sym --threads 4 --nowlog > logs/prove_nowlog_$t.log 2>&1
    need logs/prove_nowlog_$t.log "RESULT $t PROVED"
  done; lap
fi
[ "${1:-}" = extra ] && $PY src/make_report.py
[ $fail = 0 ] && echo "ALL CHECKS PASSED" || echo "THERE WERE FAILURES"
exit $fail

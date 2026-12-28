#!/bin/bash
# heuristic lower bounds + planted-strategy test on the full-size tables (4 single-threaded lanes)
cd "$(dirname "$0")/.." || exit 1
lane() { while [ $# -gt 0 ]; do ./build/brute climb build/$1.tab $2 11 build/$1.plant $3 $4; ./build/prover --tab build/$1.tab --sym build/$1.sym --threads 1 --plant build/$1.plant; shift 4; done; }
#        test starts minvalue patterns
( lane T10 40000 6 4000  T12 40000 48 4000  T15 60000 170 4000  T15_noiseless 60000 -400 4000  T24S 30000 48 4000  T18 50000 900 4000 ) > logs/plant_a.log 2>&1 &
( lane T24 25000 1500 900 ) > logs/plant_b.log 2>&1 &
( lane T24_noiseless 25000 640 2500 ) > logs/plant_c.log 2>&1 &
( lane T30 25000 450 2000 ) > logs/plant_d.log 2>&1 &
wait
cat logs/plant_?.log

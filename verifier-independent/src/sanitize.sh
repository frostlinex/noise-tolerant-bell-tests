#!/bin/bash
# Bounds / undefined-behaviour checked builds (AddressSanitizer itself dead-locks in its start-up code on this macOS,
# before main() is reached, so UBSan incl. array bounds + the hardened libc++ with checked vector access are used).
cd "$(dirname "$0")/.." || exit 1
SAN="-std=c++17 -O1 -g -fsanitize=undefined,bounds -fno-sanitize-recover=all -D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_DEBUG -pthread"
c++ $SAN -DNO_SIMD src/prover.cpp -o build/prover_san_scalar &
c++ $SAN -march=native src/prover.cpp -o build/prover_san_simd &
wait
one() { ./build/$1 --tab build/$2.tab --sym build/$2.sym --threads 1 ${@:3} | grep -E "total nodes|RESULT"; }
( for t in T10 T12 T15 T15_noiseless; do one prover_san_scalar $t; done > logs/sanitizer_scalar.log 2>&1 ) &
( for t in T10 T12 T15 T15_noiseless; do one prover_san_simd $t; done > logs/sanitizer_simd.log 2>&1 ) &
( one prover_san_simd T18 > logs/sanitizer_T18.log 2>&1 ) &
( one prover_san_simd T24S > logs/sanitizer_T24S.log 2>&1
  # 30-setting layout: planted strategies only (the 2^30 orbit table is too slow in a checked build)
  head -60 build/T30.plant > build/T30.plant_small
  ./build/prover_san_simd --tab build/T30.tab --sym build/T30.sym --threads 1 --plant build/T30.plant_small > logs/sanitizer_T30.log 2>&1 ) &
wait
for f in scalar simd T18 T24S T30; do echo "-- $f"; cat logs/sanitizer_$f.log; done

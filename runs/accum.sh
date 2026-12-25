#!/usr/bin/env bash
# Accumulating elements and the coupling-order law beta = m*beta0/2: Sec. IX C, Table V, Fig. 3.
# Outputs: $OUT/race_results.txt (Table V, Fig. 3b-c), $OUT/single_results.txt (Fig. 3a)
# Usage of the program: accum race m beta0 g p M1 M2 N seed | accum single m beta0 g I t N seed
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
for mb in "1 1 0.1" "1 2 0.45" "2 1 0.1" "2 2 1.0"; do
  for c in "1 1" "4 4" "16 16" "64 64" "256 256" "16 64" "64 16"; do
    "$BIN/accum" race $mb 0.3 $c 400000 11
  done
done
} | tee "$OUT/race_results.txt"
{
seed=1
for mb in "1 1 0.1" "1 2 0.45" "2 1 0.1" "2 2 1.0"; do
  for I in 1e-6 3e-6 1e-5 3e-5 1e-4 3e-4 1e-3 3e-3 1e-2 3e-2 0.1 0.3; do
    "$BIN/accum" single $mb $I 20 200000 $seed; seed=$((seed + 1))
  done
done
} | tee "$OUT/single_results.txt"

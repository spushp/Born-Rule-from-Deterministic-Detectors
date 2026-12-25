#!/usr/bin/env bash
# Collective mixing detector with interacting channels: Sec. IX F, Tables VIII-IX, Fig. 5(b).
# Outputs: $OUT/collective_results.txt, $OUT/collective_uncoupled_return.txt
# Usage of the program: collective forward|return variant d mu1 r phase_deg N seed [backaction]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
for r in 1 0.7 0.45 0.3; do
  "$BIN/collective" forward bath 2 0.004 $r 0 150000 21
  "$BIN/collective" forward em 2 0.004 $r 0 150000 22
  "$BIN/collective" forward uncoupled 2 0.004 $r 0 150000 23
  "$BIN/collective" forward bath 2 0.004 $r 0 150000 24 3.0
  "$BIN/collective" forward bath 2 0.004 $r 90 150000 25
  "$BIN/collective" forward bath 2 0.004 $r 180 150000 26
  "$BIN/collective" forward bath 1 0.004 $r 0 150000 27
  "$BIN/collective" forward bath 4 0.004 $r 0 150000 28
  "$BIN/collective" forward near 2 0.004 $r 0 30000 29
done
"$BIN/collective" return bath 2 0.004 0.45 0 40000 31
"$BIN/collective" return em 2 0.004 0.45 0 40000 32
"$BIN/collective" return near 2 0.004 0.45 0 6000 33
} | tee "$OUT/collective_results.txt"
"$BIN/collective" return uncoupled 2 0.004 0.45 0 40000 34 | tee "$OUT/collective_uncoupled_return.txt"

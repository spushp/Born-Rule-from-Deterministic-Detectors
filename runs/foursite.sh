#!/usr/bin/env bash
# Mixing detector with four independent chaotic sites: Sec. VI and IX F, Table VIII, Fig. 5(a).
# Output: $OUT/foursite_results.txt
# Usage of the program: foursite forward|return dyn(0 cat map, 1 rotation) d mu1 Ncentres N seed
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
"$BIN/foursite" forward 0 2 0.01 1 200000 11
"$BIN/foursite" forward 0 1 0.01 1 200000 12
"$BIN/foursite" forward 0 4 0.01 1 200000 13
"$BIN/foursite" forward 1 2 0.01 1 200000 14
"$BIN/foursite" return 0 2 0.01 1 40000 15
"$BIN/foursite" return 1 2 0.01 1 40000 16
"$BIN/foursite" forward 0 2 0.003 6 200000 17
"$BIN/foursite" forward 1 2 0.003 6 200000 18
} | tee "$OUT/foursite_results.txt"

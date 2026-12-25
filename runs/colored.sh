#!/usr/bin/env bash
# Selection by colored collapse noise alone (Proposition 11): Sec. VII E, Table I.
# Output: $OUT/colored_collapse_results.txt
# Usage of the program: ou_exit p0 gamma2_tauc dt Npairs seed [Xmax]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
"$BIN/ou_exit" 0.7887 0.05 0.01 1000000 1
"$BIN/ou_exit" 0.7887 0.10 0.01 1000000 2
"$BIN/ou_exit" 0.7887 0.20 0.01 1000000 3
"$BIN/ou_exit" 0.3000 0.10 0.01 1000000 4
"$BIN/ou_exit" 0.5000 0.20 0.01 1000000 5
"$BIN/ou_exit" 0.7887 0.10 0.005 1000000 6
} | tee "$OUT/colored_collapse_results.txt"

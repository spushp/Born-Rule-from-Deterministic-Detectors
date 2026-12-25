#!/usr/bin/env bash
# Bound-mode gate (Lemma 2): Sec. IX F, Table IX, Fig. 5(c).
# Output: $OUT/boundmode_results.txt
# Usage of the program: boundmode empty|coherent|preexc decay Omega r N seed s0 tmax
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
for r in 1 0.7 0.45 0.3; do
  "$BIN/boundmode" empty 0.95 0.00965 $r 150000 41 1.0 200000
  "$BIN/boundmode" empty 0.80 0.01855 $r 150000 42 1.0 200000
  "$BIN/boundmode" empty 0.80 0.00756 $r 120000 43 1.0 400000
  "$BIN/boundmode" coherent 1 6e-4 $r 150000 44 1.0 400000
  "$BIN/boundmode" coherent 1 2e-4 $r 120000 45 1.0 800000
  "$BIN/boundmode" preexc 0.95 0.22 $r 150000 46 1 400
done
"$BIN/boundmode" preexc 0.95 0.0 1 200000 47 1 400
} | tee "$OUT/boundmode_results.txt"

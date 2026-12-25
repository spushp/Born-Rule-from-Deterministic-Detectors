#!/usr/bin/env bash
# Stability bound (Proposition 1), tested on the cat-map detector: Sec. IX B.
# Output: $OUT/stab_results.txt; analyze with  python3 python/analyze_stab.py --data "$OUT"
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
for c in "1 1" "4 4" "16 16" "32 32" "64 64" "256 256" "16 64" "64 16" "32 128" "128 32"; do
  echo "== $c"
  "$BIN/detector_surv" 0 0.2 0.3 $c 400000 0 21
done
} | tee "$OUT/stab_results.txt"

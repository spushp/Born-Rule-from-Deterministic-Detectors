#!/usr/bin/env bash
# Python Monte Carlo simulations and exact calculations (fixed seeds, so the output is reproducible).
#   Sec. IX E, Table VII:       virtual_results.txt, virtual_j25_results.txt
#   Sec. IX G, Table X, Thm 7:  coverage_wta_results.txt
#   Fig. 4(a):                  telegraph_curve.txt
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PYTHON="${PYTHON:-python3}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

"$PYTHON" "$ROOT/python/virtual_granularity.py" 200 | tee "$OUT/virtual_results.txt"
"$PYTHON" "$ROOT/python/virtual_j25.py" 1000 | tee "$OUT/virtual_j25_results.txt"
"$PYTHON" "$ROOT/python/coverage_wta.py" | tee "$OUT/coverage_wta_results.txt"
"$PYTHON" "$ROOT/python/telegraph_exact.py" --out "$OUT"

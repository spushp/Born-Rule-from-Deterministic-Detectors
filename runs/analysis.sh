#!/usr/bin/env bash
# Analyses and numerical checks that read the raw results (default: the reference data in results/).
#   Proposition 1 (stability bound), Table IX (fitted exponents), Proposition 13 (depletion),
#   Table XI row (P1) (nonlinear routing).
# Usage: runs/analysis.sh            analyse results/
#        DATA=output runs/analysis.sh   analyse your own reruns
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PYTHON="${PYTHON:-python3}"
DATA="${DATA:-$ROOT/results}"

echo "## Stability bound (Proposition 1, Sec. IX B)";   "$PYTHON" "$ROOT/python/analyze_stab.py" --data "$DATA"
echo; echo "## Fitted exponents (Table IX)";            "$PYTHON" "$ROOT/python/fit_exponents.py" --data "$DATA"
echo; echo "## Absorption as depletion (Proposition 13)"; "$PYTHON" "$ROOT/python/depletion_check.py"
echo; echo "## Nonlinear routing (Table XI, row P1)";   "$PYTHON" "$ROOT/python/nonlinear_routing_check.py"

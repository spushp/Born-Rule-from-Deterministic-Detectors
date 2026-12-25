#!/usr/bin/env bash
# Quick check that every program and script runs (about a minute). Used by `make test` and by CI.
# The run sizes are tiny, so the printed numbers are not meaningful.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
PYTHON="${PYTHON:-python3}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

step() { printf '%-28s' "$1"; shift; if "$@" > "$TMP/log" 2>&1; then echo ok; else echo FAILED; cat "$TMP/log"; exit 1; fi; }

step "detector"        "$BIN/detector" 0 0.2 0.3 16 16 2000 20 1
step "detector_surv"   "$BIN/detector_surv" 0 0.2 0.3 16 16 2000 0 1
step "accum race"      "$BIN/accum" race 2 1 0.1 0.3 16 16 2000 1
step "accum single"    "$BIN/accum" single 2 1 0.1 1e-3 20 2000 1
step "noisy_born"      "$BIN/noisy_born" 2000 1
step "ou_exit"         "$BIN/ou_exit" 0.7887 0.1 0.01 2000 1
step "foursite"        "$BIN/foursite" forward 0 2 0.01 1 2000 1
step "foursite return" "$BIN/foursite" return 0 2 0.01 1 500 1
step "collective"      "$BIN/collective" forward bath 2 0.004 0.7 0 2000 1
step "boundmode"       "$BIN/boundmode" empty 0.95 0.00965 0.7 2000 1 1.0 200000
step "virtual_granularity" "$PYTHON" -c "import sys; sys.path.insert(0, '$ROOT/python'); \
from virtual_granularity import scenario; print(scenario('t', dict(N_tot=1e10, w_foc=1.0, w_spr=10.0, R=2e5, sigma_eta=0.03, sigma_cal=1e-3), 3))"
step "coverage_wta"    "$PYTHON" "$ROOT/python/coverage_wta.py" --runs 2000 --wta-runs 500 --wta-steps 300
step "telegraph_exact" "$PYTHON" "$ROOT/python/telegraph_exact.py" --out "$TMP"
step "depletion_check" "$PYTHON" "$ROOT/python/depletion_check.py"
step "nonlinear_routing" "$PYTHON" "$ROOT/python/nonlinear_routing_check.py"
step "analyze_stab"    "$PYTHON" "$ROOT/python/analyze_stab.py"
step "fit_exponents"   "$PYTHON" "$ROOT/python/fit_exponents.py"
for n in 1_schematic 2_catmap 3_accum 4_noise 5_mixing; do
  step "fig$n" "$PYTHON" "$ROOT/figures/make_fig$n.py" --out "$TMP"
done
echo "All smoke tests passed."

#!/usr/bin/env bash
# Chaotic cat-map detector: Sec. IX A-B, Fig. 2, Tables III and IV.
# Output: $OUT/catmap_detector_results.txt
# Usage of the program: detector type kappa p M1 M2 Nruns ramp seed
#   type 0 polynomial, 1 trigonometric, 2 cusp, 3 quartic; ramp = 20 (switch-on ramp) or 0
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
N=400000
for M in 1 4 16 64 256; do "$BIN/detector" 0 0.2 0.3 $M $M $N 20 11; done
"$BIN/detector" 0 0.2 0.3 16 64 $N 20 12
"$BIN/detector" 0 0.2 0.3 64 16 $N 20 13
for M in 1 16 256; do "$BIN/detector" 1 0.2 0.3 $M $M $N 20 21; done
"$BIN/detector" 1 0.2 0.3 16 64 $N 20 22
for M in 1 16 256; do "$BIN/detector" 2 0.1 0.3 $M $M $N 20 31; done
"$BIN/detector" 2 0.1 0.3 16 64 $N 20 32
"$BIN/detector" 2 0.1 0.3 64 16 $N 20 33
for M in 1 4 16; do "$BIN/detector" 3 2.0 0.3 $M $M 100000 20 41; done
"$BIN/detector" 3 2.0 0.3 16 64 100000 20 42
# smooth response without the switch-on ramp (Table IV)
for M in 16 256; do "$BIN/detector" 0 0.2 0.3 $M $M $N 0 51; done
"$BIN/detector" 1 0.2 0.3 4 4 $N 20 23
"$BIN/detector" 1 0.2 0.3 64 64 $N 20 24
"$BIN/detector" 2 0.1 0.3 4 4 $N 20 34
"$BIN/detector" 2 0.1 0.3 64 64 $N 20 35
"$BIN/detector" 0 0.2 0.3 64 64 $N 0 52
"$BIN/detector" 3 2.0 0.3 64 64 100000 20 43
"$BIN/detector" 0 0.2 0.3 16 64 $N 0 53
"$BIN/detector" 0 0.2 0.3 64 16 $N 0 54
"$BIN/detector" 0 0.2 0.3 4 4 $N 0 55
} | tee "$OUT/catmap_detector_results.txt"

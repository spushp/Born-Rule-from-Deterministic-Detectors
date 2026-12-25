#!/usr/bin/env bash
# Noise in every sector: Sec. VII and IX D, Table VI, Fig. 4.
# Output: $OUT/noise_sector_results.txt
# Usage of the program: noisy_born Nruns group  (the groups are listed in main() of src/noisy_born.c)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BIN:-$ROOT/bin}"
OUT="${OUT:-$ROOT/output}"
mkdir -p "$OUT"

{
"$BIN/noisy_born" 400000 1
"$BIN/noisy_born" 400000 2
"$BIN/noisy_born" 1000000 3
"$BIN/noisy_born" 1000000 4
"$BIN/noisy_born" 1000000 5
"$BIN/noisy_born" 400000 6
"$BIN/noisy_born" 1000000 7
"$BIN/noisy_born" 1000000 8
"$BIN/noisy_born" 400000 9
"$BIN/noisy_born" 3000000 10
} | tee "$OUT/noise_sector_results.txt"

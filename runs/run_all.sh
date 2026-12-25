#!/usr/bin/env bash
# Rerun every simulation of the paper with the parameters used there; results go to output/.
# This takes several hours on a laptop. Set OMP_NUM_THREADS to control the number of threads.
# The C programs draw random numbers from one stream per OpenMP thread, so reruns agree with the
# reference data in results/ within the quoted standard errors but are not bit-identical to them.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
for s in catmap stability accum noise colored foursite collective boundmode python_sims; do
  echo "### $s"; bash "$HERE/$s.sh"
done
DATA="$(cd "$HERE/.." && pwd)/output" bash "$HERE/analysis.sh" | tee "$(cd "$HERE/.." && pwd)/output/analysis.txt"
echo "Done. Regenerate the figures from your reruns with:  make figures-output"

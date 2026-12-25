# Born's rule from deterministic detectors

Simulation code and data for the paper

> P. Singh, *Born's rule from deterministic detectors with a wave-function-independent probability measure: Five postulates and testable predictions* (2026).

A detector is modeled as many identical elements. Each element captures a single quantum at a time fixed by the local field and by its own microstate, drawn from the detector's stationary measure independently of the wave function; the first capture takes the whole quantum. The paper proves that Born statistics is equivalent to *refinement invariance* of the click-time distribution, derives Born's rule from five postulates, and lists experiments that would test the derivation. The code here runs every simulation reported in the paper:

- deterministic chaotic (cat-map) detectors, including elements that accumulate the work done by the field;
- mixing detectors with interacting channels, and bound-mode gates;
- noise in the wave function, the environment, the detector, and the preparation;
- partial coverage, no-signalling, and a winner-take-all flow;
- a simulated granularity experiment with pixelated single-photon detectors.

It also regenerates all five figures of the paper.

All randomness is in the initial microstates (fixed seeds); the evolution after that is deterministic.

## Quick start

Requirements: a C compiler (GCC or Clang; OpenMP optional), GNU Make, and Python 3.9 or later.

```bash
git clone https://github.com/spushp/Born-Rule-from-Deterministic-Detectors.git
cd Born-Rule-from-Deterministic-Detectors
python3 -m pip install -r requirements.txt

make            # build the C programs into bin/
make test       # smoke test of every program and script (about 10 s)
make figures    # regenerate Figs. 1-5 from the reference data in results/
make analysis   # stability bound, fitted exponents, and numerical checks
```

Without OpenMP (for example Apple Clang without `libomp`), build with `make OPENMP=0`.

To rerun all simulations with the parameters used in the paper:

```bash
make reproduce          # writes output/ (several hours on a two-core laptop)
make figures-output     # figures from your reruns, in output/figures/
```

Each step can also be run on its own, for example `bash runs/catmap.sh` or `bash runs/noise.sh`.

## Repository layout

| Folder | Contents |
|---|---|
| `src/` | C simulation programs |
| `python/` | Python Monte Carlo simulations, exact calculations, and analyses |
| `figures/` | figure scripts and the generated PDFs (Computer Modern fonts) |
| `runs/` | shell scripts with the exact parameter sets used in the paper |
| `results/` | reference raw output behind every figure and table of the paper |

## Where each result comes from

Section, table, and figure numbers refer to the paper.

| Paper | Program or script | Run script | Reference data |
|---|---|---|---|
| Fig. 1 (schematic) | `figures/make_fig1_schematic.py` | — | — |
| Sec. IX A–B, Fig. 2, Tables III–IV: cat-map detector | `src/detector.c`, `figures/make_fig2_catmap.py` | `runs/catmap.sh` | `catmap_detector_results.txt` |
| Proposition 1, Sec. IX B: stability bound | `src/detector_surv.c`, `python/analyze_stab.py` | `runs/stability.sh` | `stab_results.txt` |
| Sec. IX C, Table V, Fig. 3: accumulating elements, coupling-order law | `src/accum.c`, `figures/make_fig3_accum.py` | `runs/accum.sh` | `race_results.txt`, `single_results.txt` |
| Sec. VII, IX D, Table VI, Fig. 4: noise in every sector | `src/noisy_born.c`, `python/telegraph_exact.py`, `figures/make_fig4_noise.py` | `runs/noise.sh` | `noise_sector_results.txt`, `telegraph_curve.txt` |
| Proposition 11, Table I: selection by colored collapse noise | `src/ou_exit.c` | `runs/colored.sh` | `colored_collapse_results.txt` |
| Sec. IX E, Table VII: simulated granularity experiment | `python/virtual_granularity.py`, `python/virtual_j25.py` | `runs/python_sims.sh` | `virtual_results.txt`, `virtual_j25_results.txt` |
| Sec. VI, IX F, Table VIII, Fig. 5(a): four independent mixing sites | `src/foursite.c` | `runs/foursite.sh` | `foursite_results.txt` |
| Sec. IX F, Tables VIII–IX, Fig. 5(b): collective mixing detector | `src/collective.c`, `python/fit_exponents.py` | `runs/collective.sh` | `collective_results.txt`, `collective_uncoupled_return.txt` |
| Lemma 2, Table IX, Fig. 5(c): bound-mode gate | `src/boundmode.c`, `python/fit_exponents.py` | `runs/boundmode.sh` | `boundmode_results.txt` |
| Sec. VIII, IX G, Table X, Theorem 7: coverage and winner-take-all flow | `python/coverage_wta.py` | `runs/python_sims.sh` | `coverage_wta_results.txt` |
| Proposition 13: absorption as depletion | `python/depletion_check.py` | `runs/analysis.sh` | — |
| Table XI, row (P1): nonlinear routing | `python/nonlinear_routing_check.py` | `runs/analysis.sh` | — |
| Fig. 5 | `figures/make_fig5_mixing.py` | — | (see above) |

## Programs

Every program prints one line per run to standard output and shows its usage when called without arguments.

| Program | Arguments |
|---|---|
| `detector` | `type kappa p M1 M2 Nruns ramp seed` (type 0 polynomial, 1 trigonometric, 2 cusp, 3 quartic; ramp 20 or 0) |
| `detector_surv` | same as `detector`; also prints the cumulative click counts per time step |
| `accum` | `race m beta0 g p M1 M2 N seed` or `single m beta0 g I t N seed` |
| `noisy_born` | `Nruns group` (groups 1–10, listed in `main()`) |
| `ou_exit` | `p0 gamma2_tauc dt Npairs seed [Xmax]` |
| `foursite` | `forward\|return dyn d mu1 Ncentres N seed` (dyn 0 cat map, 1 irrational rotation; d = 1, 2, 4) |
| `collective` | `forward\|return variant d mu1 r phase_deg N seed [backaction]` (variants `bath`, `em`, `uncoupled`, `near`) |
| `boundmode` | `empty\|coherent\|preexc decay Omega r N seed s0 tmax` |

## Reproducibility

- **Python** scripts use fixed seeds with NumPy's `default_rng`. With the same NumPy version they reproduce the reference files exactly.
- **C programs** use OpenMP, and each thread draws from its own random stream. Reruns therefore agree with `results/` within the quoted standard errors, but are not bit-identical. Run with `OMP_NUM_THREADS=1` (or build with `OPENMP=0`) for output that is identical from run to run on a given machine. `foursite` is single-threaded and reproduces its reference output exactly.
- The figure scripts read the raw result files, so a figure made from your reruns (`make figures-output`) can be compared directly with the published one.
- Tested with GCC 13, Python 3.13, NumPy 2.5, SciPy 1.18, and Matplotlib 3.11. The minimum versions are listed in `requirements.txt`.

## Citation

If you use this code, please cite the paper. Citation metadata is in [`CITATION.cff`](CITATION.cff), and GitHub's "Cite this repository" button reads it.

## License

MIT License; see [`LICENSE`](LICENSE).

## Contact

Pushpendra Singh, School of Engineering, Jawaharlal Nehru University, New Delhi 110067, India.
spushp@jnu.ac.in · ORCID [0000-0001-5615-519X](https://orcid.org/0000-0001-5615-519X)

# Build the simulation programs and reproduce the results of the paper.
#
#   make              build all C programs into bin/
#   make test         quick smoke test of every program and script (about a minute)
#   make figures      regenerate the five figures from the reference data in results/
#   make analysis     run the analyses and numerical checks on results/
#   make reproduce    rerun all simulations into output/ (hours on a laptop)
#   make figures-output  figures from your reruns, written to output/figures/
#   make clean        remove bin/ and output/
#
# OpenMP is used when available. Without it, build with:  make OPENMP=0

CC      ?= gcc
PYTHON  ?= python3
OPENMP  ?= 1
CFLAGS  ?= -O3 -std=c11 -Wall -Wextra
LDLIBS  = -lm

ifeq ($(OPENMP),1)
  CFLAGS += -fopenmp
else
  CFLAGS += -Wno-unknown-pragmas
endif

PROGRAMS = detector detector_surv accum noisy_born ou_exit foursite collective boundmode
BINS     = $(addprefix bin/,$(PROGRAMS))

.PHONY: all test figures figures-output analysis reproduce clean

all: $(BINS)

bin/%: src/%.c src/compat.h | bin
	$(CC) $(CFLAGS) $< $(LDLIBS) -o $@

bin:
	mkdir -p bin

test: all
	bash runs/smoke_test.sh

figures:
	$(PYTHON) figures/make_fig1_schematic.py
	$(PYTHON) figures/make_fig2_catmap.py
	$(PYTHON) figures/make_fig3_accum.py
	$(PYTHON) figures/make_fig4_noise.py
	$(PYTHON) figures/make_fig5_mixing.py

figures-output:
	for f in figures/make_fig*.py; do $(PYTHON) $$f --data output --out output/figures || exit 1; done

analysis:
	bash runs/analysis.sh

reproduce: all
	bash runs/run_all.sh

clean:
	rm -rf bin output

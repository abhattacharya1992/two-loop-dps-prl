# Item 1: hard exchanges between the two subprocesses (single-scattering type, analytic in p_T).
# Python 3 with numpy and scipy (the scan programs of checks/pinch_scan, imported
# unchanged); exact Fraction arithmetic throughout. NPROC processes for the two scans.
#
#   make test        unit tests: coverage of the stored results, content, controls, skip detection   ~1 min
#   make controls    negative controls (must fail) and the kinematic lemma                          seconds
#   make surfaces    every pinch labelling of the 54 graphs                                         ~4 min on 1 core
#   make regions     every scanned region, exact polynomials in t and s; numerators                ~10 min on 2 cores
#   make all         surfaces, regions, controls, test

PY ?= python3
NPROC ?= 2
SHELL := /bin/bash
.SHELLFLAGS := -e -o pipefail -c
export PYTHONHASHSEED := 0

.PHONY: all test controls surfaces regions selftest

all: surfaces regions controls test

selftest:
	$(PY) poly.py

controls: selftest
	$(PY) controls.py results/controls.json
	$(PY) kinematics.py

surfaces:
	$(PY) surfaces.py results/surfaces.json $(NPROC) | tee results/surfaces.log

regions:
	$(PY) regions.py results/regions.json $(NPROC) | tee results/regions.log

test: selftest
	$(PY) -m unittest -v test_item1

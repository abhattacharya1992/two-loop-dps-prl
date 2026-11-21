# Item 2: soft gluons at the effective vertices of H G G and A G Gdual (Ward identity).
# Python 3 with numpy (and scipy for the scan programs of checks/pinch_scan, which
# are imported unchanged); exact Fraction and integer arithmetic throughout.
#
#   make test       unit tests on the stored results, rules, Ward identities, colour, controls   ~1 min
#   make rules      the vertices from the Lagrangian (brute force) and the Ward identities       ~3 min
#   make controls   negative controls (must fail)                                               seconds
#   make zz         g g -> Z Z: tree-level Ward identity at the Z vertex, with controls          seconds
#   make coverage   DPS-type pinch surfaces with a soft line at an effective vertex             ~2 min, 2 cores
#   make power      two-loop integrands: graph by graph, K/G split, sums, 4 gauges, 5 scalings  ~90 min, 2 cores
#   make tables     markdown tables for the note from the stored results
#   make all        everything

PY ?= python3
NPROC ?= 2
SHELL := /bin/bash
.SHELLFLAGS := -e -o pipefail -c
export PYTHONHASHSEED := 0

.PHONY: all test rules controls zz coverage power tables

all: rules controls zz coverage power tables test

rules:
	$(PY) rules.py
	$(PY) lagrangian.py
	$(PY) ward.py results/ward.json

controls:
	$(PY) controls.py results/controls.json

zz:
	$(PY) zz_ward.py results/zz_ward.json

coverage:
	$(PY) coverage.py results/coverage.json $(NPROC) | tee results/coverage.log

power:
	$(PY) run_power.py results/power.json $(NPROC) | tee results/power.log

tables:
	$(PY) tables.py results/tables.md

test:
	$(PY) -m unittest -v test_item2

# Publication reproduction from the checked-out sources and stored scientific inputs.
SHELL := /bin/bash
.SHELLFLAGS := -e -o pipefail -c
PY ?= python3
export PYTHONHASHSEED := 0
export PYTHONDONTWRITEBYTECODE := 1
.NOTPARALLEL:
.PHONY: help test build archive reproduce test-science threshold independent-checks pinch-checks dps-links derivation-tests manuscript-tests archive-check analytic-checks pinch-figures
help:
	@printf '%s\n' 'make test: scientific and analytical checks' 'make build: regenerate and compile the two manuscripts' 'make archive: independently compile the arXiv source archive' 'make reproduce: all checks, manuscripts and archive'

threshold:
	$(PY) checks/threshold_ggAA/check.py

independent-checks:
	@set -eu; d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; \
	$(PY) checks/physics/verify_stage1.py --output "$$d/stage1.json"; \
	$(PY) checks/physics/test_stage1_guards.py --output "$$d/stage1-guards.json"; \
	$(PY) checks/matching_independent/verify_stage2.py --output "$$d/stage2.json"; \
	$(PY) checks/matching_independent/test_stage2_guards.py --output "$$d/stage2-guards.json"

test: test-science derivation-tests analytic-checks
	$(PY) manuscript/check_language.py

test-science: threshold independent-checks pinch-checks dps-links amplitude-checks manuscript-tables
	$(PY) checks/blind_point_provenance.py
	$(PY) checks/test_boundary_coefficients.py
	$(MAKE) -C common/dps test PY="$(PY)"
	$(MAKE) -C calculations/hh test PY="$(PY)"
	$(MAKE) -C calculations/zz test PY="$(PY)"
	$(MAKE) -C calculations/n4 test PY="$(PY)"
	$(MAKE) -C calculations/kernel test PY="$(PY)"
	$(MAKE) -C calculations/r0 test PY="$(PY)"
	$(MAKE) -C calculations/unequal_masses test PY="$(PY)"
	$(MAKE) -C calculations/unequal_masses verify PY="$(PY)"

build: manuscript-tables
	$(MAKE) -C manuscript words-from-tables PY="$(PY)"
	$(PY) manuscript/check_language.py

archive: build archive-check

archive-check:
	$(PY) manuscript/make_arxiv.py --check

derivation-tests:
	$(MAKE) -C calculations/r0/derivation test PYTHON="$(PY)"

reproduce: test manuscript-tests archive-check

pinch-checks:
	$(MAKE) -C checks/pinch_regions check PY="$(PY)"
	$(MAKE) -C checks/graph_checks test PY="$(PY)"

manuscript-tests: build
	$(PY) manuscript/check_language.py
	$(PY) -m unittest discover -s manuscript -p 'test_make_tables.py' -v
	$(MAKE) -C manuscript test PY="$(PY)"

pinch-figures:
	$(MAKE) -C manuscript figure PY="$(PY)"

dps-links:
	$(PY) checks/dps_links/check_couplings.py
	$(PY) checks/dps_links/check_dpd_kernels.py

analytic-checks:
	$(PY) checks/analytic_regions/run_all.py --output "$${DPS_CHECK_OUTPUT:-$$(mktemp -d)/checks}"

.PHONY: amplitude-checks
amplitude-checks:
	@d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; \
	$(PY) checks/virtual_interference/dps_virtual.py --repo . --out "$$d"; \
	$(PY) checks/virtual_interference/check_residuals.py "$$d"; \
	cmp checks/virtual_interference/data/residual_checks.csv "$$d/residual_checks.csv"; \
	cmp checks/virtual_interference/data/residual_numbers.tex "$$d/residual_numbers.tex"

.PHONY: manuscript-tables
manuscript-tables:
	$(MAKE) -C manuscript tables PY="$(PY)"

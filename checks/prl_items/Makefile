# PRL confirmation checks, items 1 and 2, as one suite. Python 3 with numpy and scipy (scipy only
# for the scan programs of checks/pinch_scan, imported unchanged). Exact integer,
# Fraction and Gaussian-rational arithmetic in every assertion.
#
#   make test      census, items 1 and 2, two-point evidence and stored survey
#   make census    the census alone (graph, region and configuration counts)                    ~1 s
#   make all       regenerate original-point results and test both stored points; equal-mass data are not regenerated  ~2 h, 2 cores
#
# Single parts: make -C item1 <target>, make -C item2 <target> (see their Makefiles).

PY ?= python3
NPROC ?= 2
export PYTHONHASHSEED := 0
export PYTHONDONTWRITEBYTECODE := 1

.PHONY: test census all survey

test:
	$(PY) run_tests.py

census:
	$(PY) census.py

all:
	$(MAKE) -C item1 all NPROC=$(NPROC)
	$(MAKE) -C item2 all NPROC=$(NPROC)
	$(MAKE) test

# The two-point power and class survey is an opt-in regeneration.
survey:
	@test -n "$(SURVEY_OUT)" || { echo "Set SURVEY_OUT to a new output directory"; exit 1; }
	$(PY) survey.py --output "$(SURVEY_OUT)" --workers $(NPROC)

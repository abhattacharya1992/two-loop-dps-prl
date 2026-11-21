PY ?= python3
.PHONY: test check
# A fresh polynomial check, not a full amplitude or momentum-region rescan.
test:
	$(PY) test_checks.py
	$(PY) test_t9_shared_graph.py
check: test
	$(PY) param_space.py
	$(PY) exact_checks.py

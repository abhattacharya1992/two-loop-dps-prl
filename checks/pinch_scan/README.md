# Shared momentum-space DPS pinch scan

This directory contains the original momentum-space survey modules and
the stored `labellings.json` result. The modules and data are those of the
momentum-space survey, copied unchanged.

The shared `graphs.py` defines the only `Graph` class used by the released
pinch checks. `checks/pinch_regions/graphs.py` is an adapter for the scalar
tree/forest polynomial calculation.

These files enumerate the stated graph family and checked pinch labellings.
They do not establish completeness of all momentum regions, integrated
factorisation, rapidity subtraction, or regulated Glauber overlaps.

Run `make -C checks/graph_checks test` from the repository root.

The suite contains the power and class runners in `../graph_checks/survey_modules/`
and the shared kinematic binding in `../graph_checks/scan_point.py`. The extra
`scalings.py` module supplies the class definitions; its bytes are unchanged.

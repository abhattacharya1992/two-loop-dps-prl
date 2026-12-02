# Verification package provenance and scope

The publication package contains original-point (x,y)=(3/7,2/5) and equal-mass
(x,y)=(3/5,2/5) datasets. Their embedded JSON SHA-256 values are checked by
the included tests.

`make -C checks/graph_checks test` runs 89 exact regression tests. The 54
graph routings share one implementation in `checks/pinch_scan/graphs.py`.
Regenerating the item-2 power tables is optional and more expensive.

The comparison tests do not establish completeness of all momentum regions,
integrated factorisation, or the regulated soft/Glauber overlap subtractions.

The equal-mass item-2 result differs from the original run only in its
descriptive `what` field and recomputed embedded SHA-256; the integrand
results and measured execution-time fields are unchanged.

`make reproduce` includes these stored-data tests through `pinch-checks`.

The two-point survey retains the numerical extraction assumptions stated in
its result files. Class-rank checks and comparisons of recorded powers are
exact. Polynomial certificates cover all 84 paired records with changed powers or
numerical-skip status, including HH, AA and ZZ, at both points. They do not
certify the complete survey. The leading class records agree at the two points;
two nonleading AA class cells and 42 suppressed regional powers differ.

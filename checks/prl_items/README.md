# PRL confirmation checks (items 1 and 2), one suite

    make test      census, items 1 and 2, two-point evidence and survey: 89 tests
    make census    the census alone
    make all       regenerate the original-point item results, then test all stored files
    make survey SURVEY_OUT=PATH    regenerate the two-point survey in a new directory

The equal-mass files are pinned results of separate runs. `make all` does not regenerate
those files; that is a separate, longer procedure. The extra unit tests check their contents,
not the completeness of the momentum-region expansion.

What each test establishes, and what it does not: [`item3_checks.md`](item3_checks.md).

| file | content |
|---|---|
| `run_tests.py` | runs each part in its own process (items 1 and 2 share module names) and fails on a non-zero exit, a failing or skipped test, or a test count different from the expected one (census 19, item 1 18, item 2 20, equal-mass evidence 8, survey comparison 24) |
| `census.py` | 48 pinned numbers (graphs, ZZ and closed-loop graphs, region keys and their SHA-256, labellings and pinch surfaces, item-1 numerator checks by process and gauge, item-2 surfaces, configurations, jet-end records, graph powers, sectors, Ward-identity checks, gauges, controls), checked against the generators and/or the stored results; `check()` raises on any difference or on an unpinned count |
| `test_census.py` | the census holds; 12 controls that change a graph, a region, a scaling, a gauge or a stored count, each of which must make it fail; 5 tests of the runner |
| `item1/` | hard exchanges between the subprocesses (its own README and Makefile) |
| `item2/` | soft gluons at the effective vertices, and the ZZ Ward identity at the Z vertex (its own README and Makefile) |
| `t7_evidence.py`, `test_t7_evidence.py` | checksum-verified comparison of the original and equal-mass results; stronger Feynman-gauge assertions and mutation controls |

Python 3 with numpy (object arrays only) and scipy (needed when the scan programs of `checks/pinch_scan` are imported; they are imported unchanged). Every assertion is exact. `PYTHONHASHSEED=0` and `PYTHONDONTWRITEBYTECODE=1` are set by the Makefile and by `run_tests.py`.

## Two-point momentum-space survey

`scan_point.py` supplies the shared exact rational point binding. `survey.py`
uses the unchanged power and class programs to compare (3/7, 2/5) with
(3/5, 2/5), in Feynman gauge and axial gauge n = 3p₁ + 2p₂. The latter has no
zero-energy t-channel denominator at the equal-mass point; the tests assert
this statement using exact four-vectors.

The 32 power jobs cover HH, AA and ZZ, the closed-loop substitutions and the
additional routings. Every graph, coefficient draw and routing is accounted
for. Numerically accidental rows, exactly on-shell lines, singular gauge
denominators and positive lower-bound exclusions remain in the stored data.
The six class tables include nonleading cells as well as leading classes.
The comparison retains every difference, including changes of status or class.
All JSON files in `results/survey/` carry a checksum; gzip output is deterministic.

The power extraction and finite-evaluation flags of the original survey are
**assumptions**, recorded with each result. Repeating them at two points does
not turn them into exact polynomial certificates. Class-rank decisions use
exact prime-field certificates or rational nullspaces. Stored powers are
compared as `Fraction` values, without a tolerance. `exact_survey.py` also
provides exact polynomial certificates for all 84 paired records with changed
powers or numerical-skip status. These cover HH, AA and ZZ at both points; none
is a leading pinch. Live controls check representative polynomial results and
exact equivalence of the ZZ contraction with the unchanged rational integrand.

Run `make survey SURVEY_OUT=PATH NPROC=8` to regenerate the survey in a new
directory, or use `python3 survey.py --output PATH --workers 8`. The optional
`--resume` argument verifies and reuses completed files; it does not recalculate
them. `make test` checks the stored survey and live controls without regenerating
the full survey. These checks
do not establish completeness of momentum regions, integrated factorisation
or the regulated rapidity and overlap subtractions.

### Stored comparison

The 32 power jobs account for 1,939,824 region/draw/routing cases, or 969,912
paired identities. The leading class records, including powers, agree exactly:

| Process | Feynman, at each point | Axial n = 3p₁ + 2p₂, at each point |
|---|---:|---:|
| HH | 54 | 32 |
| AA | 52 | 32 |
| ZZ | 32 | 28 |

The full comparison retains 1,259 ancillary flag changes, 42 changes in
strictly positive AA powers and 42 evaluated-row/numerical-skip status changes.
All 84 power/status pairs have exact polynomial certificates at both points.
The complete HH and ZZ class tables agree. AA has two nonleading axial SPS
cells that change: K = soft, L = hard has (P₀, P₂) = (1,1) → (2,2), and
K = soft, L = hc2 has (1,1) → (1,3/2). These cells remain suppressed.
The extraction assumptions above apply to the complete class comparison.

Regenerate the discrepancy certificates with
`python3 exact_survey.py --results results/survey --output PATH --workers 4`.
This checks the ZZ polynomial contraction against the unchanged rational
integrand in 24 cases, then computes both points for all 84 paired records.
Use a new output file; the stored certificates are
`results/survey/power_difference_certificates.json.gz`.

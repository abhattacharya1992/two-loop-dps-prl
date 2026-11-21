# Item 1: hard exchanges between the two subprocesses

Programs and stored results for the hard-exchange argument in the PRL Supplemental Material. The test is exact and structural; no floating-point finite differences are used.

The claim checked is this. In every region where hard lines join H₁ and H₂ (a *bridge*), p₃ can be routed through hard lines only. All soft and collinear momenta are then independent of q, so the region is analytic in q at q = 0. Without a bridge, p₃ always crosses non-hard lines, which is the DPS case.

Python 3 with numpy and scipy. The scan programs of `checks/pinch_scan/` are imported unchanged (`graphs.py`, `power.py`, `reduced.py`, `lp_exact.py`, `labellings.py`, `power_zz.py`, `power_loops.py`). All arithmetic is exact (`fractions.Fraction`, integers). There are no floating-point tolerances in any assertion.

## Run

    make test        unit tests on the stored results, controls, skip detection         ~1 s
    make controls    negative controls (must fail) and the kinematic lemma                seconds
    make surfaces    every pinch labelling of the 54 graphs (results/surfaces.json)      ~4 min, 1 core
    make regions     every scanned region (results/regions.json)                         ~5 min, 2 cores
    make all         everything

`NPROC=n make surfaces regions` sets the number of processes. Each JSON file carries the SHA-256 of its content (field `sha256`, checked by `common.read_json`). The content is deterministic: no timings are stored, the Makefile fixes `PYTHONHASHSEED=0`, and repeated runs give the same SHA-256.

## Files

| file | content |
|---|---|
| `poly.py` | exact polynomials in t = λ^{1/2} and s (q → s q), Fraction coefficients |
| `bridge.py` | graph part: hard components, bridge, hard path H₂ → H₁, routing of p₃ on it, integer shift (α, β) of the loop momenta verified line by line, p₃ flux across the cut of a labelling without bridge |
| `surfaces.py` | part A: all 212 633 labellings that pass the one-vertex condition, the 4690 pinch labellings, their 4702 saturated forms (1254 distinct surfaces); bridge ⇔ SPS type; routing; hard lines off shell, with cases of n·p = 0 recorded instead of rejected; cut flux on DPS-type surfaces |
| `regions.py` | part B: all 136 152 scanned regions (54 graphs × 2 draws × 1242, plus 16 parametrisations × 2 × 63) in exact polynomials; rerouted momenta reproduce the region; lines off the path are s-independent; path lines hard with s-independent nonzero p² at t = 0; n·p s-independent; a routing through a non-hard line is rejected; DPS controls; numerators polynomial in q (exact finite differences) for HH, AA, ZZ, ghost and quark loops, three gauges |
| `controls.py` | four negative controls, each required to fail (see below) |
| `kinematics.py` | x(q²), y(q²) analytic at q = 0 for x₀ ≠ y₀ (exact Taylor recursion and mass-shell check; fails at threshold) |
| `test_item1.py` | coverage (54 graphs, every labelling, every region key, a numerator check for every hard path), content, controls, skip detection |
| `common.py` | path to the scan programs, coefficient draws, JSON with SHA-256, the independent list of region keys |

## Results (stored)

Part A (`results/surfaces.json`):
- 1254 distinct pinch surfaces: 1122 with a bridge, all SPS type; 132 without, all DPS type.
- The 4702 saturated pinch labellings split 4117 with a bridge and 585 without. The raw and saturated labellings agree on the bridge in every case.
- Every surface with a bridge gets an integer reroute.
- Every DPS-type surface has a cut of non-hard lines with p₃ flux +1 in all nine shifted routings.

Equal-mass results at (3/5, 2/5) are stored in
`results/equal_mass/{surfaces,regions}.json.gz` and verified by the root suite.
The 2,394 saturated labellings with a hard-path line satisfying n·p = 0
are recorded and do not cause an error. The original-point files remain
separate.

Part B (`results/regions.json`):
- 136 152 regions: 108 024 with a bridge, 28 128 without. 59 700 lie on a pinch surface (42 180 with a bridge, 17 520 DPS-type without).
- Among the bridge regions, 140 distinct (graph, path) pairs occur, with paths of 1–4 hard lines.
- In 95 908 bridge regions a routing through a non-hard line exists, and every one of them is rejected. The other 12 116 bridge regions have only hard lines.
- At the original point (3/7, 2/5), the scan records 140 hard-path cases with n·p vanishing at leading order. At (3/5, 2/5), the analogous region count is 13,254. These are axial-gauge diagnostics, not failures of the covariant-gauge hard-path argument. The 1,436 numerator checks agree at both points.
- DPS-type regions with K at the DPS scaling and L hard: in all 48, q enters a collinear denominator at leading power.
- 1436 numerator checks, all polynomial in q, with degrees 2–8.

## Negative controls (`controls.py`; each one raises `ControlError` if the test does not fail)

| control | configuration | required failure |
|---|---|---|
| `dps_region` | k\|r, K = dps, L hard, the first DPS-type routing | no hard path (`NoHardPath`); the stored routing fails the routing test; q in the leading coefficient of r₁²; flux +1 in nine routings |
| `collinear_routing` | H1\|H2, K = dps, L hard, routing (1,1,1): SPS type, r and r̄ collinear | p₃ through r fails the routing test; the route through hard lines passes |
| `fake_bridge` | the DPS region with k₁, k̄ relabelled hard | the graph part finds a path; the momentum part rejects it (k₁ on shell at t = 0) |
| `not_polynomial` | 1/p² of the path line ℓ in H1\|H2 | the 7th finite difference is nonzero |

## Not covered here

- Pointwise powers P are not recomputed by item 1. The statement holds for every P, so P plays no part in it. The separate momentum-space survey reports λ⁰ for individual Feynman-gauge graphs. Its historical `classes_*.json` and `cross_exchange.json` summaries belong to that survey and are not shipped; the rerun power and class tables at both kinematic points are in `../results/survey/`.
- Soft attachments to effective vertices (item 2).
- Glauber and soft exchanges between the subprocesses without a hard bridge (DPS type).
- Completeness of the region list. The argument does not need it, but the enumeration covers only the scanned regions and the pinch labellings.

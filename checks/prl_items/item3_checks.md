# What the tests establish

`make test` in this directory runs the census, item 1, item 2 and the original/equal-mass comparison and survey in separate processes: 89 unit tests. `run_tests.py` passes a part only if every command exits with 0, unittest reports exactly the expected number of tests (19, 18, 20, 8, 24), and nothing is skipped or marked as an expected failure. The exact tests use integers, `Fraction` and Gaussian rationals without floating-point tolerances. Stored JSON files are checked against their SHA-256. `make all` regenerates original-point results, then tests the separately stored equal-mass results without regenerating them.

| part | tests | establishes | does not establish |
|---|---|---|---|
| **Census** | 2 | 48 numbers (listed in `census.py`), checked against the generators and/or the stored results. Among them: 54 graphs, 19 ZZ graphs, 136 152 region keys, 1254 pinch surfaces (1122 SPS, 132 DPS), 1436 item-1 numerator checks, and item 2's 56 surfaces, 80 configurations and 7680 graph powers. The scan census, item 1 and item 2 use one graph list. | Completeness of the graph or region lists; the census only detects a change. A re-enumeration of the labellings (`make -C item1 surfaces`). |
| Census controls, runner | 17 | The census fails when a graph or region is added or dropped, an item-2 scaling or gauge changes, a stored count changes, an unpinned count appears, or a pinned count loses its source. A part fails on a missing, skipped or failing test. | — |
| **Item 1** coverage | 4 | The stored results hold all 54 graphs, every labelling and surface of the scan census, and every region key. They hold a numerator check for every hard path: HH and AA in Feynman, axial n = p₁+p₂ and axial n = 3p₁+2p₂ gauges, and ZZ in the same gauges for every path in a ZZ graph. | Covariant ξ ≠ 1 and light-cone gauges. Path-by-path coverage of the ghost- and quark-loop variants, which the census pins only by count. |
| Item 1 content | 5 | The stored results contain no failures. A bridge occurs if and only if the surface is SPS type, on all 1254 surfaces. Every non-hard routing in a bridge region was rejected. At the original point the hard-path checks record cases where n·p vanishes at leading order. At the equal-mass point additional axial-gauge path cases have n·p = 0, and are recorded rather than rejected. Every numerator is polynomial in q. With the checks inside `regions.py` (stored without failures), each scanned bridge region is analytic in p_T at p_T = 0, at the integrand level. | That the stored files come from the current code (`make -C item1 all`, ~15 min). Regions outside the scanned list and the pinch labellings. Integrals. |
| Item 1 controls and skip detection | 9, live | Four controls fail as required: a DPS region, a collinear routing, a fake bridge, a non-polynomial numerator. A DPS region has no hard path. A missing, duplicated or foreign region is rejected. | — |
| **Item 2** stored | 6 | `power.json` holds all 80 configurations with every jet end, routing and graph. `run_power.verify`, re-applied to the stored powers, finds no failure. K + G = full, Σ_F K = R-term and K(eik) = 0 hold exactly in every record with a Grammer–Yennie split. At the soft scaling, single effective-vertex graphs are leading only in Feynman and covariant ξ = 3 gauges. All 56 surfaces are matched. | That `power.json` comes from the current code (`make -C item2 power`, ~90 min). Powers beyond two coefficient draws and one kinematic point (assumption A2), or for integrals (A1). Two loops in axial n = 3p₁+2p₂. The leading same-jet exchange outside Feynman gauge, which is not asserted to cancel here. |
| Item 2 rules, colour, scaleless | 5, live | Every vertex follows from the Lagrangian. W1–W9 hold at a fresh sample. The structure constants obey antisymmetry and Jacobi. su(2) and so(5) give the same colour ratios. In the 20 same-subsystem graphs, ℓ is confined to its subsystem. | That scaleless integrals vanish (A5). |
| Item 2 controls and skip detection | 4, live | Eight controls fail: wrong colour or Lorentz structure, wrong sign of A g g g, symmetric colour, contact or tip dropped, and the two-loop versions. A missing configuration, jet end or graph is detected. | — |
| **ZZ** | 5 | No ZZ graph has a gluon at H₁, H₂, T₁, T₂, a₁ or a₂. With off-shell quarks and no contact term, ℓ·(F_k + F_r) = −[Γ S(k+ℓ) k̸ + r̸ S(−(r+ℓ)) Γ] tᵃ exactly. The remainder vanishes on on-shell spinors. Three controls fail: octet colour, a fictitious contact term, the wrong momentum sign in S. | ZZ two-loop soft integrands, which are not evaluated. |

**Equal-mass data.** Eight additional tests compare the original point (3/7, 2/5) with (3/5, 2/5). They verify the stored SHA-256, all 1,254 pinch surfaces and 1,436 numerator records, the 140 hard paths, and every one of the 80 item-2 records with execution times ignored. The Feynman-gauge off-shell routing has 32 summed records and 128 individual graph powers at each point, all suppressed. Two negative controls introduce a leading term and require the verifier to reject it. This does not establish region completeness, integrated factorisation or the rapidity subtractions. These data are checked, not regenerated, by `make test`.

**Gauges and processes.**
- **Item 1:** Feynman, axial n = p₁+p₂ and axial n = 3p₁+2p₂; HH, AA and ZZ.
- **Item 2 at two loops:** Feynman, covariant ξ = 3, axial n = p₁+p₂ and light-cone n = (5,3,4,0); HH and AA.
- **Item 2 at tree level:** the same four gauges plus ξ = −1/2 and axial n = 3p₁+2p₂; HH, AA, and ZZ at the Z vertex.

**Not in the suite.** The historical survey's test harness and Makefile are not released in `checks/pinch_scan/`. Its original pointwise power valuation uses floating logarithms, and two of its historical tests used floating comparisons. The released suite does not claim those tests. Items 1 and 2 use only exact outputs of the scan programs (graphs, region momenta, labellings, exact linear programmes, exact numerators). The scan census enters through `labellings.json`, which item 1 reproduces exactly; the census asserts the agreement.

**Two-point momentum-space survey.** Twenty-four tests check rational point
binding, exact gauge vectors, checksums, complete region accounting, class
summaries and every recorded comparison. Mutation controls detect missing,
duplicated or changed rows and classes, including arbitrarily small rational
power changes. All 84 paired records with changed powers or numerical-skip status have exact
polynomial certificates at both points, including ZZ; none is a leading pinch.
The live checks include representative certificates and exact equivalence of
the polynomial ZZ contraction with the unchanged rational integrand.
The unchanged survey's numerical power extraction and finite-evaluation flags
remain explicit assumptions; exact comparison of stored records does not
certify their extraction. The full data and comparison are in `results/survey/`.

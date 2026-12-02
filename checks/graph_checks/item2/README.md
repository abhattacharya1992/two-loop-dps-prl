# Item 2: soft gluons at the effective vertices (Ward identity)

These programs and stored results support the effective-vertex Ward-identity argument in the PRL Supplemental Material.

**What is checked.** We check whether the sum of all soft-gluon
attachments to a hard subprocess reduces to the corresponding
eikonal coupling at leading power. The attachments include those
to the two incoming partons, the effective three-gluon Higgs
vertex, and the diagram in which the two partons first join
at a QCD three-gluon vertex. We verify the Ward identities
analytically and check the leading-power behaviour of the
two-loop diagrams using exact arithmetic at selected kinematic
points, for both scalar and pseudoscalar production.

**Requirements.** Python 3 with numpy; scipy is needed for the scan programs of `checks/pinch_scan`. Those programs (`power.py`, `graphs.py`, `labellings.py`, `reduced.py`, `lp_exact.py`) are imported unchanged, as is `poly.py` of `checks/graph_checks/item1`; `poly.py` here is a symlink to it. All arithmetic is exact, with integers, `Fraction` and Gaussian rationals. No assertion uses a floating-point tolerance.

## Run

    make test       unit tests: stored results complete and correct, rules, Ward identities, colour,
                    the scaleless class, controls, skip detection                         ~1 min
    make rules      vertices from the Lagrangian; Ward identities W1-W9 (results/ward.json)   ~3 min
    make controls   negative controls, each must fail (results/controls.json)             seconds
    make zz         g g -> Z Z: Ward identity at the Z vertex, with controls (results/zz_ward.json)   seconds
    make coverage   DPS pinch surfaces with a soft line at an effective vertex            ~2 min, 2 cores
    make power      two-loop integrands (results/power.json)                              ~90 min, 2 cores
    make tables     results/tables.md, the tables of the note
    make all        everything

`python3 run_power.py --reverify results/power.json` re-applies the assertions of `run_power.verify` to the
stored integrand powers without recomputing them, and rewrites the failure list and the SHA-256.

Each JSON file carries the SHA-256 of its content (`common2.read_json` verifies it).
The original-point files have no timing fields. The equal-mass result
contains historical timings; the two-point comparison ignores that metadata.

## Files

| file | content |
|---|---|
| `rules.py` | closed-form Feynman rules (QCD, H g g, H g g g, A g g, A g g g), propagators in the gauges, su(2) and so(5) structure constants with checks |
| `lagrangian.py` | brute-force derivation of every vertex from L_YM, L_H, L_A with plane waves and Gaussian rationals; also A g g g g = 0 |
| `ward.py` | W1 transversality; W2 effective-vertex Ward identity; W3 QCD vertex; W4 Π D V₂ = V₂; W5 soft far-end identity with the remainder R (general and written out); W6 collinear identities; W7 k_α r_β F = 0; W8 splitting; W9 eikonal far end. Checked for H and A, su(2) and so(5), six gauges |
| `diagrams.py` | two-loop integrands of the DPS box with one soft gluon (src → dst), with colour; region momenta as polynomials in u = λ; exact numerators by evaluation at integers and exact interpolation; exact powers of single graphs and of sums; Grammer–Yennie K/G split; eikonal and remainder vertices; polarisation sectors |
| `coverage.py` | all labellings of the 54 graphs; the 56 DPS-type saturated labellings with a soft line at H₁ or H₂, each matched by an isomorphism of labelled graphs to a diagram of the class |
| `run_power.py` | 80 configurations (2 draws × 4 gauges × H, A × 5 soft-type scalings): graph-by-graph powers, sums minus eikonal, K/G split with exact identities, R-term, double sums, sectors; the claims are asserted (`verify`) |
| `controls.py` | eight negative controls: wrong colour or Lorentz structure of the effective vertex, symmetric colour, contact or tip dropped, two-loop sums without the contact or with the wrong sign of A g g g |
| `zz_ward.py` | g g → Z Z, which has no effective vertex: the tree-level Ward identity of a soft gluon on the quark lines k, r at the Z vertex, ℓ·(F_k + F_r) = −[Γ S(k+ℓ) k̸ + r̸ S(−(r+ℓ)) Γ] t^a, exact with 4×4 Dirac matrices; vanishing of the remainder on on-shell spinors; three controls (octet colour, a fictitious contact term, wrong propagator sign) |
| `tables.py` | markdown tables for the note from the stored results |
| `test_item2.py` | unit tests (see Run) |
| `common2.py` | paths, JSON with SHA-256 |

## Gauges

| name | propagator numerator |
|---|---|
| Feynman | g |
| covariant ξ = 3 | g − (1−ξ) p p / p² |
| axial n = p₁ + p₂ | g − (n p + p n)/(n·p) + n² p p/(n·p)² |
| light-cone n = (5,3,4,0) | the same with n² = 0 |

`ward.py` also uses covariant ξ = −1/2 and axial n = 3p₁ + 2p₂.

## Results

`results/*.json` hold the original-point results; `results/equal_mass/power.json`
holds the second point (3/5, 2/5), computed separately with the same programs.
The T7 suite compares the stored powers without recalculating the 80 configurations.
`results/tables.md` has the tables used in the note. In summary:

**Rules and identities.**
- All vertices agree with the Lagrangian.
- W1–W9 hold exactly in every case.

**Coverage.** All 56 DPS-type surfaces with a soft line at an effective vertex are matched to diagrams of the class.

**Two loops at the soft scaling.** For every jet end whose region keeps the far-end lines at the DPS scaling:
- The far-end sum minus the eikonal far end is suppressed (P ≥ 1), in all four gauges, for H and A.
- K + G = full holds exactly graph by graph.
- Σ_F K = R-term holds exactly, P(R-term) ≥ 1, and the K part of the eikonal far end is exactly 0.
- Σ_F G − eik_G is suppressed.
- In the (S, S) sector, contact + tip = 0 exactly.
- Single graphs with a soft line at an effective vertex are leading only in Feynman and covariant gauges.

Now take a jet end at a splitting, in the routing where the soft momentum flows through a far-end daughter (which is then off its DPS shell):
- Contact + tip is suppressed.
- Every graph except the attachment to that daughter itself is suppressed.
- That attachment is a same-jet exchange without an effective vertex. It can be leading outside Feynman gauge, where its cancellation is not claimed by this check. In Feynman gauge, the stronger verifier requires every graph and the full sum minus eikonal to have P >= 1 for this routing. Both checked points pass.

**Other scalings** (ultrasoft, Glauber, hybrids). Every single graph with the soft line at an effective vertex is suppressed.

**ZZ.** None of the 19 ZZ graphs has a gluon at a hard vertex. The tree-level identity at the Z vertex holds exactly (36 off-shell cases), with no contact term; its three controls fail.

**Controls.** Each control fails as required.

## Not covered

- Ghost loops for soft exchanges between the two daughters of one splitting. These do not touch an effective vertex.
- The rapidity regulator and zero-bin subtraction.
- More than one soft gluon.
- ZZ at two loops: the soft-gluon integrands of the quark loop are not evaluated; only the tree-level identity is checked.
- The scaleless class beyond the structural check that ℓ is confined to one subsystem.

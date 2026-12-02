# Analytical region calculations

The Supplement distinguishes the calculated contributions from the complete renormalised endpoint subtraction, which is not established. These sources are from the frozen calculation records of 29–30 November 2026. The mathematical reports preserve their original conventions, limitations and attribution. In particular, no wholly unexposed blind derivation is claimed. The reports are technical calculation records rather than additional manuscript versions.

- `static_overlaps/`: static residues and regulated longitudinal exchange model.
- `shifted_glauber/`: shifted pole currents, exact finite causal widths, dimensionally continued gluon and quark tensors, transverse convolution and ordered region identities.
- `soft_currents/`: homogeneous hard currents, formal dimensional Clifford identities, causal grouping and scalar same-hard contact and tadpole cancellations.
- `scalar_gluon/`: scalar source and hard tensor bubble, restricted current comparison, Ward identities and longitudinal infinity checks. The physical bubble symmetry factor is one half. The fixed-subloop limit is not uniform in the outer integral.
- `complementary/`: vector quark and pseudoscalar longitudinal masters, transverse soft overlap, reduced soft quark contribution, pseudoscalar contact cancellation, axial tensor and separate triangle analyticity. Its convention definition does not imply complete scalar/complementary scheme agreement.

Run `python checks/analytic_regions/run_all.py --output /absolute/new/path` from the root, or `make test`. All checks run in fresh scratch directories. The scalar and complementary proofs and conventions are supplied with their code. Passing the checks does not assign a value to uncomputed terms. Full amplitude comparisons are retained separately under `checks/virtual_interference/` and the process directories.

The earlier eight-command suite can also be run with `python checks/analytic_regions/run_checks.py --output /absolute/new/path`. It validates the exact reported counts and uses a fixed Python hash seed; the symbolic contact calculation has a longer timeout. The additional endpoint runner preserves all assertions. Source checksums are recorded by the runners. The original research archive remains separate from this repository.

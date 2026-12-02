# Finite virtual interference near the DPS limit

This analysis compares the analytic two-loop DPS terms with the complete stored
finite two-loop amplitudes in the corresponding sector of gg -> HH, AA and ZZ.
No coefficients are fitted to the two-loop data. The program reads the existing
point files, constructs the three approximations and evaluates the complex
interferences. It does not regenerate the amplitudes.

## Run

From the repository root:

```sh
python checks/virtual_interference/dps_virtual.py \
    --repo . --out checks/virtual_interference/data
python checks/virtual_interference/check_reference.py \
    checks/virtual_interference/data/virtual_interference.csv
python checks/virtual_interference/check_residuals.py \
    checks/virtual_interference/data
```

The second command checks selected numerical ratios from the archive at commit
`bc8d7f3`. It assumes the default colour factors and the three processes. It is a
regression check of this calculation, not an independent derivation or validation
of the published amplitude inputs. If the archive or formula changes, investigate
any difference before changing the reference numbers.

Options: `--process hh|aa|zz|all`, `--nc 3`, `--nf 5`, `--alpha-s 0.10`,
`--mh 125`, `--ma 125`, `--mz 91.1876`, and `--extra` (additional HH and ZZ
blind-test scans). The masses are in GeV; they convert the dimensionless stored
kinematics into physical units. The pseudoscalar mass is an illustrative choice.
All ratios of unscaled virtual terms are independent of this overall mass
conversion. The fixed coupling is illustrative and only affects the columns
normalised to the Born term that include the coupling expansion factor.

## Inputs

Default paths relative to the repository root:

| Process | Directory | Records read |
|---|---|---|
| HH | `calculations/hh/hh_two_loop/points/` | `g[12]_*.json` |
| AA | `common/dps/points_aa/` | `aa_g[12]_*.json` |
| ZZ | `calculations/zz/points/` | `zz_b*.json` |
| ZZ | `calculations/zz/points_wide/` | `zzw_b*.json` |

`--extra` also reads `calculations/r0/data/points_hh/g[12]_*.json` and
`calculations/r0/data/points_zz/zz_b*.json`. The endpoint scans, fixed-split controls,
FORM comparison records, fitted coefficients, and threshold-series data are not
used. At duplicate kinematics the highest-precision point is selected. The
program fails if a required directory is empty, a pair of scalar components is
incomplete, the helicity set is incomplete, or the logarithm convention disagrees.
The arithmetic after loading the archived numbers uses 50 decimal digits.

Required fields: `beta` (fraction string), `pT2`, `G` (real, imaginary pair),
`dps`, and `delta_exp` for forward scans or `j` for wide scans. The mass unit is
one; `pT2` means pT^2/m^2. HH and AA also require `gauge` (1 or 2). The HH colour
monomials in `A` have scale entries `-1`, `0`, `1`; the AA `A` monomials have
complex pairs directly, and `A1` contains the one-loop `N` and `Nf` coefficients.
ZZ `M` contains all 36 helicity entries, each with `1l`, `2l_CF` and `2l_CA`.
Complex quantities are read as decimal strings, not rounded to binary floats.

## Normalisation and scope

The stored kinematics are equal mass, fixed beta; x=(1+beta)/2, s/m^2=1/[x(1-x)].
The logarithm in the files is G=log(pT/Q_g)+i*pi/2, with Q_g^2=m^4/s. In mass
units it is (log[(s/m^2)(pT^2/m^2)]+i*pi)/2. For ZZ the conversion from the quark
kernel scale Q_* to this common logarithm is included explicitly. pT is the
transverse momentum of an individual outgoing boson in the two-body kinematics,
not the transverse momentum of the pair or a jet veto variable.

* HH: class-B effective-vertex amplitudes, amplitudes after Catani's IR subtraction, at mu_R=m_H.
  The four colour monomials are summed with Nc^2, Nc*nf, nf/Nc and nf^2. The
  two-loop value is the entry at L=log(m_H^2/mu_R^2)=0. The tree components are
  constructed analytically, with the spin-0 value -i*s/2 and the spin-2 value
  i*pT^2*s*(s-2)/(4*(1+s*pT^2)) in mass units. The tree is independently checked
  against the L^2 coefficient of the two-loop records. The exact one-loop HH
  amplitude is not stored directly; the linear scale coefficient determines it
  only up to a tree-proportional term unless the additional scale coefficient is
  supplied. No exact HH one-loop amplitude is inferred from a fit here.
* AA: Type-II effective-vertex amplitudes, amplitudes after Catani's IR subtraction, at mu_R=m_A.
  The same colour sum and spin-2 tree apply; the spin-0 tree is +i*s/2. The stored
  two-loop record already incorporates the file/64 normalisation. Do NOT divide
  by 64 again. The exact one-loop amplitude is read from `A1`. The pseudoscalar
  hard-function constant and opposite-helicity rational matching sign are kept.
* ZZ: continuum massless-quark-loop amplitudes, amplitudes in the qT subtraction scheme, at mu^2=s.
  The two-loop colour sum is CF*M_CF+CA*M_CA. The archive uses alpha_s/(2*pi)
  per loop, not a_s=alpha_s/(4*pi). The two-loop DPS predictions include the
  required factor 1/2 relative to the one-loop normalisations and the finite
  conversion from minimal subtraction. All 36 helicities enter the reference
  sum, including the 28 without a leading-power DPS term in this projection.
  The eight DPS helicities are assigned their analytic one-loop coefficients.

The scalar spin components each have multiplicity two. The helicity CSV uses
common-phase-stripped values for the scalar processes, which are sufficient for
these interferences. Overall couplings, colour multiplicities and initial-state
averages are stripped; they cancel in each ratio. Absolute amplitude norms
cannot be compared between processes.

## Quantities calculated

Write V(A)=2 Re sum_h R_h^* A_h, where R is the exact reference amplitude:

* ZZ: R=M^(1), A=M^(2)_fin (loop-induced Born).
* HH/AA: R=M^(0), A=M^(2)_fin (tree-induced effective-vertex sector).

The two-loop approximation variants use the same reference amplitude at every
point:

1. `logs`: the two highest logarithms in each projection (cubic and quadratic
   for spin 0, quadratic and linear for spin 2), expressed in the stored G
   variable after the logarithm-scale conversion. The numerical comparison
   with this truncation is specific to that convention.
2. `no_r0`: includes the lower logarithmic/constant term from hard matching,
   evolution, Fourier transformation and finite subtraction conversion, but
   sets the finite **kernel** matching r0 to zero. This is a diagnostic
   truncation, not a different physical theory or a claimed historical result.
3. `dps`: the complete analytic leading-power DPS term of the Letter and
   Supplement, including r0. The analytic spin-0 constant from regular
   scattering is not included. Non-DPS helicities are set to zero in the
   approximation only, not in the full reference sum.

For each variant X, the code reports V_X/V_full, |V_X-V_full|/|V_full| and the
relative two-loop amplitude norm error. These are different diagnostics. An
interference is signed, so a ratio may exceed one or be negative. It is not a
probability or a uniquely defined fraction of a cross section. Near a zero of
the reference interference the relative ratio is unstable; inspect the signed
values and Born-normalised difference instead.

For AA, the code also evaluates the finite virtual combination at relative
order a_s^2 within Type II: V_full + sum_h |M_h^(1)|^2, and substitutes the DPS
variants for the two-loop term while keeping the one-loop-squared term exact.
For HH this quantity is intentionally left blank. It is not legitimate to
substitute the ZZ one-loop–two-loop interference for the HH or AA tree–two-loop
interference at the corresponding perturbative order.

## Outputs

The program writes the three output files in the specified output directory
(overwriting them if present); it does not modify any
stored input files or manuscript sources.

* `virtual_interference.csv`: one row per process, scan and kinematic point.
  `ratio_logs`, `ratio_no_r0`, `ratio_dps` are signed ratios; multiply by 100 to
  quote percentages. `rel_error_*` are absolute relative interference errors;
  `amp_rel_error_*` are relative Euclidean norms of two-loop amplitude errors.
  `scaled_V_*_over_Born` includes the fixed expansion factor alpha_s/(2*pi) for
  ZZ or (alpha_s/(4*pi))^2 for HH/AA, divided by the reference norm.
  `scaled_delta_*_over_Born` is the signed difference between the approximation
  and full interference, with the same normalisation. `NNLO_virtual_*` and
  their ratios/errors are populated for AA only. Blank entries mean unavailable
  or undefined, not zero. The `scan`, `index_kind` and `index` columns identify
  the source point. `inputs` lists the exact relative filenames used.
* `helicities.csv`: complex reference, exact and approximate two-loop amplitudes,
  per-helicity interference and relative amplitude error. AA also has exact
  one-loop values. The scalar rows include both helicity multiplicities.
* `metadata.json`: git HEAD if available, colour factors, masses, coupling,
  working precision, selected scans and SHA-256 hashes of every selected input.
  CSV numbers are printed with 18 significant digits, sufficient for these
  diagnostics, not a replacement for the arbitrary-precision amplitude archive.

## Benchmark numbers to check

For Nc=3 and nf=5, representative points of the pinned archive give the
following signed ratios (percent):

| Process | beta | scan/index | pT (GeV) | logs | no_r0 | dps |
|---|---:|---|---:|---:|---:|---:|
| HH | 1/2 | forward/4 | 0.88387 | 25.5911 | 84.5736 | 83.1010 |
| AA | 1/2 | forward/4 | 0.88387 | 28.2024 | 83.1193 | 81.5113 |
| ZZ | 1/4 | wide/3 | 4.18688 | 36.5765 | 81.5314 | 89.9465 |
| ZZ | 1/2 | wide/4 | 5.26472 | 30.9097 | 84.8034 | 90.4435 |
| ZZ | 2/3 | wide/5 | 4.58649 | 29.9727 | 88.1592 | 89.3440 |

The broader ZZ angular archive permits benchmarks at several GeV; the HH/AA
forward archive is narrower. The scalar tree amplitudes also select a different
phase of the two-loop amplitude. Thus one should not expect the finite matching
to improve the interference in every channel, especially in the presence of
omitted regular terms. A comparison of all three channels avoids selecting only
the most favourable example. Use the actual output of the local regression-tested
run for manuscript numbers.

## Limitations

These results are finite virtual, partonic, scheme-dependent diagnostics within
the particular amplitude sectors of the manuscript. They are not predictions
for a total or differential LHC cross section, improvements to experimental or
perturbative uncertainties, or measurements of speed-up. The HH/AA results
exclude other effective-operator classes, their interferences, Wilson-coefficient
corrections and full finite-mass effects; the ZZ result excludes massive-quark
and other contributions outside the stored massless-quark sector. No real
radiation, PDF convolution, subtraction counterevents, scale-variation envelope,
phase-space integration, decays, cuts, or resummation is performed. A large local
virtual contribution does not establish a large integrated effect. At very small
pT the fixed-order expansion itself need not converge well.

For another equal-mass process or subtraction scheme, supply the appropriate
exact amplitudes, reference and analytic DPS predictions in a common convention.
The functions `interference`, `amplitude_error` and `compare` are reusable on
any matching dictionaries of complex helicity amplitudes. The process adapters
and kernel functions are specific to the stated HH, AA and ZZ cases; they do not
infer a new process's splitting channels, hard factors, colour decomposition,
subtraction conversion or helicity conventions automatically. Unequal masses
are not supported by these adapters.

## Development check

The program was spot-tested on the actual numerical entries retrieved from the
pinned archive (HH and AA at beta=1/2, delta=10^-4; ZZ at beta=1/2, j=4),
transcribed to roughly 24 decimal digits for the test. These reproduced the
reported ratios. The complete archive has not been mounted and run in the
development environment; the local run and regression command above are the
required checks before using the results in the manuscript.

## Residual check of Sec. S9 of the Supplement

`check_residuals.py` reads `checks/virtual_interference/data/helicities.csv`, written by
`dps_virtual.py`, and tests the complex amplitudes of all three processes without
fits. Only forward scans are used. The test includes both scalar helicity
multiplicities and all eight DPS helicities of ZZ. It does not test non-DPS ZZ
helicities, wide-angle accuracy or unequal masses.

For each velocity and helicity, let `D = exact - dps` and `D_no = exact - no_r0`.
For nu=0 the program compares the slopes in Re G between the last two consecutive
points; for |nu|=2 it compares the residuals at the last point. The reported ratio
is `abs(D slope)/abs(D_no slope)` or `abs(D)/abs(D_no)`. The logarithmic-scale
shift for ZZ cancels in the difference at fixed beta.

The program writes `residual_checks.csv`, with the complex slope or endpoint
residual with and without r0, the ratio and the pass or fail status, and
`residual_numbers.tex`, which defines `\resRatioMax`, the largest ratio rounded
upwards to two significant digits. The macro file is written only if every test
passes. `manuscript/make_tables.py` reads `residual_checks.csv`, stops
if any test failed or if `residual_numbers.tex` disagrees with it, and writes
`\resRatioMax` into `numbers.tex`. `--limit` sets the numerical regression
tolerance (default 1e-7); it is not the reported scientific bound. `--digits` sets
the working precision (default 50, at least 30). These are finite-sample checks,
not bounds at all pT or independent amplitude calculations.

### Recorded run

`metadata.json` identifies commit `9fd54dc980217468dc58121c3ba78d043a757f80`,
Nc=3, nf=5 and 50-digit working precision. The SHA-256 hashes of all 179 input
files listed there agree with the files of this release. The run processed 115
kinematic points and 2092 helicity entries; all 12 reference points pass. The
residual checks pass for HH (12/12), AA (20/20) and ZZ (24/24), including parity
partners, with largest ratio 2.06060954253e-8. The output is identical at 50 and
100 working digits. The CSV stores 18 significant digits, so this comparison
checks the postprocessing arithmetic only, not the amplitude precision.

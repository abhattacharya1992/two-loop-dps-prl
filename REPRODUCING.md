# Reproduction

Run from a committed checkout of this repository. Python 3.12 on Linux is the reference environment. The default reproduction uses included evaluated amplitude samples and Laurent coefficients; it does not download or recompute all published two-loop amplitudes.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-pinned.txt
sudo apt-get update
sudo apt-get install -y --no-install-recommends \
  make g++ pkg-config git texlive-latex-base texlive-latex-recommended \
  texlive-latex-extra texlive-pictures texlive-publishers texlive-science \
  texlive-plain-generic texlive-fonts-recommended lmodern poppler-utils libginac-dev
make reproduce PY=python
```

The two PDFs are `manuscript/letter.pdf` and `manuscript/supplement.pdf`; the archive is in `manuscript/release/`. The build checks references, manuscript language and the estimated APS length. The archive is independently compiled. Its ancillary record identifies the committed source.

## Individual operations

```sh
make test PY=python
make build PY=python
make archive PY=python
```

The analytical runner records its execution in a fresh output directory. Set `DPS_CHECK_OUTPUT` to a new absolute directory to retain results at a specified location. The symbolic tensor calculations can take substantially longer than the stored-data tests. The runner does not turn a timeout or an unsuccessful check into a pass. On slower systems the scalar diagnostic (`diagnostic/derive_open.py`, 600 s) or the complementary suite (10,800 s) may exceed its wall-clock limit. Inspect the saved logs and rerun in the reference environment rather than interpreting a timeout as an identity failure or a successful check. The final scientific snapshot completed all seven analytical groups in the [public reference run](https://github.com/abhattacharya1992/two-loop-dps-prl/actions/runs/47006136503). See `checks/analytic_regions/README.md`.

The fit-free amplitude comparisons are reproduced separately with:

```sh
out=$(mktemp -d)
python checks/virtual_interference/dps_virtual.py --repo . --out "$out"
python checks/virtual_interference/check_residuals.py "$out"
```

All 56 checks must pass. The manuscript generator uses the retained `checks/virtual_interference/data/residual_checks.csv` and its corresponding macro. The original amplitude samples, Laurent coefficients and precision records are retained. The original path strings in scientific provenance records identify the historical source, not a requirement for another repository checkout.

## Expensive fresh evaluations

The default reproduction uses included data. For fresh amplitude evaluation, the following separate procedures require external published expressions or substantial computing time:

- HH: `make -C calculations/hh fetch` and `make -C calculations/hh test-full`; see its README for scan commands.
- ZZ: follow `calculations/zz/README.md` for VVamp inputs, then use `inputs`, `build`, `checks`, `scan` and `analyse` targets.
- AA: follow `common/dps/README.md` for the published amplitude inputs, then `make -C common/dps aa-scan`.
- Finite matching: `make -C calculations/r0/theory quarks` and `make -C calculations/r0/theory gluons` recompute the Laurent coefficients from included region integrands. These calculations can take hours. Region-sector caches regenerate on demand; no previous branch or cache archive is required.

The analytic checks concern the particular tensor identities, overlap integrals and regulator prescriptions described in the Supplement. Neither those checks nor agreement with complete amplitudes is a proof of complete two-loop factorisation. The original endpoint contributions not evaluated remain unassigned.

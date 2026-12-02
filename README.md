# Double parton scattering singularities in two-loop gluon-fusion amplitudes

Code and data accompanying the Letter and Supplemental Material by Arunima Bhattacharya. The calculation gives two-loop DPS kernel predictions, analytic finite matching for gluon and quark splittings and comparisons with complete HH, AA and massless-quark ZZ amplitudes. The specified soft and Glauber region cancellations are derived and checked. The complete renormalised internal endpoint subtraction is not established; the amplitude comparisons test the net effect of the contributions not evaluated analytically.

| Directory | Contents |
|---|---|
| `manuscript/` | Letter, Supplement, figures, table generators and arXiv packaging |
| `calculations/` | HH and ZZ evaluations, finite matching (`r0/`), kernel, unequal masses and planar N=4 checks |
| `common/` | Shared amplitude and pseudoscalar evaluation code and AA samples |
| `checks/` | Analytic region calculations, graph and pinch checks, amplitude comparisons and independent tests |

Use Python 3.12, GNU Make and a TeX installation with REVTeX 4.2. Install the pinned Python dependencies and run:

```sh
python -m pip install -r requirements-pinned.txt
make reproduce
```

`make test` runs the scientific and analytic tests. `make build` regenerates the figures and tables and compiles both manuscripts. `make archive` creates and independently compiles the arXiv source archive. The included amplitude samples are sufficient for reproducing the stored-data comparisons. Fresh evaluations of the original published amplitudes need separate inputs. See [REPRODUCING.md](REPRODUCING.md) for dependencies, commands and limitations, and [the analytic calculation guide](checks/analytic_regions/README.md) for the scope and provenance of the additional region calculations.

Citation and licence: [CITATION.cff](CITATION.cff), [LICENSE](LICENSE).

# Figures

The Letter uses `dps_diagram.pdf` (Fig. 1) and `three_process_comparison.pdf` (Fig. 2). Both are generated, not tracked.

- `dps_diagram.tex` and `dps_diagram_tikz.tex` are the retained sources of Fig. 1.
- `manuscript/make_figure.py` builds the diagram and calls `calculations/generators/make_figure.py` for plots based on the stored results.
- `fit_windows.pdf` and `zz_prediction.pdf` are generated diagnostic plots; they are not included in the current manuscripts.

From the repository root:

```sh
make -C manuscript figure
```

For the additional forward-approach and ZZ-coefficient diagnostic plots, run `make -C manuscript figure-diagnostics`.

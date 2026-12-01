# Reproducible post-processing

Install dependencies with `python -m pip install -r analysis/requirements.txt` from the repository root.

## Raw production measurements

```bash
python analysis/analyze_series.py Results/Series_EXAMPLE.dat --block-size 256 --output analysis_output
```

Replace the placeholder with an actual production file. The script validates the 22-column format and the signed products, estimates each observable as sum(s O)/sum(s), and computes a delete-one-contiguous-block jackknife standard error. It writes JSON, CSV, trace/sign plots and a block-size diagnostic plot. Trailing incomplete blocks are dropped consistently. Select a block size from error stabilization and autocorrelation diagnostics, not the default alone. For the ratio, autocorrelation is estimated from the linearized influence series s(O - ratio), using a positive-pair truncation; the effective sample size is an approximate diagnostic only. Time units are saved measurements, not sweeps. Small or unstable sign denominators are flagged. An absent error is not zero uncertainty.

The script estimates only the stored observables. In particular q and q squared do not determine the full topological susceptibility without the explicit derivative term. These diagnostics do not establish thermalization or physical correctness. Data from different runs are not pooled automatically.

## Historical figure preview

```bash
python analysis/plot_preview.py --output preview
```

This independently redraws the rounded CSV included in the repository. It does not rerun the thesis simulations, recover omitted error bars, or recreate the original SVGs pixel for pixel.

## Tests

```bash
python -m unittest discover -s tests -v
```

Tests exercise analytical signed ratios, jackknife errors, singular denominators, correlation diagnostics and file validation. The analysis workflow also regenerates preview plots.

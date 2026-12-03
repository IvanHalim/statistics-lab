# Validation report — Statistics Lab 1.0.0

Validation date: **2026-12-03**. This report records actual execution, not inferred
success from file presence. All work was local; no GitHub repository was changed.

## Results

| Check | Actual result | Evidence |
|---|---|---|
| Statistical and input-contract tests | **78 passed, 0 failed** | `reports/test-results.txt` |
| Notebook execution | **15/15 passed; 55/55 code cells** | `reports/notebook_execution.json` and saved notebook outputs |
| Plain R lesson scripts | **15/15 passed in fresh R sessions** | `reports/plain_r_execution.json` |
| Source/notebook/script consistency | **Passed exact source comparison** | `python scripts/build_notebooks.py --check` |
| R package installation, namespace, code checks, documentation, examples and tests | **R CMD check --no-manual: OK** | `reports/package-check.txt` |
| Core dependency isolation | **Passed with contributed-package paths removed** | Test command below |
| Reference-result reproduction in a fresh working copy | **Six files byte-identical** | `reports/reproduction-log.txt`; files listed below |
| Image rendering | **Saved PNG outputs inspected; white backgrounds verified** | Embedded notebook plots and `reports/figures/` |
| Interactive Jupyter kernel transport | **Not validated: blocked by environment socket restrictions** | Batch fallback used, as described below |
| Hosted GitHub Actions run | **Not run** | Workflow is included for future use |

## What the tests establish

The suite compares t/Welch intervals and tests, Wilson intervals, ANOVA, OLS
coefficients/covariances/predictions, logistic likelihood/coefficients, multiplicity
adjustments, and t-test power against standard R references. It also checks:

- Likelihood-ratio cutoff inversion, exact exponential and variance pivots.
- Normal MLE against numerical optimization and delta-method analytic variance.
- Exact permutation enumeration, tie handling, unit-scale invariance, and Monte Carlo nonzero p-values.
- Bootstrap determinism, basic-interval identity, empirical-distribution SE, and BCa degeneracy handling.
- HC3 covariance against an independent sum of outer products.
- Conjugate posterior identities and predictive normalization/moments.
- Hierarchical Gibbs moments against independent numerical quadrature after analytic integration of the common mean.
- Classical split R-hat on stable and deliberately displaced chains.
- Minimal integer sample size, repeated-look procedure relationships, robust-location sensitivity.
- Rubin pooling arithmetic, imputation variation, ECDF bounds, Hotelling invariance.
- Kaplan–Meier tie and censoring arithmetic, no-censoring empirical survival, and all-censored behavior.
- Input failures, rank deficiency, logistic separation/nonconvergence, RNG restoration, and normal-model coverage.

These tests provide evidence of implementation correctness within the stated model
scope. They do not establish performance for every parameter scale, data distribution,
or operating system. Statistical limitations are documented in `docs/METHODS.md`.

## Clean execution and reproducibility

A fresh copy outside the development project was used to execute all 15 plain R
scripts and rerun the tests. The core test run explicitly removed contributed-package
library paths before sourcing the test file:

```r
.libPaths(.Library, include.site = FALSE)
source("tests/run_tests.R")
```

The reference experiment generator was rerun in that copy. These six outputs were
byte-identical to the delivery's originals in the same runtime:

1. `reports/coverage.csv`
2. `reports/peeking.csv`
3. `reports/power.csv`
4. `reports/latency_coefficients.csv`
5. `reports/results_summary.md`
6. `data-examples/latency.csv`

Coverage and peeking simulations include Monte Carlo standard errors and interval
estimates. Numerical results may differ slightly across R/BLAS versions; the above
byte equality is a same-environment reproducibility result, not a cross-platform promise.

## Notebook execution boundary

Every notebook was executed from its first to last code cell in a **fresh R process**,
using `evaluate` to capture actual R results and plots. Cells within one notebook
shared an evaluation environment. Errors terminate execution; stored outputs were
replaced with results from the successful run. Notebook JSON was validated with
nbformat, and canonical source was checked against the lessons.

A normal IRkernel launch was attempted but the build environment denied socket
operations needed by its ZeroMQ setup. Consequently, interactive Jupyter frontend
behavior was not tested here. The delivered notebooks retain standard R kernel
metadata, and both the normal Jupyter runner and the successfully tested batch runner
are included. The batch path is explicitly recorded in notebook metadata and logs;
it is not described as an interactive-kernel validation.

## Environment and packaging

- R 4.5.0, Debian GNU/Linux 13, x86_64.
- Python and notebook-tool versions: `reports/python-validation-versions.json`.
- R runtime/session information: `reports/session-info.txt`.
- The package check skipped LaTeX manual generation via `--no-manual`; Rd help,
  executable examples, package loading, dependency checks, and tests were included.
- The ZIP contains source, documentation, executed notebooks, reproducible data,
  and validation evidence. It does not contain the development runtime, third-party
  package binaries, a Git checkout, or the original course PDFs/data.
- `MANIFEST.sha256` records the delivered files' hashes. ZIP CRC integrity is checked
  before delivery.

## Completion

All implemented v1 components are complete and runnable. The scope exclusions in
METHODS (for example general-purpose MCMC diagnostics, Cox models, and cluster-aware
inference) are explicit boundaries, not unfinished code paths.

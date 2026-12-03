# Reproducibility

## Runtime tiers

1. **Core:** R >= 4.2.0, standard `stats`, `utils`, `datasets`, `graphics`, and `grDevices`.
   No network, contributed packages, external data, Python, or paid APIs are needed.
2. **Notebook generation:** Python >= 3.10, standard library only.
3. **Notebook execution/viewing:** optional Python packages in
   `requirements-notebooks.txt` and R packages installed by `scripts/setup_notebooks.R`.
   Batch execution uses `jsonlite` and `evaluate`; interactive notebooks use IRkernel.

The core was validated with R 4.5.0 on Debian x86_64. That is one verified environment,
not a claim that every supported version or OS was tested. See reports for exact
validation versions. Base R's stable APIs and explicit inputs keep the core small.

## Commands from the extracted project root

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla scripts/regenerate_results.R
python scripts/build_notebooks.py --check
python scripts/execute_notebooks.py --batch
```

The last command needs optional notebook dependencies and Rscript on PATH. Its
batch route starts a fresh `Rscript --vanilla` process for each notebook and shares
one evaluation environment across that notebook's code cells. It captures actual
printed output, warnings, messages, and R plots; it does not infer or fabricate results.
Multiple graphics updates in one cell may appear as multiple saved plot snapshots.

The normal `python scripts/execute_notebooks.py` route uses a fresh IRkernel for
each notebook. The build environment blocked its socket initialization; the batch
route was the successful validation path. Installing and opening an interactive R
kernel on the user's own system remains a separate frontend integration check.

## Source consistency

`lessons/*.md` contains all narrative and R cell source. `build_notebooks.py`
creates notebooks and R scripts from that source. Its `--check` compares exact cell
source and generated scripts without changing outputs. Notebook code loads `R/`
instead of embedding separate production implementations.

Any lesson edit should be followed by rebuilding, testing, execution, and checking
source consistency. `build_notebooks.py` without `--check` overwrites notebook
outputs, so rerun after rebuilding. Do not edit the generated files independently.

## Seeds and experiments

| Experiment | Seed(s) | Replications / sizes |
|---|---|---|
| Reference coverage | 200+n | n = 5,15,50,200; 2,000 independent datasets each |
| Reference peeking | 301 | 2,000 experiments; ten looks at 20...200 per arm |
| Synthetic latency dataset | 314 | 240 independent device rows |
| Notebook simulations | Explicit in each code cell | Explicit in each code cell |
| Bayesian sampler tests | 7,12,919 | Up to 20,000 post-burn-in draws |

The RNG is Mersenne-Twister, Inversion normal generation, Rejection sampling.
`with_seed` restores the previous state and RNG configuration even on error.
R/BLAS and distribution-function changes may affect the last few floating-point
digits. Monte Carlo comparisons use tolerances calibrated to purpose, not exact
decimal equality with a platform-independent golden file.

## Outputs and evidence

- `reports/test-results.txt`: actual dependency-free test output.
- `reports/notebook_execution.json`: one success record per fully executed notebook,
  engine, code-cell count and elapsed seconds. No success record is produced for
  a notebook that errors.
- `reports/results_summary.md`: computed findings, not handwritten outcome claims.
- `reports/*.csv`: computed coverage, peeking, power and regression results.
- `reports/figures/`: generated visual summaries.
- `reports/session-info.txt`: reference R environment.
- `reports/package-check.txt`: package check results when run for the delivery.
- `MANIFEST.sha256`: hashes of the packaged files, excluding the manifest itself.

Rerunning may overwrite these local reports and notebook outputs. It never changes
Git remotes or publishes anything. The included GitHub Actions workflow defines
future automated checks; it was not run on GitHub as part of this delivery.

## Isolated package check

```sh
R CMD build .
R CMD check --no-manual statslab_1.0.0.tar.gz
```

`--no-manual` skips LaTeX PDF manual generation, not the tests or Rd documentation
checks. The source ZIP includes extra lessons and reports that are deliberately
excluded from the compact R package tarball. The full ZIP is the learning project.

# Reproducibility

## Runtime tiers

1. **Core:** R >= 4.2.0, standard `stats`, `utils`, `datasets`, `graphics`, and `grDevices`.
   No network, contributed packages, external data, Python, or paid APIs are needed.
2. **Notebook generation:** Python >= 3.10, standard library only.
3. **Notebook execution/viewing:** optional Python packages in
   `requirements-notebooks.txt` and R packages installed by `scripts/setup_notebooks.R`.
   Batch execution uses `jsonlite` and `evaluate`; interactive notebooks use IRkernel.

This delivery used R 4.5.3 on arm64 macOS Ventura 13.4. The untouched baseline
at the reviewed commit was rerun here as well. The original Debian/R 4.5.0
evidence predates this run. BLAS, RNG configuration and software versions are
recorded in `reports/`.

## Commands from the extracted project root

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla scripts/test_studies.R
Rscript --vanilla scripts/run_experiments.R smoke
Rscript --vanilla scripts/check_study_results.R reports/studies/smoke
Rscript --vanilla scripts/regenerate_results.R
python3 scripts/execute_examples.py
python scripts/build_notebooks.py --check
python scripts/execute_notebooks.py --batch
```

The last command needs optional notebook dependencies and Rscript on PATH. Its
batch route starts a fresh `Rscript --vanilla` process for each notebook and shares
one evaluation environment across that notebook's code cells. It captures actual
printed output, warnings, messages, and R plots; it does not infer or fabricate results.
Multiple graphics updates in one cell may appear as multiple saved plot snapshots.

The normal `python scripts/execute_notebooks.py` route launches a fresh IRkernel
for each notebook with nbclient. It requires the kernel registered as `ir` and
local loopback sockets. For this delivery all 74 cells ran through both engines.
The saved outputs use IRkernel. The batch and kernel receipts record which engine
ran. No browser UI interactions were exercised.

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
| Paired comparison studies | Per-repetition data and analysis seeds in the compressed rows | Smoke 12, reference 400, full 2,000 datasets per scenario |
| Repeated latency example | 1401 data, 1402 resampling | 24 devices, 12 warm runs per revision, B = 999 |
| Posterior mean benchmarks | 292 IID, 294 AR(1) | Four chains of 16,384, batch length 128 |
| Notebook simulations | Explicit in each code cell | Explicit in each code cell |
| Bayesian sampler tests | 7,12,919 | Up to 20,000 post-burn-in draws |

The RNG is Mersenne-Twister, Inversion normal generation, Rejection sampling.
`with_seed` restores the previous state and RNG configuration even on error.
R/BLAS and distribution-function changes may affect the last few floating-point
digits. Monte Carlo comparisons use tolerances calibrated to purpose, not exact
decimal equality with a platform-independent golden file.

The detailed distributions, stopping rules, costs, matched design subsets and
Monte Carlo denominators are in the [experiment guide](EXPERIMENTS.md).
To reproduce the capstone's teaching table, run `Rscript --vanilla scripts/run_experiments.R reference`.
The larger run uses `full`. Each profile writes into a separate directory.
The six original numerical products and four additional products from
`regenerate_results.R` can be compared independently of notebook rendering.

## Outputs and evidence

- `reports/test-results.txt` and `reports/study-tests.txt` contain the package and study-reporting test output.
- `reports/notebook_batch_execution.json` records the independent per-notebook batch run.
- `reports/studies/` contains attempt-level data, performance, paired contrasts, failure counts, figures and session details.
- `reports/mcmc_diagnostics.csv` compares the numerical precision of scalar means against known long-run variances.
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
R CMD check --no-manual statslab_1.1.0.tar.gz
```

`--no-manual` skips LaTeX PDF manual generation, not the tests or Rd documentation
checks. The source ZIP includes extra lessons and reports that are deliberately
excluded from the compact R package tarball. The full ZIP is the learning project.

## Local archive

```sh
python3 scripts/package_zip.py
unzip -t statistics-lab-1.1.0.zip
```

The packager regenerates `MANIFEST.sha256`, checks each archived byte against
the source and verifies ZIP CRCs before replacing the local ZIP. To verify a
delivered copy, extract it, change into `statistics-lab` and run
`shasum -a 256 -c MANIFEST.sha256` (or `sha256sum -c MANIFEST.sha256` on Linux).

# Statistics Lab

**Learn statistical inference by deriving methods, implementing them, and testing
their behavior in simulated worlds.**

An R-first progression from university statistics to advanced inference: likelihood,
resampling, regression uncertainty, Bayesian models, study design, missing data,
nonparametric and multivariate methods, and survival analysis. The focus is what
data justify and which assumptions support a conclusion.

**39 reusable functions · 15 guided R/Jupyter notebooks · matching R scripts ·
automated mathematical/reference tests · reproducible experiments**

The new crossover capstone follows a question a benchmark owner could actually face.
Across both software revisions, does the mean improve by at least 50 ms, and what
happens to the slowest 5% of warm runs? It works through randomized revision order,
paired device measurements and an intentionally naive run-level analysis. Read the
[executed capstone](notebooks/14_latency_case_study.ipynb) or the
[implementation and validation report](IMPROVEMENT_REPORT.md).

![Simulation comparisons with Monte Carlo intervals](reports/studies/reference/comparisons.png)

## Start in five minutes

Install **R 4.2 or newer**, unzip the project, and open a terminal in the
`statistics-lab` directory. Core code and tests need **no contributed R packages**.
Alternatively, open `statistics-lab.Rproj` in RStudio.

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla examples/00_start_here.R
Rscript --vanilla scripts/regenerate_results.R
```

From an R console:

```r
source("scripts/load_lab.R")
welch_test(c(1200, 1240, 1190, 1260), c(1300, 1290, 1320, 1270))
sample_size_two_sample(effect = 0.4, sd = 1, power = 0.8)
```

The load script locates the root from the current directory; it does not change
working directories, download data, install packages, or attach datasets.
On Windows, use the R console or add the R `bin` directory to PATH for `Rscript`.

## Read or run the notebooks

The delivered notebooks already contain **executed outputs and plots**. Open them
in a notebook viewer to read without rerunning. Their kernel is **R**, not Python.

For interactive Jupyter use, install Python 3.10+ and the optional tooling:

```sh
python -m pip install -r requirements-notebooks.txt
Rscript --vanilla scripts/setup_notebooks.R
python -m jupyterlab
```

Select the **R** kernel. Execute each notebook from the first cell. Each one is
self-contained and uses standard R datasets or seeded synthetic data.

To execute all notebooks programmatically:

```sh
python scripts/execute_notebooks.py
```

An alternative that needs no Jupyter kernel connection:

```sh
Rscript -e 'install.packages(c("jsonlite", "evaluate"), repos="https://cloud.r-project.org")'
python scripts/execute_notebooks.py --batch
```

Both runners fail on cell errors. The saved notebooks were executed through
nbclient in fresh IRkernel processes. A separate clean R batch execution checked
the same cells. The interactive kernel protocol was exercised locally. Browser
frontend controls were outside the validation run. [Validation evidence](VALIDATION_REPORT.md)

## Learning path

| Lesson | Main ideas | Notebook |
|---|---|---|
| 00 | Workflow, sampling versus Monte Carlo uncertainty | [Start here](notebooks/00_start_here.ipynb) |
| 01 | Probability, Gamma parameterization, CLT, consistency, Cauchy counterexample | [Sampling](notebooks/01_probability_and_sampling.ipynb) |
| 02 | Sufficiency, MLE, bias, exact/LR intervals, delta method | [Likelihood](notebooks/02_likelihood_and_asymptotics.ipynb) |
| 03 | Confidence intervals, Welch, Wilson, ANOVA and Tukey | [Intervals and tests](notebooks/03_intervals_tests_and_anova.ipynb) |
| 04 | Percentile/basic/BCa bootstrap; exact and Monte Carlo permutation | [Resampling](notebooks/04_bootstrap_and_permutation.ipynb) |
| 05 | QR OLS, HC3, diagnostics, confidence versus prediction intervals | [Linear models](notebooks/05_linear_models_and_diagnostics.ipynb) |
| 06 | Logistic IRLS, separation, odds ratios, Poisson GLM with exposure | [GLMs](notebooks/06_generalized_linear_models.ipynb) |
| 07 | Conjugate Bayes, prior sensitivity, posterior predictive checks | [Bayesian inference](notebooks/07_bayesian_inference.ipynb) |
| 08 | Gibbs conditionals, partial pooling, quadrature, split R-hat, ESS and MCSE | [Hierarchical models](notebooks/08_hierarchical_models.ipynb) |
| 09 | Noncentral-t power, multiplicity, peeking and stopping rules | [Study design](notebooks/09_power_multiplicity_and_peeking.ipynb) |
| 10 | Huber location, MAR imputation, Rubin pooling, MNAR sensitivity | [Robustness](notebooks/10_robustness_and_missing_data.ipynb) |
| 11 | ECDF, DKW simultaneous bands, KDE and rank-test interpretation | [Nonparametric](notebooks/11_nonparametric_inference.ipynb) |
| 12 | Hotelling T-squared, covariance geometry and confidence regions | [Multivariate](notebooks/12_multivariate_inference.ipynb) |
| 13 | Kaplan–Meier, censoring, Greenwood uncertainty | [Survival](notebooks/13_survival_and_censoring.ipynb) |
| 14 | Independent devices and randomized repeated measurements, mean and marginal p95 | [Case study](notebooks/14_latency_case_study.ipynb) |

The advanced lessons assume basic probability and increasingly use calculus or
matrix algebra. Each includes equations, working code, interpretation, a limitation
or failure case, and an exercise. [Discussion solutions](docs/EXERCISE_SOLUTIONS.md)
are included.

## Studies to work through

- **Resampling.** Enumerate all 27 ordered bootstrap samples of three readings,
  construct three intervals from common draws, and check a large instrument offset.
  [Bootstrap and permutation](notebooks/04_bootstrap_and_permutation.ipynb)
- **Regression.** Rebuild an OLS fit from a six-row QR decomposition, delete each
  point to reconstruct HC3, then take a logistic Newton step and inspect the line
  search. [Linear models](notebooks/05_linear_models_and_diagnostics.ipynb) ·
  [Generalized linear models](notebooks/06_generalized_linear_models.ipynb)
- **Latent quantities.** Reconstruct a Gibbs sweep and compare posterior means with
  integration. Draw one missing-data completion, derive its predictive variance and
  pool the resulting estimates. [Hierarchy](notebooks/08_hierarchical_models.ipynb)
  · [Missing data](notebooks/10_robustness_and_missing_data.ipynb)
- **Repeated-sampling evidence.** Examine the study truths, failures, paired
  comparisons and uncertainty in estimated coverage. [Experiment guide](docs/EXPERIMENTS.md)

## Implementation philosophy

The lab implements the inference mechanics in ordinary R: QR OLS covariance,
IRLS updates, bootstrap intervals, permutation enumeration, posterior updates,
Gibbs sampling, multiplicity adjustments, and more. It uses R's tested distribution
functions and linear-algebra primitives instead of reimplementing special functions.

Poisson GLMs, Tukey HSD, kernel density estimation, and Wilcoxon examples deliberately
use established R functions. They are clearly labeled reference-backed extensions.
Custom implementations are checked against analytical identities or independent
reference calculations. This is educational software, with explicit scope and
failure behavior described in [Methods](docs/METHODS.md) and [API](docs/API.md).

## Reproduce and inspect

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla scripts/regenerate_results.R
python scripts/build_notebooks.py --check
python scripts/execute_notebooks.py --batch
```

- [Comparison studies](docs/EXPERIMENTS.md) have separate smoke, reference and full budgets.
- [Reference experiment results](reports/results_summary.md), CSVs and figures are bundled.
- [Validation report](VALIDATION_REPORT.md) records actual execution and its limits.
- [Reproducibility guide](docs/REPRODUCIBILITY.md) documents seeds, environments, and commands.
- [API reference](docs/API.md) lists parameters and return values.
- [References](docs/REFERENCES.md) points to primary papers and official R documentation.

The core is also an installable package named **statslab**:

```sh
R CMD INSTALL .
```

Then call `library(statslab)` and `help("statslab")`. The repository name remains
`statistics-lab`; R package names do not use that hyphenated form.

## Layout and editing

| Directory | Role |
|---|---|
| `R/` | Reusable statistical implementations |
| `lessons/` | Canonical Markdown narrative and R code cells |
| `notebooks/` | Generated, executed Jupyter notebooks |
| `examples/` | Generated plain R lesson scripts |
| `tests/` | Dependency-free mathematical and reference tests |
| `scripts/` | Generation, execution and reproducibility commands |
| `reports/` | Actual results, figures, logs and environment evidence |
| `data-examples/` | Reproducible synthetic latency data and dictionary |
| `docs/` | Method assumptions, API, solutions and course migration map |

Edit a lesson in `lessons/`, then run `python scripts/build_notebooks.py` and
re-execute notebooks. Rebuilding discards saved notebook outputs; `--check` only
checks consistency and preserves them. Do not hand-edit generated scripts.

## Relationship to the original coursework

The original [r-statistics](https://github.com/IvanHalim/r-statistics) repository
provides the curricular starting point. This is a new standalone implementation,
with a [topic-by-topic migration map](docs/COURSEWORK_MAP.md). Its PDFs, scripts,
and course datasets are not copied into this ZIP. The old repository can remain
intact as the historical record.

Advanced statistics is the center here. Numerical algorithm surveys, general
ML/AI systems, finance-specific models, and a full causal-inference curriculum
belong in the corresponding separate projects.

## License

New code and lessons: [MIT](LICENSE.md). Standard R and its datasets retain their
own licensing and attribution. No R runtime or third-party packages are bundled.

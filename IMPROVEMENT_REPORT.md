# Statistics Lab 1.1.0 improvement report

Validated locally on 6 December 2026. The reported permutation example now gives
**p = 0.1 before and after adding 10¹⁵**. The revised project has 39 exported
R functions, 15 executed notebooks with 74 code cells, matched R scripts, and
simulation records down to the individual interval attempt.

## Verified baseline

The initial working tree was clean. HEAD was
`046498a6b4103aa1c602a2db8fefb2e90f8cf127`. I inspected the package, course
sources, generated files, scripts, tests, workflow and reports. Markdown in
`lessons/` owns both the narrative and R cell source. Rebuilding creates both
notebooks and examples and clears saved output. Source checking alone preserves it.

I used `git archive HEAD` to create separate baseline copies. The host had no
system R on PATH, so a temporary conda-forge installation provided R 4.5.3,
OpenBLAS and the optional R notebook tools on arm64 macOS Ventura 13.4.

| Check on untouched sources | Observed outcome |
|---|---|
| `Rscript --vanilla tests/run_tests.R` | 78 passed, 0 failed |
| `python3 scripts/build_notebooks.py --check` | Exact source match across all 15 lessons |
| `python scripts/execute_notebooks.py --batch` | 15 fresh R processes, 55 code cells executed |
| `Rscript --vanilla examples/<lesson>.R` for each lesson | 15 separate successful invocations |
| `R CMD build` and `R CMD check --no-manual statslab_1.0.0.tar.gz` | Build succeeded, check status OK |
| `Rscript --vanilla scripts/regenerate_results.R` in two baseline copies | All six historical numerical products byte-identical **between local runs** |

Against the **committed Debian outputs**, only `peeking.csv` and `results_summary.md`
were byte-identical here. The other four files had the same dimensions and very
small numerical differences. Maximum absolute differences were 1.04×10⁻¹⁷ in
coverage, 2.11×10⁻¹³ in power, 1.01×10⁻¹² in the coefficient table, and
1.00×10⁻¹¹ ms in the synthetic device data. The comparisons are recorded by file.
[Reproduction log](reports/reproduction-log.txt)

## What changed and how it was checked

**Permutation inference.** The old code subtracted a group sum from the raw total to
obtain its complement, used a different calculation for the observed statistic, and
scaled tie tolerance by the absolute readings. At an offset of 10¹⁵ its tolerance
was about 14.2, larger than the observed contrast of 10. All 20 assignments were
counted as extreme. The exact probability is 2/20.

The fix centers at the pooled midrange, calculated as the sum of the half
endpoints, and scales the centered values to magnitude at most one. Observed and
reassigned statistics now use the same difference of two directly computed means.
The comparison allows eight machine epsilons on that dimensionless scale. Results
are returned in measurement units. Integer-numerator enumeration of Boolean masks
checks every tail for unequal arms, ties, common shifts and different units.
Independent sampled assignments check the Monte Carlo numerator and $(b+1)/(B+1)$.
Tests also cover RNG kind, restoration of an absent seed, small units and extreme
finite readings. Centering cannot undo quantization that has already merged
distinct input values. [Implementation](R/resampling.R) · [Tests](tests/run_tests.R)

| Walkthrough | Calculation the reader performs | Independent check and failure boundary |
|---|---|---|
| Bootstrap | Enumerate all 27 ordered samples of three readings, reflect quantiles for the basic interval, calculate jackknife influence, midrank bias adjustment and BCa endpoint probabilities. | Exact conditional variance of the empirical mean. A constant jackknife has undefined acceleration. |
| Linear models | Solve a six-row QR system, derive the hat diagonal, reconstruct HC3 using six deleted predictions, and add future noise variance for prediction. | `lm`, `hatvalues` and `predict.lm`. A singleton indicator gives leverage one. |
| Logistic regression | Differentiate the Bernoulli likelihood twice, solve one Newton step, reproduce it by weighted least squares, and trace rejected and accepted step lengths. | Binomial log probabilities and `glm`. Complete separation can leave the likelihood without a finite maximizer. |
| Hierarchy | Complete each conditional, reproduce a full Gibbs sweep and calculate the weight on each group's observation. | Integrate out the group effects and common mean and refine a one-dimensional grid. A displaced chain exposes the limits of a within-chain precision calculation. |
| Missing data | Draw one variance, one shared coefficient vector and new residuals. Derive the conditional variance of a completed mean and reconstruct the pooled interval. | Independent fitted regression, analytic predictive moments and hand-pooled Rubin arithmetic. Observed rows without predictor variation cannot identify a slope. |

The worked cells assert agreement with reusable code. Each expanded lesson has an
exercise and explained solution. The Poisson example still uses the standard R GLM. Kaplan–Meier remains a
custom product-limit estimator. [Learning path](README.md) ·
[Method assumptions](docs/METHODS.md) · [Exercises](docs/EXERCISE_SOLUTIONS.md)

**Posterior precision.** `mcmc_mean_diagnostics` estimates long-run variance with
nonoverlapping batches formed separately in each post-warm-up chain. MCSE is its
square root after division by the total draw count. Mean ESS divides posterior
variance by squared MCSE. With four chains of 16,384 unit-variance draws, the
estimated MCSE was 0.00367 for IID draws (theory 0.00391), 0.01102 for AR(1)
coefficient 0.8 (theory 0.01172), and 0.00220 for coefficient −0.5 (theory
0.00226). Negative dependence can increase mean ESS beyond the iteration count.
Finite batches also introduce estimation noise. [Diagnostic benchmarks](reports/mcmc_diagnostics.csv)

In the hierarchy lesson the sampled common mean was 0.347, its posterior SD was
0.578, and its numerical MCSE was 0.0092. Independent quadrature gave 0.355.
The between-group variance mean was 1.050 with MCSE 0.0166 versus quadrature
1.078. The lesson examines traces, autocorrelation, batch size, prior sensitivity
and classical split R-hat alongside these comparisons. [Executed hierarchy](notebooks/08_hierarchical_models.ipynb)

## What happened in repeated samples

The full profile used **2,000 datasets per scenario**, 1,999 bootstrap draws and
60 imputations where applicable. All 112,000 attempted intervals have records,
including 1,484 method failures. Methods share datasets. Coverage below divides
by attempts. Parentheses give one Monte Carlo standard error across datasets.
Bias, RMSE and width in the downloadable table describe successful intervals.
The reference and smoke profiles also ran, with 22,400 and 672 attempts respectively.
[Generating laws, seeds and denominators](docs/EXPERIMENTS.md) · [Full performance table](reports/studies/full/performance.csv)

### Mean intervals

| Population | n | t coverage | Percentile | Basic | BCa |
|---|---:|---:|---:|---:|---:|
| Standard normal, mean 0 | 12 | .941 (.005) | .898 (.007) | .907 (.006) | .897 (.007) |
| Standard normal, mean 0 | 48 | .957 (.005) | .947 (.005) | .945 (.005) | .946 (.005) |
| Exponential, mean 1 | 12 | .902 (.007) | .872 (.007) | .861 (.008) | .882 (.007) |
| Exponential, mean 1 | 48 | .935 (.006) | .924 (.006) | .917 (.006) | .926 (.006) |

In small exponential samples, the t interval was wider on average (1.188, MCSE
0.010) than BCa (1.074, MCSE 0.010). All four procedures undercovered the mean
there. For Bernoulli(0.15) at n = 12, 273 datasets were constant. BCa coverage
was .980 among returned intervals and **.847 across attempts**. Percentile and
basic returned point intervals on those constant samples. [Failure counts](reports/studies/full/failures.csv)

### Classical and HC3 slope intervals

| Design, true slope 0.5 | Classical coverage | HC3 coverage | Classical / HC3 failures |
|---|---:|---:|---:|
| Constant variance | .960 (.004) | .958 (.005) | 0 / 0 |
| Variance increasing with absolute x | .893 (.007) | .953 (.005) | 0 / 0 |
| One distant, noisy design point | .348 (.011) | .885 (.007) | 0 / 0 |
| Rare binary predictor | .843 (.008) | .561 (.011) | 215 / 721 |

On identical heteroskedastic samples HC3 gained .060 in coverage (paired MCSE
.0053). At high leverage the gain was .537 (.012), yet HC3 still missed the
nominal .95. In the rare-indicator design, 215 samples lacked a second predictor
level and 506 more had a singleton level. HC3 coverage conditional on returning
an interval was .876. [Paired comparisons](reports/studies/full/paired_coverage.csv)

### Missing outcomes

The target is $E[Y]=5$. Under MCAR all three procedures had coverage between
.944 and .947 (MCSE about .005). Including the observed predictor reduced RMSE
from .281 for complete cases to .240. Under MAR, retaining or omitting that
predictor changed the conclusion substantially.

| MAR procedure | Bias (MCSE) | RMSE | Coverage (MCSE) |
|---|---:|---:|---:|
| Complete cases | −.701 (.006) | .747 | .243 (.010) |
| MI with X | −.001 (.006) | .246 | .946 (.005) |
| MI omitting X | −.700 (.006) | .747 | .256 (.010) |

Under MNAR, even MI with X had bias −.402 (.005) and coverage .556 (.011).
The selection probability depended on the unobserved residual after conditioning
on X. None of the missing-outcome fits failed in these runs. [Attempt-level results](reports/studies/full/replicates.csv.gz)

### Repeated looks

With ten prespecified looks and zero effect, unadjusted peeking rejected in
.1875 (.0087) of 2,000 datasets. The fixed look rejected in .0520 (.0050), and
Bonferroni in .0210 (.0032). The unadjusted excess over the fixed rule was
.1355 (paired MCSE .0077). At true effect 0.4, unadjusted stopping used 63.6
observations per arm on average (MCSE 0.95) and had upward estimate bias .116
(.005). The fixed analysis used 200 and had bias .002 (.002). The table also
records coverage of the interval actually reported at stopping. [Stopping results](reports/peeking_at_stop.csv)

### Software latency

The original 240-independent-device example is retained. In the new synthetic
crossover, 24 devices each ran both revisions in randomized order, with one
cold start excluded and 12 warm measurements per period. The mean and marginal
p95 each weight devices equally and target warm runs across randomized periods.
Integrating the lognormal model gives a true mean difference of **−71.02 ms**.
Inverting each revision's two-period mixture CDF gives a **+84.99 ms** p95 change.

In the example dataset the paired mean difference was −30.9 ms (95% interval
−107.4 to +45.5). The p95 difference was +58.6 ms (whole-device bootstrap interval
−29.1 to +205.0). Neither the 50 ms mean improvement nor the p95 guardrail cleared
its predeclared upper-bound criterion. [Measured sample](data-examples/repeated_latency.csv) · [Intervals](reports/repeated_latency.csv)

With 16 devices and 12 warm runs per revision, paired-t mean coverage was .951
(.005), whole-device bootstrap coverage .925 (.006), and naive IID-run bootstrap
coverage .653 (.011). The naive mean interval averaged 84.2 ms wide versus
164.6 ms for the device bootstrap. Whole-device resampling also undercovered
p95 at .879 (.007), compared with .726 (.010) for the naive procedure. Resampling
the correct unit helps, while 16 devices still give limited tail information.

At the same 384-warm-run budget, allocating 32 devices × 6 runs instead of
16 × 12 narrowed the device-bootstrap interval by **40.3 ms for the mean**
(paired MCSE 0.58) and **24.2 ms for p95** (2.81). The 32-device design needs
additional cold starts. These experiments describe the synthetic population.
[Allocation contrasts](reports/studies/full/device_allocation.csv) · [Executed capstone](notebooks/14_latency_case_study.ipynb)

## Validation and delivery

Commands below ran locally from a project root, using separate directories for
baseline, batch notebook execution, replay and package builds.

| Command or check | Final outcome |
|---|---|
| `Rscript --vanilla tests/run_tests.R` | 96 passed, 0 failed |
| `Rscript --vanilla scripts/test_studies.R` | 6 reporting checks passed, including a group with no successful fits |
| Base-only R library run of both suites | Passed with 14 base-priority packages available, no contributed package loaded |
| `python3 scripts/build_notebooks.py` then `--check` | 15 canonical lessons match the notebooks and generated scripts |
| `python3 scripts/execute_examples.py` | 15 plain R lessons passed in separate vanilla processes |
| `python scripts/execute_notebooks.py --batch` | All 74 cells passed in 15 fresh R processes with evaluate |
| `python scripts/execute_notebooks.py` | All 74 cells passed in 15 fresh IRkernels via nbclient. Saved outputs use this route |
| `Rscript --vanilla scripts/regenerate_results.R` | Ten numerical files reproduced byte-for-byte in a second working directory |
| `Rscript --vanilla scripts/run_experiments.R smoke`, `reference`, `full` | All completed. The reference profile's numerical files also matched an independent rerun byte-for-byte |
| `Rscript --vanilla scripts/check_study_results.R <profile-directory>` | Reconciled all 56 method/scenario rows per profile with stored attempts, events, bias, RMSE, width and failures |
| `R CMD build <project>` then `R CMD check --no-manual statslab_1.1.0.tar.gz` | Status OK, including installation, help, examples and installed-package tests |
| `python3 scripts/package_zip.py` and `unzip -t statistics-lab-1.1.0.zip` | Local source archive with the executed notebooks, raw study rows, tables, figures and SHA-256 manifest |

I also extracted the archive into a fresh directory. Its 133 members matched the
project inventory and all 132 manifest entries verified. The extracted tree passed
the two test suites, source check, full-results audit, smoke regeneration and
a fresh package build and check.

The default sandbox denied Jupyter's loopback bind. Running with local loopback
access verified the actual kernel protocol. The independent batch run used
jsonlite and evaluate. The code and outputs were checked with nbformat. Full
environment and execution receipts accompany the project. [Validation record](VALIDATION_REPORT.md)

## Remaining limitations

The full simulation was run once and its summaries were checked against all saved
attempts. Independent numerical regeneration used the 400-dataset reference budget.
The three budgets overlap in seeds. Finite-simulation uncertainty and the selected
data-generating mechanisms limit any general method ranking. The imputer assumes
a linear normal outcome model. The crossover assumes balanced retained runs,
independent devices and a reset between periods. An actual release study would
need measurements of carryover, device selection and run costs.

Classical split R-hat, traces and batch-means ESS can all miss a mode absent from
every chain. Batch MCSE assumes stationarity and a mean CLT. Individual notebook
cells and local kernel transport were exercised programmatically. Browser frontend
interactions, a LaTeX manual build and hosted CI were outside the local validation.

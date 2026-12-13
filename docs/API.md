# Public API

Load with `source("scripts/load_lab.R")` or install and call `library(statslab)`. All 39 functions below are exported. See [Methods](METHODS.md) for the model assumptions and boundary behavior.

## Shared input conventions

- Numeric data are finite and missing values are rejected, except explicit NA outcomes in `impute_normal_mean`.
- Regression matrices must be full rank with n > p. Include an intercept explicitly.
- Seeds are local to an experiment and preserve the caller random state.
- Confidence/credible `level` and significance `alpha` lie strictly in (0,1).
- No unrequested package installation, data downloading, or file writes occur in statistical functions.

## `adjust_pvalues`

```r
adjust_pvalues(p, method = c("holm", "BH", "BY", "bonferroni"))
```

Bonferroni, Holm, BH, or BY adjustment of finite p-values in [0,1]. Names preserved.

**Returns:** Numeric adjusted p-values in original order.

**Source:** `R/design.R`

## `anova_oneway`

```r
anova_oneway(y, group)
```

Classical one-way ANOVA with finite responses and nonmissing group labels.

**Returns:** List: statistic, df, p.value, ss_between, ss_within.

**Source:** `R/inference.R`

## `beta_binomial`

```r
beta_binomial(k, n, alpha = 1, beta = 1, level = 0.95)
```

Conjugate Bernoulli/binomial update with positive Beta prior shapes. n=0,k=0 returns the prior.

**Returns:** List: alpha, beta, mean, variance, equal-tail credible_interval.

**Source:** `R/bayes.R`

## `beta_binomial_predictive`

```r
beta_binomial_predictive(m, alpha, beta)
```

Integrate a Beta distribution over future binomial counts; m >= 0. Pass posterior shapes to predict from data.

**Returns:** Data frame: successes (0 through m), probability.

**Source:** `R/bayes.R`

## `bootstrap_ci`

```r
bootstrap_ci(x, statistic = mean, B = 1999, level = 0.95, method = c("percentile", "basic", "bca"), seed = 1)
```

IID scalar-statistic bootstrap. B >= 99; percentile, basic, or BCa; R type-7 quantiles.

**Returns:** The estimate, conf.int, se, bias, draws, method and actual quantile probabilities (`probs`). BCa also returns `z0` and `acceleration`. Other methods set both to NULL.

**Source:** `R/resampling.R`

## `delta_method`

```r
delta_method(estimate, covariance, gradient, value, level = 0.95)
```

First-order uncertainty for a differentiable transformed parameter; supply its gradient.

**Returns:** Named estimate, se, lower, upper on the transformed scale.

**Source:** `R/likelihood.R`

## `ecdf_band`

```r
ecdf_band(x, alpha = 0.05)
```

Distribution-free DKW simultaneous band under IID sampling. Reports right-continuous support values.

**Returns:** Data frame: x, ecdf, lower, upper; extend as step functions with the documented tail conventions.

**Source:** `R/advanced.R`

## `exponential_lr_interval`

```r
exponential_lr_interval(x, level = 0.95)
```

Invert an asymptotic likelihood-ratio cutoff using log-rate root finding.

**Returns:** Named lower/upper rate endpoints.

**Source:** `R/likelihood.R`

## `exponential_mle`

```r
exponential_mle(x, level = 0.95)
```

Exponential rate likelihood inference for nonnegative data with positive sum.

**Returns:** List: rate, asymptotic se, exact_interval, loglik.

**Source:** `R/likelihood.R`

## `hierarchical_normal`

```r
hierarchical_normal(y, se, draws = 2000, burn = 1000, seed = 1, mu0 = 0, mu_sd = 10, a0 = 2, b0 = 1)
```

Gibbs sampler for independent group estimates with known SEs, normal group hierarchy, and proper priors.

**Returns:** Matrix: draws rows by mu, tau2, theta1...thetaJ columns. Burn-in excluded.

**Source:** `R/bayes.R`

## `hotelling_test`

```r
hotelling_test(X, mu0 = rep(0, ncol(X)))
```

One-sample multivariate normal mean test; n>p and nonsingular covariance required. No intercept column.

**Returns:** List: statistic (T-squared), f, df, p.value.

**Source:** `R/advanced.R`

## `huber_location`

```r
huber_location(x, k = 1.345, tol = 1e-8, max_iter = 200)
```

Robust location via clipped-score reweighting at a fixed normal-consistent MAD scale.

**Returns:** List: estimate, scale, iterations. Zero MAD or nonconvergence is an error.

**Source:** `R/robustness.R`

## `impute_normal_mean`

```r
impute_normal_mean(X, y, m = 30, seed = 1, level = 0.95)
```

Posterior predictive normal-regression imputation for missing outcomes, then pool marginal means. X fully observed.

**Returns:** List: pooled Rubin result, per-imputation estimates/variances, missing_fraction.

**Source:** `R/robustness.R`

## `kaplan_meier`

```r
kaplan_meier(time, event, level = 0.95)
```

Right-censored product-limit estimator; events before censoring at ties; log-log pointwise intervals.

**Returns:** Data frame: time, at_risk, events, censored, survival, se, lower, upper.

**Source:** `R/advanced.R`

## `logistic_irls`

```r
logistic_irls(X, y, tol = 1e-8, max_iter = 100)
```

Unpenalized Bernoulli logistic regression; Newton/IRLS with line search. Rejects unstable or nonconverged fits.

**Returns:** List: coefficients, vcov, fitted probabilities, loglik, iterations, converged.

**Source:** `R/regression.R`

## `mc_summary`

```r
mc_summary(indicator, level = 0.95)
```

Summarize independent 0/1 Monte Carlo outcomes; at least two replications.

**Returns:** Data frame: estimate, mcse, Wilson lower/upper, repetitions.

**Source:** `R/00_validation.R`

## `mean_interval`

```r
mean_interval(x, level = 0.95, sigma = NULL)
```

One-sample t interval, or normal interval if sigma is known; at least two values.

**Returns:** Named estimate, se, lower, upper. A zero estimated variance is rejected.

**Source:** `R/inference.R`

## `normal_inverse_gamma`

```r
normal_inverse_gamma(x, m0 = 0, kappa0 = 0.01, alpha0 = 2, beta0 = 1, level = 0.95)
```

Normal mean/variance conjugate update with scaled-normal prior and inverse-gamma variance prior.

**Returns:** List: mean, kappa, alpha, beta, df, mean_interval, predictive_interval.

**Source:** `R/bayes.R`

## `normal_mle`

```r
normal_mle(x)
```

Normal mean and variance maximum likelihood estimates; nonconstant sample.

**Returns:** List: mean, variance (denominator n), variance_unbiased, se_mean, loglik.

**Source:** `R/likelihood.R`

## `normal_normal`

```r
normal_normal(y, se, prior_mean = 0, prior_sd = 10, level = 0.95)
```

Normal common-mean update with known observation SEs; a scalar se expands to length(y).

**Returns:** List: posterior mean, sd, equal-tail credible_interval.

**Source:** `R/bayes.R`

## `ols_fit`

```r
ols_fit(X, y, covariance = c("classical", "HC3"))
```

Full-rank numeric n-by-p design with n>p; QR OLS, classical or HC3 covariance. Include intercept explicitly.

**Returns:** List: coefficients, vcov, residuals, fitted, sigma2, df, leverage, covariance, X, y.

**Source:** `R/regression.R`

## `ols_predict`

```r
ols_predict(fit, newX, interval = c("confidence", "prediction"), level = 0.95)
```

Mean-confidence or individual-prediction intervals with matching design-column order. HC3 supports confidence only.

**Returns:** Data frame: fit, lower, upper.

**Source:** `R/regression.R`

## `ols_table`

```r
ols_table(fit, level = 0.95)
```

Coefficient t-reference inference from ols_fit. HC3 t calibration is approximate.

**Returns:** Data frame: term, estimate, se, statistic, p.value, lower, upper.

**Source:** `R/regression.R`

## `permutation_test`

```r
permutation_test(x, y, B = 4999, alternative = c("two.sided", "greater", "less"), exact = NULL, seed = 1)
```

Difference-of-means label permutation; exact enumeration capped at 50,000 assignments.

**Returns:** List: estimate, p.value, exact, alternative, draws, permutations.

**Source:** `R/resampling.R`

## `power_two_sample`

```r
power_two_sample(n, effect, sd = 1, alpha = 0.05)
```

Two-sided common-SD normal two-sample t power including both rejection tails; n is per arm.

**Returns:** Scalar rejection probability under the specified effect.

**Source:** `R/design.R`

## `rubin_pool`

```r
rubin_pool(estimates, variances, level = 0.95, df_complete = Inf)
```

Scalar multiple-imputation pooling with positive within-imputation variances; optional finite complete-data df.

**Returns:** List: estimate, within, between, total, se, df, lambda, conf.int.

**Source:** `R/robustness.R`

## `sample_size_two_sample`

```r
sample_size_two_sample(effect, sd = 1, power = 0.8, alpha = 0.05, max_n = 1e7)
```

Smallest common integer per-arm n achieving target power for a nonzero effect; max_n caps search.

**Returns:** Integer n per arm, or error if target cannot be reached within max_n.

**Source:** `R/design.R`

## `simulate_coverage`

```r
simulate_coverage(n = 30, reps = 1000, distribution = c("normal", "exponential"), level = 0.95, seed = 1)
```

Coverage experiment for t intervals under normal(0,1) or exponential(rate=1) data.

**Returns:** One-row frame: distribution, n, estimate, mcse, lower, upper, repetitions, mean_width.

**Source:** `R/simulation.R`

## `simulate_latency`

```r
simulate_latency(n = 240, seed = 314)
```

Synthetic independent-device startup data with randomized revision and heteroskedastic normal noise.

**Returns:** Data frame: device_age, revision, load, latency_ms.

**Source:** `R/simulation.R`

## `simulate_peeking`

```r
simulate_peeking(looks = seq(20, 200, 20), reps = 1000, alpha = 0.05, seed = 1,
                 effect = 0, return_trials = FALSE)
```

Compare three stopping rules on accumulating unit-normal samples. The first arm has mean `effect` and the second has mean zero. looks must increase strictly.

The default table contains the rejection rate, MCSE, Wilson bounds and repetitions.
With `return_trials = TRUE` each row gives `rep_id`, `method`, stopping `n_per_arm`,
`reject`, `estimate`, `lower` and `upper`. The adjusted rule uses its Bonferroni interval
at the selected look.

**Source:** `R/design.R`

## `split_rhat`

```r
split_rhat(chains)
```

Classical split R-hat for at least two equal-sized numeric chain matrices (>=8 rows); not rank normalized.

**Returns:** One numeric diagnostic per matrix column. Constant within-chain coordinates rejected.

**Source:** `R/bayes.R`

## `variance_interval`

```r
variance_interval(x, level = 0.95)
```

Exact normal-model variance interval; positive sample variance required.

**Returns:** Named lower/upper variance endpoints.

**Source:** `R/inference.R`

## `welch_test`

```r
welch_test(x, y, null = 0, level = 0.95)
```

Two-sided independent-sample Welch test; effect direction is mean(x) - mean(y).

**Returns:** List: estimate, se, statistic, df, p.value, conf.int.

**Source:** `R/inference.R`

## `wilson_interval`

```r
wilson_interval(k, n, level = 0.95)
```

Bernoulli score interval; integer 0 <= k <= n, n >= 1.

**Returns:** Named lower/upper numeric endpoints.

**Source:** `R/inference.R`

## `with_seed`

```r
with_seed(seed, code)
```

Evaluate an expression reproducibly and restore the caller random stream, RNG kind, and seed absence.

**Returns:** The value of code; restoration also occurs on error.

**Source:** `R/00_validation.R`

## Argument dictionary

| Argument | Meaning |
|---|---|
| `B` | Number of bootstrap or Monte Carlo permutation replicates. |
| `X` | Numeric matrix: regression design including any intercept, or multivariate observations for hotelling_test. |
| `a0` | Positive inverse-gamma shape for the between-group variance. |
| `alpha` | Beta prior shape, or test significance/error probability according to context. |
| `alpha0` | Positive prior inverse-gamma shape. |
| `alternative` | Permutation tail: two.sided, greater, or less. |
| `b0` | Positive inverse-gamma scale for the between-group variance. |
| `beta` | Positive Beta prior shape; for predictive counts alpha/beta may be posterior shapes. |
| `beta0` | Positive prior inverse-gamma scale (reciprocal gamma rate). |
| `burn` | Nonnegative number of discarded Gibbs warmup iterations. |
| `chains` | List of equal-sized numeric MCMC matrices with columns representing parameters. |
| `code` | R expression evaluated within a restored random-number context. |
| `covariance` | Covariance matrix for delta_method, or classical/HC3 selection for ols_fit. |
| `df_complete` | Positive complete-data degrees of freedom, or Inf for the older Rubin df approximation. |
| `distribution` | normal or exponential generating distribution for the coverage experiment. |
| `draws` | Number of retained Gibbs draws, at least two. |
| `effect` | Difference in means on the same scale as sd; may be negative. |
| `estimate` | Numeric parameter estimate vector for the delta method. |
| `estimates` | Scalar estimates from completed datasets, one per imputation. |
| `event` | 0/1 event indicator: 1 means event, 0 means right censored. |
| `exact` | NULL chooses enumeration when feasible; TRUE forces it within the cap; FALSE uses Monte Carlo. |
| `fit` | A list returned by ols_fit. |
| `gradient` | Numeric gradient of the transformed estimand, same dimension as estimate. |
| `group` | Nonmissing grouping labels matching the response length. |
| `indicator` | Logical or numeric 0/1 vector of independent simulation outcomes. |
| `interval` | confidence for a conditional mean, prediction for an individual outcome. |
| `k` | Observed success count, or positive Huber clipping constant for huber_location. |
| `kappa0` | Positive prior mean precision multiplier relative to observation variance. |
| `level` | Confidence or equal-tail credible level strictly between 0 and 1. |
| `looks` | Strictly increasing integer per-arm sample sizes for prespecified looks. |
| `m` | Future trial count for beta_binomial_predictive, or number of imputations for impute_normal_mean. |
| `m0` | Prior location in the normal-inverse-gamma model. |
| `max_iter` | Maximum iterations for the numerical solver. |
| `max_n` | Maximum permitted per-arm sample size in the integer search. |
| `method` | Named method option; see the function signature and details. |
| `mu0` | Prior mean for hierarchical_normal; null mean vector for hotelling_test. |
| `mu_sd` | Positive prior standard deviation of the hierarchy common mean. |
| `n` | Sample/trial count; n is PER ARM for power functions. Function-specific minima apply. |
| `newX` | Numeric prediction design with matching column count, names (if present), and order. |
| `null` | Null value of the difference mean(x) minus mean(y). |
| `p` | Finite vector of p-values in [0,1]. |
| `power` | Target power strictly between 0 and 1. |
| `prior_mean` | Normal prior mean. |
| `prior_sd` | Positive normal prior standard deviation. |
| `reps` | Number of independent simulated datasets or experiments, at least two. |
| `sd` | Positive common population standard deviation for power calculations. |
| `se` | Positive known observation standard error(s). |
| `seed` | Nonnegative integer random seed. Public seeded functions preserve the caller RNG state. |
| `sigma` | Known positive population SD, or NULL to estimate SD for the t interval. |
| `statistic` | Function accepting a numeric vector and returning one finite number. |
| `time` | Nonnegative observed event or censoring times. |
| `tol` | Positive numerical convergence tolerance less than one. |
| `value` | Scalar value of the transformed parameter estimate. |
| `variances` | Positive complete-data variances corresponding to the estimates. |
| `x` | Finite numeric observations; at least two or three where the estimator requires them. |
| `y` | Response or second sample. Only impute_normal_mean accepts NA values. |

## Posterior mean diagnostics

```r
mcmc_mean_diagnostics(chains, batch_size = NULL)
```

Pass at least two independent post-warm-up chain matrices of equal shape and column
order. Each row is an iteration and each column is a scalar quantity of interest.
The batch length defaults to the integer square root of the chain length, capped to
leave four full batches. Lengths below two and zero estimated long-run variance are
errors. The data frame returns `parameter`, `mean`, `posterior_sd`, `ess_mean`,
`mcse_mean`, `draws`, `batch_size` and `batches_per_chain`. The reported precision
applies to means of these columns. See [Methods](METHODS.md).

## Repeated latency

```r
simulate_repeated_latency(devices = 24, runs = 12, seed = 1401)
repeated_latency_truth()
paired_latency(data, B = 999, level = 0.95, seed = 1402)
```

The generator returns device, period, revision (0 old, 1 new), run (0 cold) and
latency_ms. The truth function returns marginal warm-run arithmetic mean and p95
contrasts in ms. `paired_latency` needs at least two devices, the same positive
number of retained rows per device and revision, distinct numbered runs, finite
positive latencies and at least 99 resamples. It removes run zero. Its five rows
identify the target, method, point estimate, lower and upper endpoints. `paired_t`
uses device mean differences. `device_boot` samples whole devices. `iid_runs`
deliberately breaks the repeated-measurement design. [Crossover lesson](../lessons/14_latency_case_study.md)

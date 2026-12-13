\name{statslab}
\alias{statslab}
\alias{statslab-package}
\alias{adjust_pvalues}
\alias{anova_oneway}
\alias{beta_binomial}
\alias{beta_binomial_predictive}
\alias{bootstrap_ci}
\alias{delta_method}
\alias{ecdf_band}
\alias{exponential_lr_interval}
\alias{exponential_mle}
\alias{hierarchical_normal}
\alias{hotelling_test}
\alias{huber_location}
\alias{impute_normal_mean}
\alias{kaplan_meier}
\alias{logistic_irls}
\alias{mc_summary}
\alias{mean_interval}
\alias{normal_inverse_gamma}
\alias{normal_mle}
\alias{normal_normal}
\alias{ols_fit}
\alias{ols_predict}
\alias{ols_table}
\alias{permutation_test}
\alias{power_two_sample}
\alias{rubin_pool}
\alias{sample_size_two_sample}
\alias{simulate_coverage}
\alias{simulate_latency}
\alias{simulate_peeking}
\alias{mcmc_mean_diagnostics}
\alias{simulate_repeated_latency}
\alias{repeated_latency_truth}
\alias{paired_latency}
\alias{split_rhat}
\alias{variance_interval}
\alias{welch_test}
\alias{wilson_interval}
\alias{with_seed}
\title{Statistical Reasoning Through Derivation and Simulation}
\description{Educational statistical functions with explicit assumptions, validation, and reproducible simulation. The full source project also includes guided R notebooks and executable lessons.}
\usage{
adjust_pvalues(p, method = c("holm", "BH", "BY", "bonferroni"))
anova_oneway(y, group)
beta_binomial(k, n, alpha = 1, beta = 1, level = 0.95)
beta_binomial_predictive(m, alpha, beta)
bootstrap_ci(x, statistic = mean, B = 1999, level = 0.95, method = c("percentile", "basic", "bca"), seed = 1)
delta_method(estimate, covariance, gradient, value, level = 0.95)
ecdf_band(x, alpha = 0.05)
exponential_lr_interval(x, level = 0.95)
exponential_mle(x, level = 0.95)
hierarchical_normal(y, se, draws = 2000, burn = 1000, seed = 1, mu0 = 0, mu_sd = 10, a0 = 2, b0 = 1)
hotelling_test(X, mu0 = rep(0, ncol(X)))
huber_location(x, k = 1.345, tol = 1e-8, max_iter = 200)
impute_normal_mean(X, y, m = 30, seed = 1, level = 0.95)
kaplan_meier(time, event, level = 0.95)
logistic_irls(X, y, tol = 1e-8, max_iter = 100)
mc_summary(indicator, level = 0.95)
mean_interval(x, level = 0.95, sigma = NULL)
normal_inverse_gamma(x, m0 = 0, kappa0 = 0.01, alpha0 = 2, beta0 = 1, level = 0.95)
normal_mle(x)
normal_normal(y, se, prior_mean = 0, prior_sd = 10, level = 0.95)
ols_fit(X, y, covariance = c("classical", "HC3"))
ols_predict(fit, newX, interval = c("confidence", "prediction"), level = 0.95)
ols_table(fit, level = 0.95)
permutation_test(x, y, B = 4999, alternative = c("two.sided", "greater", "less"), exact = NULL, seed = 1)
power_two_sample(n, effect, sd = 1, alpha = 0.05)
rubin_pool(estimates, variances, level = 0.95, df_complete = Inf)
sample_size_two_sample(effect, sd = 1, power = 0.8, alpha = 0.05, max_n = 1e7)
simulate_coverage(n = 30, reps = 1000, distribution = c("normal", "exponential"), level = 0.95, seed = 1)
simulate_latency(n = 240, seed = 314)
simulate_peeking(looks = seq(20, 200, 20), reps = 1000, alpha = 0.05, seed = 1,
    effect = 0, return_trials = FALSE)
mcmc_mean_diagnostics(chains, batch_size = NULL)
simulate_repeated_latency(devices = 24, runs = 12, seed = 1401)
repeated_latency_truth()
paired_latency(data, B = 999, level = 0.95, seed = 1402)
split_rhat(chains)
variance_interval(x, level = 0.95)
welch_test(x, y, null = 0, level = 0.95)
wilson_interval(k, n, level = 0.95)
with_seed(seed, code)
}
\arguments{
\item{B}{Number of bootstrap or Monte Carlo permutation replicates.}
\item{X}{Numeric matrix: regression design including any intercept, or multivariate observations for hotelling_test.}
\item{a0}{Positive inverse-gamma shape for the between-group variance.}
\item{alpha}{Beta prior shape, or test significance/error probability according to context.}
\item{alpha0}{Positive prior inverse-gamma shape.}
\item{alternative}{Permutation tail: two.sided, greater, or less.}
\item{b0}{Positive inverse-gamma scale for the between-group variance.}
\item{beta}{Positive Beta prior shape; for predictive counts alpha/beta may be posterior shapes.}
\item{beta0}{Positive prior inverse-gamma scale (reciprocal gamma rate).}
\item{batch_size}{Rows per nonoverlapping batch. NULL uses floor(sqrt(n)) capped at floor(n/4). At least four batches per chain are required.}
\item{devices}{Number of independent crossover devices, at least two.}
\item{runs}{Positive number of retained warm runs per device and revision. Each period also has one cold run.}
\item{data}{Balanced crossover data frame with device, run, revision (0/1), and positive latency_ms. Run zero is excluded.}
\item{return_trials}{Return one estimate, interval, rejection and stopping sample size per replicate and rule when TRUE.}
\item{burn}{Nonnegative number of discarded Gibbs warmup iterations.}
\item{chains}{List of equal-sized numeric MCMC matrices with columns representing parameters.}
\item{code}{R expression evaluated within a restored random-number context.}
\item{covariance}{Covariance matrix for delta_method, or classical/HC3 selection for ols_fit.}
\item{df_complete}{Positive complete-data degrees of freedom, or Inf for the older Rubin df approximation.}
\item{distribution}{normal or exponential generating distribution for the coverage experiment.}
\item{draws}{Number of retained Gibbs draws, at least two.}
\item{effect}{Difference in means on the same scale as sd; may be negative.}
\item{estimate}{Numeric parameter estimate vector for the delta method.}
\item{estimates}{Scalar estimates from completed datasets, one per imputation.}
\item{event}{0/1 event indicator: 1 means event, 0 means right censored.}
\item{exact}{NULL chooses enumeration when feasible; TRUE forces it within the cap; FALSE uses Monte Carlo.}
\item{fit}{A list returned by ols_fit.}
\item{gradient}{Numeric gradient of the transformed estimand, same dimension as estimate.}
\item{group}{Nonmissing grouping labels matching the response length.}
\item{indicator}{Logical or numeric 0/1 vector of independent simulation outcomes.}
\item{interval}{confidence for a conditional mean, prediction for an individual outcome.}
\item{k}{Observed success count, or positive Huber clipping constant for huber_location.}
\item{kappa0}{Positive prior mean precision multiplier relative to observation variance.}
\item{level}{Confidence or equal-tail credible level strictly between 0 and 1.}
\item{looks}{Strictly increasing integer per-arm sample sizes for prespecified looks.}
\item{m}{Future trial count for beta_binomial_predictive, or number of imputations for impute_normal_mean.}
\item{m0}{Prior location in the normal-inverse-gamma model.}
\item{max_iter}{Maximum iterations for the numerical solver.}
\item{max_n}{Maximum permitted per-arm sample size in the integer search.}
\item{method}{Named method option; see the function signature and details.}
\item{mu0}{Prior mean for hierarchical_normal; null mean vector for hotelling_test.}
\item{mu_sd}{Positive prior standard deviation of the hierarchy common mean.}
\item{n}{Sample/trial count; n is PER ARM for power functions. Function-specific minima apply.}
\item{newX}{Numeric prediction design with matching column count, names (if present), and order.}
\item{null}{Null value of the difference mean(x) minus mean(y).}
\item{p}{Finite vector of p-values in [0,1].}
\item{power}{Target power strictly between 0 and 1.}
\item{prior_mean}{Normal prior mean.}
\item{prior_sd}{Positive normal prior standard deviation.}
\item{reps}{Number of independent simulated datasets or experiments, at least two.}
\item{sd}{Positive common population standard deviation for power calculations.}
\item{se}{Positive known observation standard error(s).}
\item{seed}{Nonnegative integer random seed. Public seeded functions preserve the caller RNG state.}
\item{sigma}{Known positive population SD, or NULL to estimate SD for the t interval.}
\item{statistic}{Function accepting a numeric vector and returning one finite number.}
\item{time}{Nonnegative observed event or censoring times.}
\item{tol}{Positive numerical convergence tolerance less than one.}
\item{value}{Scalar value of the transformed parameter estimate.}
\item{variances}{Positive complete-data variances corresponding to the estimates.}
\item{x}{Finite numeric observations; at least two or three where the estimator requires them.}
\item{y}{Response or second sample. Only impute_normal_mean accepts NA values.}
}
\details{
\strong{adjust_pvalues}: Bonferroni, Holm, BH, or BY adjustment of finite p-values in [0,1]. Names preserved.\cr
\strong{anova_oneway}: Classical one-way ANOVA with finite responses and nonmissing group labels.\cr
\strong{beta_binomial}: Conjugate Bernoulli/binomial update with positive Beta prior shapes. n=0,k=0 returns the prior.\cr
\strong{beta_binomial_predictive}: Integrate a Beta distribution over future binomial counts; m >= 0. Pass posterior shapes to predict from data.\cr
\strong{bootstrap_ci}: IID scalar-statistic bootstrap. B >= 99; percentile, basic, or BCa; R type-7 quantiles.\cr
\strong{delta_method}: First-order uncertainty for a differentiable transformed parameter; supply its gradient.\cr
\strong{ecdf_band}: Distribution-free DKW simultaneous band under IID sampling. Reports right-continuous support values.\cr
\strong{exponential_lr_interval}: Invert an asymptotic likelihood-ratio cutoff using log-rate root finding.\cr
\strong{exponential_mle}: Exponential rate likelihood inference for nonnegative data with positive sum.\cr
\strong{hierarchical_normal}: Gibbs sampler for independent group estimates with known SEs, normal group hierarchy, and proper priors.\cr
\strong{hotelling_test}: One-sample multivariate normal mean test; n>p and nonsingular covariance required. No intercept column.\cr
\strong{huber_location}: Robust location via clipped-score reweighting at a fixed normal-consistent MAD scale.\cr
\strong{impute_normal_mean}: Posterior predictive normal-regression imputation for missing outcomes, then pool marginal means. X fully observed.\cr
\strong{kaplan_meier}: Right-censored product-limit estimator; events before censoring at ties; log-log pointwise intervals.\cr
\strong{logistic_irls}: Unpenalized Bernoulli logistic regression; Newton/IRLS with line search. Rejects unstable or nonconverged fits.\cr
\strong{mc_summary}: Summarize independent 0/1 Monte Carlo outcomes; at least two replications.\cr
\strong{mean_interval}: One-sample t interval, or normal interval if sigma is known; at least two values.\cr
\strong{normal_inverse_gamma}: Normal mean/variance conjugate update with scaled-normal prior and inverse-gamma variance prior.\cr
\strong{normal_mle}: Normal mean and variance maximum likelihood estimates; nonconstant sample.\cr
\strong{normal_normal}: Normal common-mean update with known observation SEs; a scalar se expands to length(y).\cr
\strong{ols_fit}: Full-rank numeric n-by-p design with n>p; QR OLS, classical or HC3 covariance. Include intercept explicitly.\cr
\strong{ols_predict}: Mean-confidence or individual-prediction intervals with matching design-column order. HC3 supports confidence only.\cr
\strong{ols_table}: Coefficient t-reference inference from ols_fit. HC3 t calibration is approximate.\cr
\strong{permutation_test}: Difference-of-means label permutation; exact enumeration capped at 50,000 assignments.\cr
\strong{power_two_sample}: Two-sided common-SD normal two-sample t power including both rejection tails; n is per arm.\cr
\strong{rubin_pool}: Scalar multiple-imputation pooling with positive within-imputation variances; optional finite complete-data df.\cr
\strong{sample_size_two_sample}: Smallest common integer per-arm n achieving target power for a nonzero effect; max_n caps search.\cr
\strong{simulate_coverage}: Coverage experiment for t intervals under normal(0,1) or exponential(rate=1) data.\cr
\strong{simulate_latency}: Synthetic independent-device startup data with randomized revision and heteroskedastic normal noise.\cr
\strong{simulate_peeking}: Compare fixed and early-stopping rules on accumulating unit-normal samples with first-arm mean effect and second-arm mean zero. looks must increase strictly.\cr
\strong{mcmc_mean_diagnostics}: Estimate long-run variance by nonoverlapping within-chain batch means. Requires independent stationary chains with common target, finite moments and a mean CLT. Only complete batches enter the variance estimate. All draws enter the reported mean. Short batches can miss long dependence.\cr
\strong{simulate_repeated_latency}: Two randomized periods with lognormal device intercept, device revision effect and revision-specific warm-run noise. Period two is faster. Each period includes a cold start.\cr
\strong{repeated_latency_truth}: Marginal warm-run population mean and p95 differences, averaged over devices and randomized period. Quantiles invert the two-period mixture CDF.\cr
\strong{paired_latency}: Paired device means and inverse-empirical-CDF marginal p95s. Percentile intervals resample devices intact. iid_runs is an intentional pseudoreplication demonstration.\cr
\strong{split_rhat}: Classical split R-hat for at least two equal-sized numeric chain matrices (>=8 rows); not rank normalized.\cr
\strong{variance_interval}: Exact normal-model variance interval; positive sample variance required.\cr
\strong{welch_test}: Two-sided independent-sample Welch test; effect direction is mean(x) - mean(y).\cr
\strong{wilson_interval}: Bernoulli score interval; integer 0 <= k <= n, n >= 1.\cr
\strong{with_seed}: Evaluate an expression reproducibly and restore the caller random stream, RNG kind, and seed absence.\cr
All core functions reject nonfinite inputs. Missing values are accepted only by the explicit imputation routine. Intervals rely on the model assumptions described in the project Methods document. Classical split R-hat is a limited diagnostic, not a convergence guarantee. HC3 uses approximate t-reference inference. Kaplan-Meier boundary intervals are degenerate by convention and do not establish certainty.
}
\value{
\strong{adjust_pvalues}: Numeric adjusted p-values in original order.\cr
\strong{anova_oneway}: List: statistic, df, p.value, ss_between, ss_within.\cr
\strong{beta_binomial}: List: alpha, beta, mean, variance, equal-tail credible_interval.\cr
\strong{beta_binomial_predictive}: Data frame: successes (0 through m), probability.\cr
\strong{bootstrap_ci}: List: estimate, conf.int, se, bias, draws, method, quantile probs and BCa z0 and acceleration (NULL for other methods).\cr
\strong{delta_method}: Named estimate, se, lower, upper on the transformed scale.\cr
\strong{ecdf_band}: Data frame: x, ecdf, lower, upper; extend as step functions with the documented tail conventions.\cr
\strong{exponential_lr_interval}: Named lower/upper rate endpoints.\cr
\strong{exponential_mle}: List: rate, asymptotic se, exact_interval, loglik.\cr
\strong{hierarchical_normal}: Matrix: draws rows by mu, tau2, theta1...thetaJ columns. Burn-in excluded.\cr
\strong{hotelling_test}: List: statistic (T-squared), f, df, p.value.\cr
\strong{huber_location}: List: estimate, scale, iterations. Zero MAD or nonconvergence is an error.\cr
\strong{impute_normal_mean}: List: pooled Rubin result, per-imputation estimates/variances, missing_fraction.\cr
\strong{kaplan_meier}: Data frame: time, at_risk, events, censored, survival, se, lower, upper.\cr
\strong{logistic_irls}: List: coefficients, vcov, fitted probabilities, loglik, iterations, converged.\cr
\strong{mc_summary}: Data frame: estimate, mcse, Wilson lower/upper, repetitions.\cr
\strong{mean_interval}: Named estimate, se, lower, upper. A zero estimated variance is rejected.\cr
\strong{normal_inverse_gamma}: List: mean, kappa, alpha, beta, df, mean_interval, predictive_interval.\cr
\strong{normal_mle}: List: mean, variance (denominator n), variance_unbiased, se_mean, loglik.\cr
\strong{normal_normal}: List: posterior mean, sd, equal-tail credible_interval.\cr
\strong{ols_fit}: List: coefficients, vcov, residuals, fitted, sigma2, df, leverage, covariance, X, y.\cr
\strong{ols_predict}: Data frame: fit, lower, upper.\cr
\strong{ols_table}: Data frame: term, estimate, se, statistic, p.value, lower, upper.\cr
\strong{permutation_test}: List: estimate, p.value, exact, alternative, draws, permutations.\cr
\strong{power_two_sample}: Scalar rejection probability under the specified effect.\cr
\strong{rubin_pool}: List: estimate, within, between, total, se, df, lambda, conf.int.\cr
\strong{sample_size_two_sample}: Integer n per arm, or error if target cannot be reached within max_n.\cr
\strong{simulate_coverage}: One-row frame: distribution, n, estimate, mcse, lower, upper, repetitions, mean_width.\cr
\strong{simulate_latency}: Data frame: device_age, revision, load, latency_ms.\cr
\strong{simulate_peeking}: Data frame: method, estimate, mcse, lower, upper, repetitions.\cr
\strong{mcmc_mean_diagnostics}: Data frame with parameter, mean, posterior_sd, ess_mean, mcse_mean, draws, batch_size and batches_per_chain. Mean ESS may exceed total draws.\cr
\strong{simulate_repeated_latency}: One synthetic observation per row with device, period, revision, run and latency_ms.\cr
\strong{repeated_latency_truth}: Named numeric vector (mean and p95), new minus old in milliseconds.\cr
\strong{paired_latency}: Five rows with target, method, estimate, lower and upper for paired_t (mean), device_boot and iid_runs (both targets).\cr
\strong{split_rhat}: One numeric diagnostic per matrix column. Constant within-chain coordinates rejected.\cr
\strong{variance_interval}: Named lower/upper variance endpoints.\cr
\strong{welch_test}: List: estimate, se, statistic, df, p.value, conf.int.\cr
\strong{wilson_interval}: Named lower/upper numeric endpoints.\cr
\strong{with_seed}: The value of code; restoration also occurs on error.\cr
}
\examples{
mean_interval(c(2, 3, 5, 7, 11))
wilson_interval(2, 20)
welch_test(1:8, c(2, 4, 5, 6, 8, 10))
sample_size_two_sample(0.5)
beta_binomial(7, 10)
}
\keyword{models}

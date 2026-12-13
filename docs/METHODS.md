# Methods, assumptions, and implementation boundaries

This document specifies what is implemented. Functions reject missing or nonfinite
numeric data unless missingness is explicitly part of the method. They do not
silently drop observations. Inputs are ordinary vectors and design matrices;
include your own intercept column, usually with `model.matrix()`.

## 1. Classical intervals and tests

**Mean interval.** Unknown sigma uses Student's t with n−1 df and sample SD;
known sigma uses a normal critical value. Exact t calibration requires IID normal
observations. Without normality, a finite-variance large-sample justification may
apply. A constant sample has no usable estimated-variance t interval and is rejected.

**Welch.** For independent groups, the estimate is mean(x)−mean(y), with
SE² = s_x²/n_x + s_y²/n_y. Degrees of freedom are
SE⁴ / [(s_x²/n_x)²/(n_x−1) + (s_y²/n_y)²/(n_y−1)].
Only two-sided inference is exposed. This is not paired or clustered inference.

**Wilson.** The Bernoulli score interval uses center
(p_hat + z²/(2n))/(1+z²/n) and half-width
z sqrt[p_hat(1−p_hat)/n + z²/(4n²)]/(1+z²/n).
Boundary counts are supported; fractional counts are rejected.

**Variance.** Chi-square interval inversion assumes IID normal data; this interval
is sensitive to nonnormality. Zero sample variance is rejected.

**One-way ANOVA.** Between/within sums of squares give the classical F statistic.
Independent normal errors and common residual variance underpin its exact reference.
Unequal group sizes are supported; zero within-group residual variation is rejected.
Tukey HSD appears through R's reference implementation in Lesson 03.

## 2. Likelihood and transformations

**Normal MLE.** The mean is the sample mean; variance divides residual SS by n.
The function also returns the n−1-denominator variance for comparison. There is
no finite interior variance MLE for a constant sample; that case is rejected.

**Exponential MLE.** Nonnegative data with positive sum are required. Rate is n/sum(x),
with asymptotic SE rate/sqrt(n). The exact interval inverts 2 rate sum(X) ~ chi-square(2n).
The LR interval solves 2n(exp(z)−1−z)=chi-square_quantile on the log rate-ratio scale.
The LR reference is asymptotic; the pivot interval is exact under the specified model.
No censoring, truncation, or location parameter is supported by these functions.

**Delta method.** The user supplies the estimate vector, covariance, gradient, and
transformed point estimate. A normal first-order approximation uses gradient' C gradient.
Symmetry and positive semidefiniteness are checked. Smoothness, a nonvanishing
first-order gradient, and local approximation quality remain the caller's responsibility.

## 3. Resampling

**Bootstrap.** IID observation resampling; scalar statistics; percentile, basic,
and BCa intervals. Quantiles use R type 7. BCa uses a mid-rank convention for ties
in bias correction and delete-one jackknife acceleration. Undefined acceleration
and unstable adjusted probabilities raise errors. BCa accuracy is not assured for
nonsmooth/discrete statistics or small samples. The independent-device case study bootstraps rows for OLS.
The crossover analysis resamples complete devices for two prespecified targets.

**Permutation.** The statistic is a difference of means. Exact enumeration covers
all fixed-group-size assignments up to 50,000 combinations. The Monte Carlo version
draws assignments independently and uses (extreme+1)/(B+1). Ties count as extreme.
For both observed and simulated assignments, subtract the pooled midrange
(half the minimum plus half the maximum) then divide by the largest absolute
centered reading when positive. Take the two group means separately to avoid
subtracting a large selected-group sum from a pooled sum. On these coordinates
both group means have magnitude at most one. Eight double machine epsilons allow
for rounding of the two means and the contrast at the comparison boundary. Restore
the reading units only for returned statistics. An all-tied pool has p = 1.
If a contrast itself exceeds the finite double range, its returned value can overflow while the normalized tail count remains computable. Quantization lost in the input cannot be recovered by centering.
Two-sided extremeness is absolute deviation from zero. Validity requires the stated
exchangeability/randomization null, not merely equal means with arbitrary variances.

## 4. Regression

**OLS.** Full column rank and n>p are required. QR solves coefficients; an inverse
of the triangular factor forms the covariance bread matrix. Classical variance
uses RSS/(n−p). HC3 uses squared residuals divided by (1−leverage)² in the sandwich.
Exactly or numerically unit leverage makes HC3 undefined. HC3 coefficient tables
use a residual-df t reference as an approximation, not an exact distributional claim.

Confidence prediction intervals use x'Cov(beta)x. Individual prediction intervals
add sigma² and require the classical constant-noise model; requests with HC3 are
rejected. New design columns must be in the fitted order; names, when provided,
are checked. No automatic factor encoding for new data is attempted.

**Logistic IRLS.** Bernoulli responses, full-rank numeric design, stable softplus
log likelihood, Newton scoring and line search. The inverse observed information
is returned for asymptotic inference. Extreme probabilities, poorly conditioned
information, and failure to converge raise errors. These are conservative numerical
checks, not a complete mathematical separation test. Rescale predictors as needed.
No regularization, Firth correction, weights, offsets, or aggregated binomial rows
are supported. Poisson-with-offset examples use `stats::glm` rather than this solver.

## 5. Bayesian models

**Beta-binomial.** Proper positive shape parameters; zero observed trials are valid.
Equal-tail posterior intervals and beta-binomial future counts are computed with
standard R beta functions. Prediction integrates parameter uncertainty.

**Normal-normal.** Independent normal observations with supplied known standard errors.
One common scalar SE can be expanded across observations. A proper normal prior
produces a precision-weighted posterior. It is not a random-effects meta-analysis.

**Normal-inverse-gamma.** mu|sigma² ~ N(m0, sigma²/kappa0),
sigma² ~ InvGamma(alpha0,beta0), with density proportional to
(sigma²)^(-alpha0−1) exp(−beta0/sigma²). All prior precision/shape/scale parameters
must be positive. Marginal posterior mean and future-observation intervals use
Student-t distributions with 2 alpha_post degrees of freedom.

**Hierarchical normal.** y_j|theta_j ~ N(theta_j,se_j²) with known se_j.
theta_j|mu,tau² ~ N(mu,tau²), mu ~ N(mu0,mu_sd²), tau² ~ InvGamma(a0,b0).
Gibbs conditionals are:

- theta_j: variance v_j = 1/(1/se_j²+1/tau²), mean v_j(y_j/se_j²+mu/tau²).
- mu: variance v_mu = 1/(J/tau²+1/mu_sd²), mean v_mu(sum(theta)/tau²+mu0/mu_sd²).
- tau²: inverse-gamma shape a0+J/2, scale b0+sum((theta−mu)²)/2.

Draws after burn-in are returned without thinning. Means and variances are sampled
from proper priors for initialization. The model does not infer within-group SEs.
Prior sensitivity and autocorrelation are part of the lesson, not suppressed details.

**Diagnostics.** `split_rhat` halves chains and applies classical between/within
variance R-hat. An odd middle draw is discarded. Constant within-chain coordinates
raise errors. No rank normalization, tail ESS, or convergence guarantee is claimed.
The tests also compare posterior moments with one-dimensional numerical quadrature
after analytically integrating mu, providing an independent sampler check.

**Precision of posterior means.** For independent chains from a common stationary
distribution, assume a finite second moment and a Markov chain CLT for the scalar
quantity summarized. With n draws per chain and batch length b, take the sample
variance of the nonoverlapping contiguous batch averages within each chain, multiply
by b and average across chains to estimate the long-run variance L. Dividing L by
the total retained draws N and taking a square root estimates MCSE. The reported
posterior SD uses every draw and measures uncertainty in the posterior itself.
Mean ESS is posterior variance divided by squared MCSE. Negative serial correlation
can give ESS above N. Leftover draws contribute to the posterior mean and SD.
Only full batches contribute to L. No batch crosses a chain boundary.

The default integer-square-root batch length increases with the chain length and
leaves at least four complete batches. Four is a computational minimum. A short
chain, heavy tails or batches shorter than the dependence time can give an unstable
estimate. Vary the batch length and examine the separate chain traces. A displaced
chain can inflate the pooled posterior variance and distort ESS. Quantiles, tail
probabilities and split R-hat answer other questions. Lesson 08 checks sampled
means against a refined one-dimensional integration grid. See [Flegal and Jones](https://doi.org/10.1214/09-AOS735).

## 6. Design and multiplicity

**Power.** Exact noncentral-t calculation for the specified equal-size, common-SD,
independent normal two-group design, including both tails. n is per arm. Integer
sample-size search returns the smallest n reaching target power within `max_n`.
The effect and SD must be on the same scale; a standardized effect uses SD=1.

**Multiplicity.** Bonferroni, Holm, BH and BY are implemented using ordered p-values
and monotone cumulative adjustments. P-values must be valid for their underlying
tests. Holm controls FWER under arbitrary dependence. BH needs independence or
appropriate positive dependence; BY is more conservative under general dependence.

**Peeking experiment.** Every repetition generates a full pair of null samples,
then evaluates their accumulating prefixes. Fixed, unadjusted-peeking, and
Bonferroni-over-prespecified-looks rules use the same data. With a nonzero first-arm mean the same experiment measures power.
`return_trials = TRUE` retains the first crossing (or the final look), the sample
size used and the Welch interval at that look. Bonferroni uses alpha divided by the
number of looks for both the test and its interval. All size and coverage
interpretations inherit Welch's reference approximation.

## 7. Robustness and missing data

**Huber location.** IRLS with tuning k and fixed normal-consistent MAD scale. It
targets a robust location, which can differ from the mean in skewed populations.
No uncertainty interval is attached. Zero MAD and nonconvergence raise errors.

**Normal-regression imputation.** X must be fully observed with an identifiable
observed-row regression. Under a normal linear outcome model and MAR given X,
draw sigma² = RSS/chi-square(df), draw beta conditionally with covariance
sigma²(X_obs'X_obs)^−1, then draw missing outcomes with residual noise. This uses
the standard flat-beta, 1/sigma² prior and requires positive residual variation.
The analyzed estimand is the marginal outcome mean, with sample variance/n as
complete-data variance. It is not a generic chained-equations imputer.

**Rubin pooling.** T=W+(1+1/m)B. With lambda=(1+1/m)B/T, old df=(m−1)/lambda².
If complete-data df nu is supplied, observed df=((nu+1)/(nu+3))nu(1−lambda),
then combine df harmonically (Barnard–Rubin adjustment). Positive within variances
are required. For B=0 the old df is infinite; finite observed-data df still applies.
MNAR sensitivity is a transparent delta shift in the lesson, not an estimated model.

## 8. Other advanced methods

**DKW band.** IID ECDF band epsilon=sqrt(log(2/alpha)/(2n)), clipped to [0,1].
Returned values are right-continuous at distinct observations. The uniform band
applies to the full step function, including tails and left limits. Bandwidth/KDE
and Wilcoxon examples use the standard R implementations.

**Hotelling.** One-sample vector-mean inference with sample covariance and exact F
reference under IID multivariate normality. n>p and a well-conditioned covariance
are required. No high-dimensional correction or shrinkage covariance is substituted.

**Kaplan–Meier.** Right censoring without delayed entry. Events precede censoring
at ties. Greenwood standard errors and log-log pointwise intervals are returned.
At survival 0 or 1, endpoints are set to that boundary by convention; sparse tails
and boundary intervals should not be mistaken for population certainty. Independent
censoring is required for the simple marginal estimator. No Cox model, competing
risks, interval censoring, or extrapolation is implemented.

## 9. Simulation accuracy

Binary event rates include Monte Carlo SE sqrt(p_hat(1−p_hat)/B) and a Wilson
interval across replicates. The SE plug-in is zero at all-zero/all-one outcomes,
but the Wilson interval still expresses uncertainty. `with_seed` fixes the RNG
kind and restores prior RNG state, including seed absence and error exits.

Simulation findings apply to the model actually generated. A precisely estimated
failure rate in the wrong model is not evidence about a real application.

## 10. Repeated measurements and simulation experiments

Independent sampling units in the crossover are devices. Mean analysis uses paired
device differences. For each revision the p95 is the inverse of the marginal
uniform-device, uniform-warm-run CDF at 0.95. A balanced retained design makes the
empirical CDF the pooled row CDF. At fixed device count the estimator can be coarse
in the upper tail. Averaging device quantiles would define a different target.
Resampling an integer vector of device multiplicities gives each selected device
all its warm measurements in both periods, including its realized order. Percentile
endpoints use type 7 on bootstrap statistics. The p95 statistic inside each resample
uses type 1. The paired t interval uses D−1 degrees of freedom and is approximate
for skewed device differences. A cluster bootstrap also needs enough independent
devices to represent their population. The `iid_runs` comparator breaks the pairing.

The study design, assumptions, performance denominators and computational budgets
are specified in [Experiments](EXPERIMENTS.md). The numerical truth for each latency
metric is derived in [the crossover lesson](../lessons/14_latency_case_study.md).

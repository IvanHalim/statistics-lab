# Discussion solutions

These are reasoning answers to each lesson's exercise, not additional hidden dependencies.

**00 — 100% coverage.** An interval covering every real number has perfect coverage
and almost no decision value. Consider width and target coverage together. A finite
simulation that observes no failures still has uncertainty about the failure rate;
the Wilson interval captures that. Model mismatch remains outside simulation error.

**01 — Shrinkage MSE.** The proposed estimator is a weighted average of the sample
mean and 1. At true mean 1 it is unbiased and its variance is reduced by the squared
weight on the sample mean. At true mean 5 it is biased toward 1; compare that squared
bias with the variance reduction. At large n the fixed five-observation contribution
vanishes, so the estimator remains consistent under finite-mean assumptions.

**02 — Transforming intervals.** A one-to-one monotone transform maps the same
coverage event to the transformed parameter; reciprocal reverses endpoint order.
The delta method instead constructs a local normal approximation and need not retain
exact finite-sample coverage. A parameter near a boundary is especially problematic.

**03 — Practical significance.** Report the effect and interval in useful units,
compare with a predeclared performance threshold, and inspect measurement quality,
study design, repeated-device dependence, and relevant latency tails. A tiny p-value
for 1 ms does not establish that the release meaningfully improves user experience.

**04 — Paired data.** Measurements on the same patient are dependent. Preserve pairs
when resampling subjects, or analyze paired differences. An independent-groups label
permutation destroys the design. A within-pair sign swap requires the appropriate
randomization or symmetry null; it is not justified automatically by mean equality.

**05 — Collinearity.** Correlated predictors can trade coefficient values while
producing similar predictions over the observed predictor region. Coefficient
uncertainty is large in those tradeoff directions. Extrapolation outside that region
may still be unstable even when in-sample prediction is adequate.

**06 — Poisson variance.** A mean model can be useful even when variance exceeds the
Poisson mean. Model-based Poisson standard errors then commonly understate
uncertainty. Quasi-likelihood, robust covariance, or a negative-binomial model may
be appropriate after examining the source of dispersion; none is implemented as a
custom extension here.

**07 — Posterior predictive checks.** The observations are used both to update the
parameters and to define the discrepancy being compared. Posterior predictive tail
fractions generally are not uniform under repeated sampling. Interpret them as
model-checking summaries, not as automatically calibrated hypothesis-test p-values.

**08 — Partial versus complete pooling.** Complete pooling sets all group parameters
equal. Partial pooling allows genuine differences, with the amount of shrinkage
depending on observation uncertainty and the inferred between-group variation.
Noisy groups typically borrow more information. The variance prior matters with few groups.

**09 — Outcome selection.** The analysis includes the search over 20 outcomes, not
just the one finally reported. Under independent null p-values, the chance at least
one is below .05 is 1 − .95^20, about 64%. State the tested family and use an
appropriate multiplicity procedure or a prespecified primary outcome.

**10 — More imputations.** More draws make a given imputation model's pooled estimates
less noisy. They do not change whether that model's MAR assumption or conditional
outcome distribution is plausible. Sensitivity to MNAR departures addresses a
different uncertainty from finite-imputation Monte Carlo variation.

**11 — Simultaneous bands.** A pointwise interval protects one prespecified threshold.
A simultaneous band protects the entire collection of thresholds at once, a more
demanding coverage event. DKW is conservative and distribution-free for IID observations.

**12 — Omnibus versus coordinate tests.** The joint test uses covariance geometry and
can detect a combination of changes. Adjusted individual tests ask separate coordinate
questions with their own rejection regions. Their rejection decisions need not match.

**13 — Informative censoring.** Preferential removal of fragile devices leaves a more
durable risk set, which can make survival look too high. The observed censoring pattern
alone generally cannot identify the missing failure times or fix the bias.

**14 — Repeated devices.** Define within-device new-minus-old differences and account
for randomized order and possible carryover. Use paired analysis or an appropriate
mixed/clustered model. Bootstrap whole devices with all their measurements, preserving
the within-device relationship; do not treat each run as independent.

## Worked extensions

- **04.** Reflecting percentile endpoints (3, 12) about 6 gives (0, 9). The basic
  construction reverses the estimated errors and can cross a parameter boundary.
- **05.** For a future response, independent residual variance adds to the variance
  of the estimated mean. Extra training observations can narrow the mean band while
  substantial individual prediction uncertainty remains.
- **06.** With one success at +1 and one failure at −1, increasing a positive slope
  always increases both observations' assigned probabilities. A finite maximizer
  does not exist. Small Newton weights signal loss of information in that direction.
- **08.** Holding the between-group variance fixed, the weight on group j's own
  observation is t/(t+s_j²). Sampling t and the common mean propagates uncertainty
  about how much information each group should borrow.
- **10.** Completing outcomes with a fixed regression line removes the shared
  coefficient-uncertainty term. Filling them deterministically removes the
  residual term too. Increasing m only reduces finite-imputation noise.
- **14.** With infinitely many warm runs on the same devices, device responses
  and realized orders still vary across a fresh device sample. Doubling devices
  and doubling warm runs therefore buy different precision for a population mean.
  Inspect the design experiment for the corresponding p95 results.

# Reading the simulation studies

Each repetition starts with a new synthetic dataset. Methods within a comparison
receive the same observations and missingness mask. Bootstrap methods for a sample
mean also share the same resampled statistics. Monte Carlo uncertainty across
**datasets** measures the precision of estimated performance. Increasing the
number of resamples within one dataset addresses a different source of variation.
The design follows the aims, generating mechanisms, estimands, methods and
performance-measures framework. [Morris, White and Crowther](https://doi.org/10.1002/sim.8086)

## Population targets and experiments

| Experiment | Data-generating population and estimand | Comparison |
|---|---|---|
| IID mean | At n = 12 and 48, sample independently from standard normal (mean 0), unit-rate exponential (mean 1), or Bernoulli(0.15) (mean 0.15). | Nominal 95% t, percentile, basic and BCa intervals. The binary case exposes tied and constant samples. |
| Regression slope | At n = 36, $Y=1+0.5x+\sigma(x)Z$, $Z$ standard normal. The slope is 0.5 in every design. | Classical and HC3 OLS coefficient intervals with residual-df t quantiles. |
| Missing outcome | At n = 100, $X,E$ are independent standard normals and $Y=5+2X+E$. Target the marginal population mean 5. Only Y can be missing. | Complete-case t interval, normal-regression MI with X, and MI with only an intercept. All completed means use Rubin pooling. |
| Randomized crossover | Each device receives both revisions, with one discarded cold run per period. The analysis population draws one device, one randomized period and one warm run. | Paired t for the mean, whole-device percentile bootstrap for the mean and marginal p95, and naive IID-run bootstrap for both. |
| Stopping | At ten looks (20 to 200 per arm), compare independent unit-normal arms with mean difference 0 or 0.4. | Fixed-final, first unadjusted crossing, and first Bonferroni crossing of two-sided Welch tests. |

**Regression designs.** In the constant-noise design, x is an equally spaced grid
from −1 to 1 and $\sigma=1$. The heteroskedastic design uses the same grid with
$\sigma(x)=0.4+|x|$. The high-leverage design replaces the largest x with 5 and
retains that variance function. The rare-indicator design draws x independently
as Bernoulli(0.06) and uses unit noise. An empty arm makes the design singular.
A singleton arm has leverage one and leaves the HC3 variance unidentified.
The same standard normal errors drive all four designs within a repetition.

**Observation mechanism.** Generate one independent uniform U per row and observe
Y when U is below the following probability. Reuse X, E, Y and U across mechanisms.

| Mechanism | Probability of observing Y | Interpretation |
|---|---|---|
| MCAR | 0.65 | Selection is independent of the measurements. |
| MAR | $\mathrm{logit}^{-1}(0.7-1.2X)$ | Selection depends on observed X. Omitting X from the imputer loses the selection information. |
| MNAR | $\mathrm{logit}^{-1}(0.7-1.2X-1.4E)$ | Given X, selection still depends on the residual in the unobserved outcome. Conditioning on X alone leaves selection bias. |

The intercept-only imputer is a deliberate omission of the outcome predictor.
Under MCAR, the marginal outcome happens to be normal. Under MAR, its observed
distribution is selected. When every row is observed, all three procedures return
the ordinary complete-data interval. An unidentified observed-row regression
returns a recorded failure.

**Latency design.** In each repetition generate a 32-device, 12-warm-run parent
study and select three nested subsets. The 16×6 baseline costs 192 warm runs.
16×12 and 32×6 each cost 384. More devices require more cold starts. The two targets
have different population truths because device-specific revision response and
larger new-revision run noise change the upper tail. Means integrate lognormal
moments. A root solve inverts the two-period mixture CDF for each p95.
`device_allocation.csv` compares the two equal-warm-run budgets on paired
repetitions. [Measurement model and estimands](../lessons/14_latency_case_study.md)

**Stopping.** At an early crossing report the estimate and interval available then.
A path without a crossing reports its last look. The adjusted interval uses
$1-0.05/10$ at each selected look. Rejection always refers to zero difference.
`peeking_at_stop.csv` reports bias, coverage, width, average per-arm sample size,
rejection and paired excess rejection over the fixed rule. These results use 2,000
paired datasets per effect and seed 301. Reusing the noise across effects is
intentional. The historical fixed-versus-peeking table remains reproducible.

## What each output measures

- `replicates.csv.gz` has one row per attempted method, dataset and target, including
  rep ID, data and analysis seeds, truth, tested null, endpoints and any error.
  An analysis seed of NA denotes a deterministic fit. Unexpected errors in the
  balanced crossover generator or data pipeline abort the experiment.
- `performance.csv` includes every group even when a method returns no intervals.
  `coverage_all` is the count of returned intervals containing truth divided by
  **attempts**. `coverage_success` divides the same count by **successes**.
  `reject_all` counts returned intervals excluding the stated null. A failed
  interval contributes to neither event. The three counts reconcile when the
  tested null equals truth. `below_all` counts upper endpoints below the cutoff.
- For the mean, slope and missing-data studies the tested null equals the population
  truth, so rejection measures false positives. For latency the cutoffs are −50 ms
  for the mean and 0 ms for p95. The underlying truths differ from those cutoffs.
  The directional `below_all` is the frequency of meeting the practical criterion.
- Bias, RMSE and average width describe **returned intervals**. For successful error
  values $e_i$, bias is their mean and RMSE is $\sqrt{\overline{e^2}}$.
  A sample mean's MCSE is its replicate SD divided by the square root of its
  denominator. RMSE uses the delta approximation
  $\mathrm{SE}(\overline{e^2})/(2\,\mathrm{RMSE})$. Undefined quantities are NA.
- Event rates have binomial plug-in MCSE $\sqrt{\hat p(1-\hat p)/N}$ with N attempts.
  The coverage table also gives 95% Wilson limits, including when every trial has
  the same outcome. A zero plug-in MCSE at a boundary is possible with finite N.
  `failures.csv` counts failures by reason. Zero-width returned intervals remain
  visible in width and coverage. They are distinct from computational errors.
- `paired_coverage.csv` subtracts each study's comparison method on the *same*
  repetition. Its MCSE uses the SD of these paired indicator differences. Use this
  column to judge a method difference, since marginal MCSEs omit the covariance.
  Figure bars are Wilson intervals for coverage and approximate 95% Monte Carlo
  intervals for average bias and width. They show simulation precision.

## Reproduce a run

```sh
Rscript --vanilla scripts/run_experiments.R smoke
Rscript --vanilla scripts/run_experiments.R reference
Rscript --vanilla scripts/run_experiments.R full
Rscript --vanilla scripts/regenerate_results.R
```

| Profile | Datasets per scenario | Resamples per interval | Imputations per fit |
|---|---:|---:|---:|
| smoke | 12 | 99 | 5 |
| reference | 400 | 499 | 25 |
| full | 2,000 | 1,999 | 60 |

A second argument sets the study output directory. The default is
`reports/studies/<profile>/`. Each directory records parameters and R session
information. Each dataset seed is a deterministic function of study, design and
rep ID in `scripts/run_experiments.R`. Resampling/imputation seeds use a separate
offset. The reference profile supplies the capstone's portable teaching table.
Smoke is for exercising the pipeline. Reference and full use overlapping datasets
and different inner budgets, so their estimates should not be combined as
independent evidence. Full is a separate CPU-only command.

To audit a stored profile without rerunning the simulation, use
`Rscript --vanilla scripts/check_study_results.R reports/studies/full`. The audit
reads the replicate rows, reconstructs the event counts and continuous performance
measures, and checks them against each published method/scenario row.

Read the [reference comparisons](../reports/studies/reference/performance.csv),
[full comparisons](../reports/studies/full/performance.csv) and
[stopped-interval estimates](../reports/peeking_at_stop.csv).

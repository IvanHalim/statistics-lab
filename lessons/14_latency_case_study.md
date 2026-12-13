# 14 · Case study: what does a performance measurement justify?

**Question:** Does the measured difference between two software revisions look
practically meaningful, and how sensitive is that conclusion to the analysis?

This is a **synthetic** startup-latency study, inspired by software measurement work.
The first experiment contains 240 independent devices, each measured once. Revision is randomly
assigned in the simulation; load and device age vary. The generating revision
effect is −90 ms. This known value is for validation, not something an analyst
would know in a real experiment.

Before inspecting outcomes, we define the estimand as the mean difference
new − old, and a practical improvement threshold of at least 50 ms. Real repeated
device runs would require paired or clustered analysis; this independent-device
example does not model them.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 100, digits = 5)
par(bg = "white")
d <- simulate_latency(n = 240, seed = 314)
print(head(d))
print(aggregate(latency_ms ~ revision, d, function(x) c(n = length(x), mean = mean(x), sd = sd(x))))
boxplot(latency_ms ~ revision, data = d, names = c("Old", "New"), col = c("#c9e2e7", "#ebc490"),
        ylab = "Startup latency (ms)", main = "Synthetic independent-device experiment")
```

## An unadjusted estimate and an adjusted estimate

Welch's interval compares raw means. The regression adjusts for measured age and
load, using HC3 to allow nonconstant noise variance. Randomization is supplied by
the generating process; the regression coefficient alone would not prove causality
for observational release telemetry.

```r
unadjusted <- welch_test(d$latency_ms[d$revision == 1], d$latency_ms[d$revision == 0])
X <- model.matrix(~ revision + device_age + load, d)
adjusted_fit <- ols_fit(X, d$latency_ms, "HC3")
adjusted <- subset(ols_table(adjusted_fit), term == "revision")
print(data.frame(method = c("Welch", "Adjusted HC3"),
                 estimate = c(unadjusted$estimate, adjusted$estimate),
                 lower = c(unadjusted$conf.int[1], adjusted$lower),
                 upper = c(unadjusted$conf.int[2], adjusted$upper), row.names = NULL))
```

## Resample the independent unit: a complete device row

Resampling X and y separately destroys their relationship. A pairs bootstrap samples
rows together. It estimates coefficient uncertainty under IID sampling of device
rows, including the realized predictor distribution.

```r
par(bg = "white")
bootstrap_coefficients <- with_seed(141, replicate(999, {
  index <- sample.int(nrow(d), nrow(d), replace = TRUE)
  ols_fit(X[index, ], d$latency_ms[index])$coefficients["revision"]
}))
bootstrap_interval <- quantile(bootstrap_coefficients, c(0.025, 0.975))
print(bootstrap_interval)
hist(bootstrap_coefficients, breaks = 35, col = "#c9e2e7", border = "white",
     xlab = "Adjusted revision difference (ms)", main = "Pairs-bootstrap uncertainty")
abline(v = c(-90, -50, 0), col = c("#607c58", "#d98c35", "black"), lty = c(1, 2, 3))
```

## Report the decision criterion separately from the p-value

We call the practical target supported only when the entire two-sided 95% HC3
interval is below −50 ms. This is a conservative predeclared criterion, not a
claim that a 95% posterior probability has been calculated.

```r
par(bg = "white")
decision <- if (adjusted$upper < -50) "Interval supports an improvement exceeding 50 ms" else
  if (adjusted$lower > -50) "Interval does not support the 50 ms target" else
    "Uncertainty spans the 50 ms target; more precision is needed"
cat(sprintf("Adjusted difference: %.1f ms (95%% interval %.1f to %.1f).\n",
            adjusted$estimate, adjusted$lower, adjusted$upper))
cat(decision, "\n")
residuals <- adjusted_fit$residuals
plot(d$load, residuals, pch = 16, cex = 0.6, col = "#195d73", xlab = "Load", ylab = "Residual (ms)")
abline(h = 0, col = "#d98c35")
```

## A second design measures both revisions on each device

The two experiments simulate different populations. For this crossover study, predeclare
the following plan **before looking at its outcomes**.

- Sample 24 independent synthetic devices. Flip one fair coin per device to choose
  old–new or new–old. Start each period with a cold run numbered zero. Exclude it
  by design, then retain exactly 12 warm runs. The second period has a persistent
  2% speedup. Each period starts fresh, with no revision-specific carryover.
- For each revision, draw a device uniformly from its population, a period from
  the randomized order and a warm run uniformly within that device and revision.
  The primary target is the new-minus-old difference in **arithmetic mean**
  milliseconds. A practically useful improvement requires the upper endpoint
  of its two-sided 95% paired-device $t$ interval to lie below −50 ms.
- The secondary target is the difference between **marginal p95s** for those same
  populations of runs. Use the inverse empirical CDF (R quantile type 1) per
  revision. The tail guardrail requires the upper endpoint of a 95% whole-device
  percentile interval to lie below 0 ms. Report the two decisions separately.
  The two marginal intervals have no simultaneous 95% guarantee.
- Also report a whole-device percentile interval for the mean and an intentionally
  naive independent-run bootstrap for both targets. Use 999 resamples. These
  comparisons do not change the predeclared decision rules.

### From the measurement model to population truth

For revision $r=0,1$ and period $p=1,2$, generate log milliseconds as

$$\log Y=\log(1000)+A_i+r[\log(0.91)+B_i]+1_{p=2}\log(0.98)
+1_{\mathrm{cold}}\log(1.25)+\epsilon_{ipr}.$$

The independent device intercept and revision response have SDs 0.14 and 0.18.
Run noise is independent conditional on device and revision, with SD 0.10 (old)
or 0.14 (new). All three noise terms are zero-mean normal on the log scale.
Random device responses persist across runs. Exponentiation produces a right tail.

A warm run at a fixed revision and period is therefore lognormal with log mean
$m_{rp}$ given by the fixed terms and variance $v_r=0.14^2+r\,0.18^2+\sigma_r^2$.
Average $\exp(m_{rp}+v_r/2)$ over the two periods for the mean. For p95 solve
$\tfrac12\sum_p\Phi[(\log q-m_{rp})/\sqrt{v_r}]=0.95$, then difference the two
quantiles. This population calculation is independent of the number of simulated
devices or bootstrap draws.

```r
par(bg = "white")
cross <- simulate_repeated_latency(devices = 24, runs = 12, seed = 1401)
warm <- subset(cross, run > 0)
truth <- repeated_latency_truth()
print(truth)
print(table(first_revision = cross$revision[cross$run == 0 & cross$period == 1]))
print(aggregate(latency_ms ~ period + cold, transform(cross, cold = run == 0), mean))
device <- with(warm, tapply(latency_ms, list(device, revision), mean))
plot(c(0, 1), range(device), type = "n", xaxt = "n", xlab = "Revision",
     ylab = "Device mean warm latency (ms)", main = "Two measurements of each device mean")
axis(1, 0:1, c("Old", "New"))
segments(0, device[, 1], 1, device[, 2], col = "#1c677c80")
points(rep(0:1, each = nrow(device)), c(device), pch = 16, cex = 0.55)
```

The revision multiplier 0.91 refers to a log-location change at a fixed device
response. Greater variability on the new revision can raise the population p95
even when the arithmetic mean falls. A single device need not follow either
population contrast.

### Resample a device together with both periods and all its measurements

Write $d_i=\bar Y_{i,1}-\bar Y_{i,0}$. The paired mean has standard error
$s_d/\sqrt D$. Shared baseline variability cancels partly in a within-device
comparison. Variation in $B_i$ remains. For the tail, pool equally weighted device
CDFs before taking their inverse. Averaging device p95s answers a different question.
Equal run counts give each row equal weight here. The analysis checks balance before
using that identity.

```r
D <- nrow(device)
diffs <- device[, 2] - device[, 1]
ref_mean <- t.test(diffs)
q95 <- function(z) unname(quantile(z, 0.95, type = 1))
by_device_p95 <- with(warm, tapply(latency_ms, list(device, revision), q95))
p95 <- with(warm, q95(latency_ms[revision == 1]) - q95(latency_ms[revision == 0]))
print(c(mean_of_device_p95_differences = mean(by_device_p95[, 2] - by_device_p95[, 1]),
        marginal_p95_difference = p95))
# One resample. Repeated device IDs must contribute their full block each time.
blocks <- split(warm, factor(warm$device, levels = seq_len(D)))
ids <- with_seed(1402, sample.int(D, D, replace = TRUE))
resample <- do.call(rbind, blocks[ids])
print(c(distinct_devices = length(unique(ids)), paired_mean_draw = mean(diffs[ids]),
        marginal_p95_draw = with(resample, q95(latency_ms[revision == 1]) - q95(latency_ms[revision == 0]))))
stopifnot(nrow(resample) == nrow(warm))
```

```r
intervals <- paired_latency(cross, B = 999, seed = 1402)
print(intervals)
primary <- subset(intervals, target == "mean" & method == "paired_t")
guardrail <- subset(intervals, target == "p95" & method == "device_boot")
stopifnot(max(abs(c(primary$lower, primary$upper) - ref_mean$conf.int)) < 1e-8,
          abs(guardrail$estimate - p95) < 1e-8)
print(c(mean_improvement_supported = primary$upper < -50,
        p95_guardrail_supported = guardrail$upper < 0))
```

**Pseudoreplication demonstration.** `iid_runs` independently resamples warm rows
in each revision. It breaks pairing and treats repeated measurements as new devices.
Ignoring pairing can inflate uncertainty, while ignoring device-specific responses
can reduce it. The balance of these effects depends on the measurement design.
Inspect repeated-sampling coverage to see which dominates here.

### Spend the same extra run budget in two ways

The study generator starts with the same 32 devices and 12 warm runs per revision
in each repetition. Subsets yield 16×6, 16×12 and 32×6 designs. The last two each
spend 384 measured runs across revisions. The 16×12 design doubles runs per existing device. The 32×6 design doubles the
number of independent device responses. Cold starts are additional overhead per device.

```r
evidence <- read.csv(file.path(LAB_ROOT, "reports", "studies", "reference", "performance.csv"))
designs <- subset(evidence, study == "latency" & method %in% c("device_boot", "iid_runs"),
                  select = c(scenario, target, method, attempts, failures, width_success,
                             width_mcse, coverage_all, coverage_mcse, below_all))
print(designs, row.names = FALSE)
```

The width columns are in milliseconds. `coverage_all` divides covered intervals
by every attempted dataset. `below_all` counts intervals wholly below the practical
cutoff for that target. An inconclusive guardrail in one sample leaves tail safety
unresolved. Results describe this synthetic design only.

**Exercise.** If collecting more runs on the same devices were nearly free, could
that replace recruiting new devices for the mean target? **Solution.** As runs
accumulate, each device's conditional means become precise. The sample still
contains only $D$ independent device responses and randomized orders. Their spread
limits precision about the device population. Additional runs can help estimate a
tail on the observed devices, while additional devices expose variation in tail
response across the population.

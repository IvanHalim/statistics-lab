# 14 · Case study: what does a performance measurement justify?

**Question:** Does the measured difference between two software revisions look
practically meaningful, and how sensitive is that conclusion to the analysis?

This is a **synthetic** startup-latency study, inspired by software measurement work.
It contains 240 independent devices, each measured once. Revision is randomly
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

## What this study leaves unresolved

The simulation has no missing outcomes, clock errors, correlated repeat runs,
distribution shift, selection into revision groups, or multiple performance metrics.
A real release investigation should address those features before applying these
intervals. A tail-latency target such as p95 is a different estimand and needs its
own analysis and sample-size considerations.

**Exercise:** Rewrite the analysis plan if each device runs both revisions in
randomized order. What should change in the estimator, uncertainty calculation,
and bootstrap sampling unit?

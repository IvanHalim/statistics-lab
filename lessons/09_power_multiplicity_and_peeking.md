# 09 · Study design, power, multiplicity, and optional stopping

**Question:** How do decisions made before or during an experiment change its error rates?

Power is the probability a specified procedure rejects a null under a specified
alternative. It depends on effect size, noise, sample size, and the analysis rule.
For equal-size independent normal groups with a common variance, the two-sided
t statistic has noncentrality $|\delta|/(\sigma\sqrt{2/n})$ and $2n-2$ degrees of freedom.
Both tails are included in this lab's calculation.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
n_required <- sample_size_two_sample(effect = 0.4, sd = 1, power = 0.8)
print(c(per_arm = n_required, total = 2 * n_required,
        achieved_power = power_two_sample(n_required, 0.4)))
sizes <- seq(10, 160, 5)
plot(sizes, sapply(sizes, power_two_sample, effect = 0.4), type = "l", lwd = 2,
     col = "#195d73", ylim = c(0, 1), xlab = "Sample size per arm", ylab = "Power")
abline(h = 0.8, v = n_required, lty = 2, col = "#d98c35")
```

Plan around a meaningful effect, not the noisy effect estimate from a small pilot.
These formulas do not cover clustering, unequal allocation, attrition, or sequential
analysis. Such designs require their own calculations.

## Families of hypotheses

Holm targets the probability of at least one false rejection (FWER) and is valid
under arbitrary dependence if individual p-values are valid. BH targets expected
false discovery proportion (FDR) under independence or appropriate positive dependence.
BY handles more general dependence conservatively. FDR is not the probability that
each rejected hypothesis is false.

```r
p <- c(0.001, 0.014, 0.021, 0.049, 0.12, 0.8)
print(data.frame(raw = p, Holm = adjust_pvalues(p, "holm"),
                 BH = adjust_pvalues(p, "BH"), BY = adjust_pvalues(p, "BY")))
stopifnot(max(abs(adjust_pvalues(p, "BH") - p.adjust(p, "BH"))) < 1e-12)
```

In the simulation below, 20 of 100 tests have true effects. Each dataset gives a
false-discovery proportion $V/\max(R,1)$ and a false-positive indicator $I(V>0)$.
We average these different quantities to estimate FDR and FWER.

```r
sim <- with_seed(91, replicate(1500, {
  truth <- c(rep(FALSE, 80), rep(TRUE, 20))
  z <- rnorm(100, mean = ifelse(truth, 3, 0))
  p <- 2 * pnorm(-abs(z))
  vapply(c("holm", "BH"), function(method) {
    rejected <- adjust_pvalues(p, method) < 0.05
    V <- sum(rejected & !truth); R <- sum(rejected)
    c(FDP = V / max(R, 1), any_false = V > 0, power = mean(rejected[truth]))
  }, numeric(3))
}))
summary <- apply(sim, c(1, 2), mean)
mcse <- apply(sim, c(1, 2), sd) / sqrt(dim(sim)[3])
print(summary)
print(mcse)
```

## Peeking changes the procedure

The next experiment reuses each accumulating dataset at all looks. Redrawing an
independent dataset at every look would answer a different question. The final-look
rule, unadjusted stop-on-significance rule, and Bonferroni-over-looks rule are distinct tests.

```r
par(bg = "white")
peeking <- simulate_peeking(looks = seq(20, 200, 20), reps = 1500, seed = 92)
print(peeking)
barplot(peeking$estimate, names.arg = c("Fixed", "Peeking", "Adjusted"),
        col = c("#195d73", "#d98c35", "#607c58"), ylim = c(0, 0.3),
        ylab = "Estimated null rejection rate", main = "The analysis rule is part of the design")
abline(h = 0.05, lty = 2)
```

Bonferroni across a prespecified finite set of looks is conservative and simple;
this is not an implementation of efficient group-sequential boundaries or always-valid inference.

### Estimate the effect at the time you stop

Simulate a population mean difference of 0.4 with unit normal noise in each arm.
Every rule receives the same accumulating observations. At the selected look,
report the difference, its interval and the per-arm sample size. The Bonferroni
rule uses its per-look adjusted interval. For unadjusted peeking, unusually
large early estimates preferentially trigger stopping.

```r
trials <- simulate_peeking(reps = 400, seed = 93, effect = 0.4, return_trials = TRUE)
performance <- lapply(split(trials, trials$method), function(g) {
  hit <- g$lower <= 0.4 & g$upper >= 0.4
  c(attempts = nrow(g), bias = mean(g$estimate) - 0.4, bias_mcse = sd(g$estimate) / sqrt(nrow(g)),
    coverage = mean(hit), coverage_mcse = sd(hit) / sqrt(nrow(g)),
    power = mean(g$reject), mean_per_arm = mean(g$n_per_arm))
})
print(do.call(rbind, performance))
```

**Exercise:** If you try 20 outcomes and report only the smallest p-value, why is
the reported analysis incomplete even if you never looked at results early?

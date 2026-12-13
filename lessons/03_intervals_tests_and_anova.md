# 03 · Confidence intervals, tests, and ANOVA

**Question:** What does a statistically significant result establish, and what does it leave open?

Under IID normal sampling, $(\bar X-\mu)/(S/\sqrt n)$ has a t distribution with
$n-1$ degrees of freedom. Outside that model the t procedure can be an approximation.
For independent groups with different variances, Welch's procedure estimates each
variance separately and uses a Satterthwaite degrees-of-freedom approximation.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
x <- with_seed(31, rnorm(35, mean = 102, sd = 12))
y <- with_seed(32, rnorm(50, mean = 97, sd = 5))
custom <- welch_test(x, y)
print(custom)
reference <- t.test(x, y)
stopifnot(isTRUE(all.equal(custom$p.value, reference$p.value)))
```

The estimate is always **mean(x) − mean(y)**. A p-value is a tail probability under
the null model, not the probability the null is true. A 95% confidence interval
describes long-run behavior of a procedure, not a 95% posterior probability for
the fixed parameter in this realized interval.

## Coverage is an observable property in a simulated world

```r
par(bg = "white")
coverage <- do.call(rbind, lapply(c(5, 15, 50, 200), function(n)
  simulate_coverage(n, reps = 1500, distribution = "exponential", seed = 30 + n)))
print(coverage)
plot(coverage$n, coverage$estimate, ylim = c(0.8, 1), type = "b", pch = 19,
     col = "#195d73", xlab = "Sample size", ylab = "Estimated coverage")
arrows(coverage$n, coverage$lower, coverage$n, coverage$upper, angle = 90, code = 3, length = 0.04)
abline(h = 0.95, lty = 2, col = "#d98c35")
```

## Proportions at the boundary

The Wald interval $\hat p\pm z\sqrt{\hat p(1-\hat p)/n}$ collapses at zero observed
events. The Wilson interval inverts a score test and remains informative.

```r
print(rbind(no_events = wilson_interval(0, 20), one_event = wilson_interval(1, 20),
            ten_events = wilson_interval(10, 20)))
```

## One-way ANOVA and post-hoc comparisons

ANOVA partitions variability into between-group and within-group components.
Its F reference assumes independent normal errors with a common variance.
Rejection says at least one mean differs; it does not identify which pairs.
Tukey intervals address the family of pairwise comparisons under the same model.

```r
par(bg = "white")
d <- datasets::PlantGrowth
print(anova_oneway(d$weight, d$group))
model <- aov(weight ~ group, data = d)
print(summary(model))
print(TukeyHSD(model))
boxplot(weight ~ group, data = d, col = c("#c9e2e7", "#ebc490", "#b6ccb1"),
        ylab = "Dried plant weight", main = "PlantGrowth: inspect the data as well as the test")
```

**Exercise:** A huge sample produces a small p-value for a 1 ms difference.
What additional information would you need before changing a software release?

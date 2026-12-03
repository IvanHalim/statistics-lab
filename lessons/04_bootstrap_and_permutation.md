# 04 · Bootstrap uncertainty and permutation evidence

**Question:** Can we approximate inference when a convenient sampling formula is unavailable?

The nonparametric bootstrap replaces the unknown population distribution with the
empirical distribution, then resamples observations with replacement. For IID data,
this often approximates an estimator's sampling distribution. It is not a universal
repair for dependence, selection bias, tiny samples, or nonregular estimators.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
x <- with_seed(41, rlnorm(60, meanlog = 0, sdlog = 0.7))
fits <- lapply(c("percentile", "basic", "bca"), function(method)
  bootstrap_ci(x, statistic = mean, B = 1999, method = method, seed = 42))
print(do.call(rbind, lapply(fits, function(f)
  data.frame(method = f$method, estimate = f$estimate, lower = f$conf.int[1], upper = f$conf.int[2], se = f$se))))
hist(fits[[1]]$draws, breaks = 40, col = "#c9e2e7", border = "white",
     main = "Bootstrap distribution of a mean", xlab = "Bootstrap estimate")
abline(v = fits[[1]]$estimate, col = "#d98c35", lwd = 2)
```

## Three interval constructions

- **Percentile:** use bootstrap quantiles directly.
- **Basic:** reflect bootstrap quantiles around the original estimate.
- **BCa:** adjust percentile levels using a bias correction and a jackknife
  acceleration. This implementation uses half-weight for ties in the bias correction.

For BCa, $a=\sum_i(\bar\theta_{(-)}-\hat\theta_{(-i)})^3 /
[6\{\sum_i(\bar\theta_{(-)}-\hat\theta_{(-i)})^2\}^{3/2}]$.
The denominator can be zero for a degenerate statistic; the implementation refuses
to fabricate an acceleration in that situation.

```r
median_fit <- bootstrap_ci(x, statistic = median, method = "percentile", seed = 43)
print(median_fit[c("estimate", "conf.int", "se")])
degenerate_message <- tryCatch(bootstrap_ci(rep(2, 8), method = "bca"), error = conditionMessage)
print(degenerate_message)
```

## Permutation tests use a different hypothetical world

A label permutation asks how unusual the observed statistic is under **exchangeability**.
For arbitrary observational groups, equality of means alone does not imply
exchangeability: distributions may have different variances or shapes. The raw
mean-difference permutation test is exact for interchangeable observations under
the null, or under a randomized assignment with a sharp no-effect null.

```r
exact <- permutation_test(c(1, 2), c(3, 4))
print(exact[c("estimate", "p.value", "permutations")])
stopifnot(abs(exact$p.value - 1 / 3) < 1e-12)
a <- with_seed(44, rnorm(25, 0.4, 1))
b <- with_seed(45, rnorm(25, 0, 1))
mc <- permutation_test(a, b, exact = FALSE, B = 4999, seed = 46)
print(mc[c("estimate", "p.value", "permutations")])
hist(mc$draws, col = "#c9e2e7", border = "white", main = "Permutation null distribution",
     xlab = "Permuted difference in means")
abline(v = mc$estimate, col = "#d98c35", lwd = 2)
```

Exact enumeration counts all assignments, including the observed one. Monte Carlo
permutation uses $(b+1)/(B+1)$, where $b$ is the number of simulated statistics at
least as extreme. This avoids zero p-values caused only by finite computation.

**Exercise:** If each patient is measured before and after treatment, why is shuffling
all observations across two independent groups inappropriate? What unit should a
paired bootstrap resample?

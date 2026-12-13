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

## Build the empirical experiment by hand

Take three measurements, 1, 2 and 9. The empirical distribution puts mass $1/3$ on
each observation. Drawing three times independently gives $3^3=27$ equally likely
**ordered** samples. The sample $(1,1,9)$ and its two reorderings each get their own
probability. Listing unique averages with equal weights would change the distribution.

```r
tiny <- c(1, 2, 9)
indices <- expand.grid(i = 1:3, j = 1:3, k = 1:3)
exact_means <- rowMeans(matrix(tiny[as.matrix(indices)], ncol = 3))
print(data.frame(value = as.numeric(names(table(exact_means))),
                 probability = as.vector(table(exact_means)) / 27))
empirical_se <- sqrt(mean((exact_means - mean(tiny))^2))
analytic_se <- sqrt(mean((tiny - mean(tiny))^2) / length(tiny))
sampled <- bootstrap_ci(tiny, B = 4999, seed = 421)
print(c(enumerated = empirical_se, analytic = analytic_se, simulated = sampled$se))
stopifnot(abs(empirical_se - analytic_se) < 1e-12)
```

That enumeration is exact *conditional on the empirical distribution*. A population
with a long unobserved tail could give the same three observations. More resamples
reduce simulation noise conditional on those measurements.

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

## Reconstruct the endpoints on one set of resamples

Write $q_p^*$ for a quantile of the resampled statistic. The percentile interval uses
$[q_l^*,q_u^*]$. To get the basic interval, approximate the sampling error
$\hat\theta-\theta$ by $\hat\theta^*-\hat\theta$, then solve the two inequalities for
$\theta$. The endpoints reverse order and become $[2\hat\theta-q_u^*,2\hat\theta-q_l^*]$.

BCa estimates median bias by the normal score $z_0$ of the fraction of draws below the
observed estimate, counting ties by halves. Leave out each measurement in turn.
A large change in the estimate identifies an influential observation. With
$u_i=\bar\theta_{(-)}-\hat\theta_{(-i)}$, the signed cubed influences determine the
acceleration $a$. At each nominal normal quantile $z$, read the empirical distribution
at $\Phi[z_0+(z_0+z)/(1-a(z_0+z))]$. Here is a skewed sample where the endpoint
probabilities are visible.

```r
v <- c(1, 2, 3, 4, 6, 15, 28)
b <- bootstrap_ci(v, B = 1999, method = "bca", seed = 422)
leave_one <- vapply(seq_along(v), function(i) mean(v[-i]), numeric(1))
u <- mean(leave_one) - leave_one
acc <- sum(u^3) / (6 * sum(u^2)^1.5)
midrank <- mean(b$draws < mean(v)) + 0.5 * mean(b$draws == mean(v))
z0 <- qnorm(midrank)  # strictly interior for this sample
z <- qnorm(c(0.025, 0.975))
adjusted <- pnorm(z0 + (z0 + z) / (1 - acc * (z0 + z)))
ordinary <- unname(quantile(b$draws, c(0.025, 0.975), type = 7))
print(data.frame(omitted = v, jackknife_mean = leave_one, influence = u))
print(rbind(percentile = ordinary, basic = 2 * mean(v) - rev(ordinary),
            bca = unname(quantile(b$draws, adjusted))))
print(c(z0 = z0, acceleration = acc, lower_probability = adjusted[1], upper_probability = adjusted[2]))
stopifnot(isTRUE(all.equal(acc, b$acceleration)), max(abs(adjusted - b$probs)) < 1e-12,
          max(abs(quantile(b$draws, adjusted) - b$conf.int)) < 1e-10)
```

The large observation has the largest positive influence. If all leave-one-out
statistics coincide, the denominator vanishes. Even a finite BCa interval can rely
on just a few extreme bootstrap draws. The implementation clips the bias fraction
to $[1/(2B),1-1/(2B)]$ and reports an error for a pole in the adjustment.

**Exercise.** Predict the basic interval if the percentile endpoints are 3 and 12
and the estimate is 6. **Solution.** The errors run from −3 to +6. Subtracting them
from 6 yields $[0,9]$. The lower endpoint can cross a physical boundary even when
every observed measurement is positive.

## Permutation tests use a different hypothetical world

A label permutation asks how unusual the observed statistic is under **exchangeability**.
For arbitrary observational groups, equality of means alone does not imply
exchangeability: distributions may have different variances or shapes. The raw
mean-difference permutation test is exact for interchangeable observations under
the null, or under a randomized assignment with a sharp no-effect null.

```r
par(bg = "white")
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

## An instrument with a large reading offset

Suppose both channels include the same large baseline. There are 20 assignments
of three of six readings to group one. Only the two assignments placing all low
or all high readings together are as extreme as the observed difference of −10.
Subtracting the common origin before calculating either mean preserves the contrast.
A tolerance based on the absolute readings could count many genuinely less extreme
assignments as ties. Check the extremes against the combinatorial result.

```r
readings <- function(offset) {
  f <- permutation_test(offset + 0:2, offset + 10:12)
  c(contrast = f$estimate, p = f$p.value, assignments = f$permutations)
}
print(rbind(original = readings(0), offset = readings(1e15)))
stopifnot(readings(1e15)["p"] == 2 / choose(6, 3))
```

At still larger offsets the input representation itself may round two distinct
readings to the same double. Centering can preserve the differences supplied by
the instrument only while those differences survive that rounding.

**Exercise:** If each patient is measured before and after treatment, why is shuffling
all observations across two independent groups inappropriate? What unit should a
paired bootstrap resample?

# 10 · Robustness, missing data, and sensitivity

**Question:** How much does a conclusion depend on a few observations or on the data we did not see?

Huber's location estimator solves a clipped-score equation. Its influence grows
linearly near the center and is bounded in the tails. This implementation fixes scale
at the normal-consistent MAD and iteratively reweights observations. It is not a
general-purpose robust regression or a mean estimator for every skewed distribution.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
clean <- with_seed(101, rnorm(100))
contaminated <- c(clean, 20, 40, 80)
print(rbind(clean = c(mean = mean(clean), median = median(clean), Huber = huber_location(clean)$estimate),
            contaminated = c(mean = mean(contaminated), median = median(contaminated), Huber = huber_location(contaminated)$estimate)))
outlier <- seq(0, 100, length.out = 80)
estimates <- vapply(outlier, function(v) c(mean = mean(c(clean, v)), Huber = huber_location(c(clean, v))$estimate), numeric(2))
matplot(outlier, t(estimates), type = "l", lty = 1, col = c("#d98c35", "#195d73"),
        xlab = "One additional observation", ylab = "Location estimate", main = "Sensitivity to one observation")
legend("topleft", rownames(estimates), lty = 1, col = c("#d98c35", "#195d73"), bty = "n")
```

## Missingness is a statistical assumption

- **MCAR:** missingness is independent of observed and unobserved values.
- **MAR:** conditional on observed variables, missingness does not depend on the missing value.
- **MNAR:** dependence on the missing value remains after conditioning.

MAR is not testable from the observed data alone. Here we know it because we define
the simulation: outcomes are less likely to be observed at larger, fully observed x.
The marginal complete-case mean is therefore generally biased.

```r
simulated <- with_seed(102, {
  x <- rnorm(500); y <- 5 + 2 * x + rnorm(500)
  observed <- rbinom(500, 1, plogis(0.7 - 1.2 * x)) == 1
  incomplete <- y; incomplete[!observed] <- NA
  list(x = x, truth = y, incomplete = incomplete)
})
X <- cbind(intercept = 1, x = simulated$x)
mi <- impute_normal_mean(X, simulated$incomplete, m = 60, seed = 103)
print(c(full_sample_mean = mean(simulated$truth), complete_case_mean = mean(simulated$incomplete, na.rm = TRUE),
        imputed_mean = mi$pooled$estimate, missing_fraction = mi$missing_fraction))
print(mi$pooled)
```

## Proper imputation must propagate model uncertainty

For each completed dataset, we draw a variance from the regression posterior,
draw coefficients conditional on that variance, then draw missing outcomes with
residual noise. Filling all missing rows with fitted values would omit both
parameter and outcome uncertainty.

Rubin's total variance is $T=\bar U+(1+1/m)B$: average within-imputation variance
plus adjusted between-imputation variance. The mean analysis uses sample variance/n
within each completion and a Barnard–Rubin degrees-of-freedom adjustment.

```r
par(bg = "white")
hist(mi$estimates, breaks = 15, col = "#c9e2e7", border = "white",
     xlab = "Completed-data mean", main = "Variation between imputations")
abline(v = mean(simulated$truth), col = "#d98c35", lwd = 2)
print(c(within_variance = mi$pooled$within, between_variance = mi$pooled$between,
        total_variance = mi$pooled$total))
```

## Build one completion, then check its predictive distribution

Fit the observed rows of a ten-point calibration curve. With the flat coefficient
prior and $p(\sigma^2)\propto1/\sigma^2$, the residual sum of squares divided by
$\sigma^2$ has a posterior $\chi^2_{n_o-p}$ distribution. Conditional on a variance
draw, $\beta$ is normal with mean $\hat\beta$ and covariance $\sigma^2 H$, where
$H=(X_o^TX_o)^{-1}$. One sampled $\beta$ applies to *every* missing row in the same
completion. Independent residuals then give those rows their own variation.

```r
z <- 0:11 / 4
cal <- c(2.2, 2.7, 3.5, 2.9, 4.6, 5.0, 4.7, 5.6, 5.5, 6.9, NA, NA)
A <- cbind(1, z)
obs <- !is.na(cal)
fit_obs <- lm(cal ~ z, subset = obs)
H <- unname(summary(fit_obs)$cov.unscaled)
df <- df.residual(fit_obs)
rss <- deviance(fit_obs)
one <- with_seed(104, {
  sigma2 <- rss / rchisq(1, df)
  beta <- coef(fit_obs) + sqrt(sigma2) * drop(t(chol(H)) %*% rnorm(2))
  completed <- cal
  completed[!obs] <- rnorm(sum(!obs), A[!obs, ] %*% beta, sqrt(sigma2))
  c(sigma2 = sigma2, completed_mean = mean(completed), within = var(completed) / length(cal))
})
mc <- impute_normal_mean(A, cal, m = 3000, seed = 104)
print(one)
stopifnot(abs(one["completed_mean"] - mc$estimates[1]) < 1e-12,
          abs(one["within"] - mc$variances[1]) < 1e-12)
```

An independent analytic check is available for this example. Put $c=\sum_{i\in m}x_i$
and $k=$ the number of missing responses. Conditional on $\sigma^2$, the variance
of their **sum** is $\sigma^2(c^THc+k)$. The first term propagates the shared random
regression line. The second propagates independent measurement noise. Integrate over
$\sigma^2$ using $E(\sigma^2\mid y_o)=\mathrm{RSS}/(df-2)$, which requires $df>2$.
Divide by $n^2$ for the variance of the completed sample mean conditional on the
observed rows.

```r
sum_x <- colSums(A[!obs, , drop = FALSE])
parts <- rss / (df - 2) / length(cal)^2 *
  c(parameters = drop(crossprod(sum_x, H %*% sum_x)), residuals = sum(!obs))
pred_mean <- (sum(cal[obs]) + sum(sum_x * coef(fit_obs))) / length(cal)
print(c(parts, predictive_variance = sum(parts), empirical_between = var(mc$estimates)))
stopifnot(abs(mean(mc$estimates) - pred_mean) < 5 * sqrt(sum(parts) / length(mc$estimates)),
          abs(var(mc$estimates) / sum(parts) - 1) < 0.15)
```

The variance of those conditional predictions is only one ingredient in inference
for the **population** mean. For completion $l$, $Q_l$ estimates that mean and
$U_l=s_l^2/n$ estimates its complete-data sampling variance. Average the $Q_l$
and $U_l$ separately. The sample variance $B$ of the $Q_l$ measures how estimates
vary across plausible missing values. The extra $B/m$ allows for using finitely
many imputations. Check the pooled interval using the finite complete-data df.

```r
W <- mean(mi$variances)
B <- var(mi$estimates)
m <- length(mi$estimates)
total <- W + B + B/m
lambda <- (1 + 1/m) * B / total
nu <- length(simulated$x) - 1
observed_df <- nu * (nu + 1) / (nu + 3) * (1 - lambda)
pooled_df <- 1 / (lambda^2 / (m - 1) + 1 / observed_df)
hand_ci <- mean(mi$estimates) + c(-1, 1) * qt(0.975, pooled_df) * sqrt(total)
print(c(within = W, between = B, finite_m = B/m, df = pooled_df))
stopifnot(max(abs(hand_ci - mi$pooled$conf.int)) < 1e-12)
# The observed rows below have no predictor variation to estimate a slope.
print(tryCatch(impute_normal_mean(cbind(1, c(0, 0, 0, 1)), c(1, 2, 4, NA)),
               error = conditionMessage))
```

## A simple MNAR sensitivity calculation

Suppose missing outcomes have a mean that is $\Delta$ above the MAR prediction.
The overall mean shifts by the missing fraction times $\Delta$.
This deterministic sensitivity analysis does not estimate Delta or validate MAR.
We display shifted point estimates only, not pretend that the shift has no uncertainty.

```r
delta <- c(-2, -1, 0, 1, 2)
print(data.frame(delta = delta, adjusted_mean = mi$pooled$estimate + mi$missing_fraction * delta))
```

**Exercise:** Why does increasing the number of imputations reduce Monte Carlo
noise without resolving uncertainty about whether the MAR assumption is correct?

**Worked solution.** Increasing $m$ reduces the simulation contribution $B/m$ and
stabilizes the estimated between-imputation variance. The missing observations still
carry uncertainty even as $m$ grows. If large residual outcomes are systematically
missing, drawing more often from the same MAR model repeats its selection error.

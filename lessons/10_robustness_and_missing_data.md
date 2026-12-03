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
hist(mi$estimates, breaks = 15, col = "#c9e2e7", border = "white",
     xlab = "Completed-data mean", main = "Variation between imputations")
abline(v = mean(simulated$truth), col = "#d98c35", lwd = 2)
print(c(within_variance = mi$pooled$within, between_variance = mi$pooled$between,
        total_variance = mi$pooled$total))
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

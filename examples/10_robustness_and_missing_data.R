# Generated from lessons/10_robustness_and_missing_data.md; edit that source.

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


par(bg = "white")
hist(mi$estimates, breaks = 15, col = "#c9e2e7", border = "white",
     xlab = "Completed-data mean", main = "Variation between imputations")
abline(v = mean(simulated$truth), col = "#d98c35", lwd = 2)
print(c(within_variance = mi$pooled$within, between_variance = mi$pooled$between,
        total_variance = mi$pooled$total))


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


sum_x <- colSums(A[!obs, , drop = FALSE])
parts <- rss / (df - 2) / length(cal)^2 *
  c(parameters = drop(crossprod(sum_x, H %*% sum_x)), residuals = sum(!obs))
pred_mean <- (sum(cal[obs]) + sum(sum_x * coef(fit_obs))) / length(cal)
print(c(parts, predictive_variance = sum(parts), empirical_between = var(mc$estimates)))
stopifnot(abs(mean(mc$estimates) - pred_mean) < 5 * sqrt(sum(parts) / length(mc$estimates)),
          abs(var(mc$estimates) / sum(parts) - 1) < 0.15)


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


delta <- c(-2, -1, 0, 1, 2)
print(data.frame(delta = delta, adjusted_mean = mi$pooled$estimate + mi$missing_fraction * delta))

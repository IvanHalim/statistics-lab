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


hist(mi$estimates, breaks = 15, col = "#c9e2e7", border = "white",
     xlab = "Completed-data mean", main = "Variation between imputations")
abline(v = mean(simulated$truth), col = "#d98c35", lwd = 2)
print(c(within_variance = mi$pooled$within, between_variance = mi$pooled$between,
        total_variance = mi$pooled$total))


delta <- c(-2, -1, 0, 1, 2)
print(data.frame(delta = delta, adjusted_mean = mi$pooled$estimate + mi$missing_fraction * delta))

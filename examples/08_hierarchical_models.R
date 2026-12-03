# Generated from lessons/08_hierarchical_models.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
y <- c(-3.0, -1.0, 0.2, 1.0, 2.8, 5.0)
se <- c(2.5, 0.4, 0.5, 0.7, 1.2, 3.0)
chains <- lapply(81:84, function(seed)
  hierarchical_normal(y, se, draws = 3000, burn = 1500, seed = seed, mu_sd = 5, a0 = 2, b0 = 1))
print(split_rhat(chains))
draws <- do.call(rbind, chains)
theta_columns <- paste0("theta", seq_along(y))
posterior_means <- colMeans(draws[, theta_columns])
print(data.frame(group = seq_along(y), observation = y, known_se = se, partially_pooled = posterior_means))


par(mfrow = c(1, 2))
matplot(sapply(chains, function(x) x[, "mu"]), type = "l", lty = 1,
        col = c("#195d7380", "#d98c3580", "#607c5880", "#a16e8b80"),
        xlab = "Post-warmup iteration", ylab = "mu", main = "Four independently initialized chains")
acf(chains[[1]][, "tau2"], main = "Autocorrelation of tau squared")
par(mfrow = c(1, 1))


limits <- apply(draws[, theta_columns], 2, quantile, probs = c(0.025, 0.975))
plot(seq_along(y), y, pch = 1, ylim = range(c(y, limits)), xlab = "Group", ylab = "Mean",
     main = "Noisy groups borrow more information")
points(seq_along(y), posterior_means, pch = 19, col = "#195d73")
arrows(seq_along(y), limits[1, ], seq_along(y), limits[2, ], angle = 90, code = 3, length = 0.05, col = "#195d73")
legend("topleft", c("Observed estimate", "Posterior mean and 95% interval"), pch = c(1, 19),
       col = c("black", "#195d73"), bty = "n", cex = 0.8)


alternative <- hierarchical_normal(y, se, draws = 5000, burn = 2000, seed = 85,
                                    mu_sd = 5, a0 = 2, b0 = 4)
print(rbind(default = c(mu = mean(draws[, "mu"]), tau2 = mean(draws[, "tau2"])),
            wider_variation_prior = c(mu = mean(alternative[, "mu"]), tau2 = mean(alternative[, "tau2"]))))

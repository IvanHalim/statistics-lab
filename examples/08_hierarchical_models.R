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


first <- with_seed(86, {
  mu <- rnorm(1, 0, 5)
  t <- 1 / rgamma(1, shape = 2, rate = 1)
  w <- t / (t + se^2)
  theta <- rnorm(length(y), w * y + (1 - w) * mu, sqrt(w * se^2))
  precision <- length(y) / t + 1 / 25
  mu <- rnorm(1, sum(theta) / t / precision, 1 / sqrt(precision))
  t <- 1 / rgamma(1, 2 + length(y) / 2, rate = 1 + sum((theta - mu)^2) / 2)
  c(mu, t, theta)
})
sampler_first <- hierarchical_normal(y, se, draws = 2, burn = 0, seed = 86, mu_sd = 5)[1, ]
print(rbind(worked = first, sampler = sampler_first))
stopifnot(max(abs(first - sampler_first)) < 1e-12)


par(bg = "white", mfrow = c(1, 2))
matplot(sapply(chains, function(x) x[, "mu"]), type = "l", lty = 1,
        col = c("#195d7380", "#d98c3580", "#607c5880", "#a16e8b80"),
        xlab = "Post-warmup iteration", ylab = "mu", main = "Four independently initialized chains")
acf(chains[[1]][, "tau2"], main = "Autocorrelation of tau squared")
par(mfrow = c(1, 1))


diag_mean <- mcmc_mean_diagnostics(chains)
print(diag_mean)
print(mcmc_mean_diagnostics(chains, batch_size = 100)[1:2, c("parameter", "ess_mean", "mcse_mean")])
shifted <- chains
shifted[[1]][, "mu"] <- shifted[[1]][, "mu"] + 4
print(c(original_Rhat = unname(split_rhat(chains)["mu"]),
        displaced_Rhat = unname(split_rhat(shifted)["mu"])))


integrated <- function(z) {
  t <- exp(z)
  D <- se^2 + t
  v <- 1 / (1 / 25 + sum(1 / D))
  m <- v * sum(y / D)
  logw <- (log(v) - sum(log(D)) - m^2 / 25 - sum((y - m)^2 / D)) / 2 - 2*z - 1/t
  c(logw = logw, mu = m, tau2 = t)
}
grid_mean <- function(grid) {
  tab <- vapply(grid, integrated, numeric(3))
  weights <- exp(tab["logw", ] - max(tab["logw", ]))
  drop(tab[c("mu", "tau2"), ] %*% (weights / sum(weights)))
}
ref <- grid_mean(seq(-12, 10, length.out = 2001))
ref_fine <- grid_mean(seq(-14, 12, length.out = 4001))
check <- diag_mean[1:2, ]
print(data.frame(parameter = check$parameter, quadrature = ref, sampled = check$mean,
                 error_in_mcse = (check$mean - ref) / check$mcse_mean))
stopifnot(max(abs(ref - ref_fine)) < 1e-7,
          all(abs(check$mean - ref) < 6 * check$mcse_mean))


par(bg = "white")
limits <- apply(draws[, theta_columns], 2, quantile, probs = c(0.025, 0.975))
plot(seq_along(y), y, pch = 1, ylim = range(c(y, limits)), xlab = "Group", ylab = "Mean",
     main = "Noisy groups borrow more information")
points(seq_along(y), posterior_means, pch = 19, col = "#195d73")
arrows(seq_along(y), limits[1, ], seq_along(y), limits[2, ], angle = 90, code = 3, length = 0.05, col = "#195d73")
legend("topleft", c("Observed estimate", "Posterior mean and 95% interval"), pch = c(1, 19),
       col = c("black", "#195d73"), bty = "n", cex = 0.8)


alternative <- lapply(85:88, function(seed)
  hierarchical_normal(y, se, draws = 3000, burn = 1500, seed = seed, mu_sd = 5, a0 = 2, b0 = 4))
sensitive <- mcmc_mean_diagnostics(alternative)
print(data.frame(parameter = diag_mean$parameter[1:2], default = diag_mean$mean[1:2],
                 wider_prior = sensitive$mean[1:2], wider_prior_mcse = sensitive$mcse_mean[1:2],
                 wider_prior_Rhat = split_rhat(alternative)[1:2]))

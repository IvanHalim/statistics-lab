# Generated from lessons/07_bayesian_inference.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
priors <- list(uniform = c(1, 1), centered = c(10, 10), skeptical_low = c(2, 18))
posteriors <- lapply(priors, function(ab) beta_binomial(8, 20, ab[1], ab[2]))
print(do.call(rbind, lapply(names(posteriors), function(name) {
  p <- posteriors[[name]]
  data.frame(prior = name, mean = p$mean, lower = p$credible_interval[1], upper = p$credible_interval[2])
})))
p <- seq(0.001, 0.999, length.out = 500)
plot(p, dbeta(p, 1, 1), type = "l", lty = 2, ylim = c(0, 6), xlab = "Probability", ylab = "Density",
     main = "Prior and posterior under a uniform prior")
lines(p, dbeta(p, posteriors$uniform$alpha, posteriors$uniform$beta), col = "#195d73", lwd = 2)


par(bg = "white")
post <- posteriors$uniform
predictive <- beta_binomial_predictive(30, post$alpha, post$beta)
plug_in <- dbinom(predictive$successes, 30, post$mean)
stopifnot(abs(sum(predictive$probability) - 1) < 1e-10)
matplot(predictive$successes, cbind(predictive$probability, plug_in), type = "l", lty = c(1, 2),
        col = c("#195d73", "#d98c35"), xlab = "Future successes", ylab = "Probability")
legend("topright", c("Posterior predictive", "Plug-in binomial"), lty = c(1, 2), col = c("#195d73", "#d98c35"), bty = "n")


print(normal_normal(y = c(1.2, 0.7, 1.5), se = c(0.3, 0.6, 0.4), prior_mean = 0, prior_sd = 2))
x <- with_seed(71, rnorm(25, mean = 1.5, sd = 2))
nig <- normal_inverse_gamma(x, m0 = 0, kappa0 = 0.1, alpha0 = 2, beta0 = 4)
print(nig)
stopifnot(diff(nig$predictive_interval) > diff(nig$mean_interval))


par(bg = "white")
replicated_ranges <- with_seed(72, replicate(1500, {
  sigma2 <- 1 / rgamma(1, shape = nig$alpha, rate = nig$beta)
  mu <- rnorm(1, nig$mean, sqrt(sigma2 / nig$kappa))
  diff(range(rnorm(length(x), mu, sqrt(sigma2))))
}))
hist(replicated_ranges, breaks = 35, col = "#c9e2e7", border = "white",
     xlab = "Replicated sample range", main = "Posterior predictive model check")
abline(v = diff(range(x)), col = "#d98c35", lwd = 2)
print(c(observed_range = diff(range(x)), predictive_tail_fraction = mean(replicated_ranges >= diff(range(x)))))

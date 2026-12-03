# Generated from lessons/02_likelihood_and_asymptotics.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
x <- with_seed(21, rexp(30, rate = 2))
fit <- exponential_mle(x)
print(fit)
rates <- seq(0.5, 4, length.out = 300)
loglik <- length(x) * log(rates) - rates * sum(x)
plot(rates, loglik - max(loglik), type = "l", lwd = 2, col = "#195d73",
     xlab = "Rate", ylab = "Relative log likelihood", main = "The likelihood's curvature")
abline(v = fit$rate, col = "#d98c35", lty = 2)


lr <- exponential_lr_interval(x)
wald <- fit$rate + c(-1, 1) * qnorm(0.975) * fit$se
print(rbind(exact = fit$exact_interval, likelihood_ratio = lr, wald = wald))
observed_lr <- 2 * (fit$loglik - (length(x) * log(lr) - lr * sum(x)))
stopifnot(max(abs(observed_lr - qchisq(0.95, 1))) < 1e-6)


n <- 8
variances <- with_seed(22, replicate(4000, {
  z <- rnorm(n, sd = 2); f <- normal_mle(z)
  c(MLE = f$variance, unbiased = f$variance_unbiased)
}))
print(data.frame(estimator = rownames(variances), bias = rowMeans(variances) - 4,
                 mse = rowMeans((variances - 4)^2)))


transformed <- delta_method(fit$rate, matrix(fit$se^2, 1, 1), -1 / fit$rate^2, 1 / fit$rate)
print(transformed)
print(c(exact_mean_lower = 1 / fit$exact_interval[2], exact_mean_upper = 1 / fit$exact_interval[1]))

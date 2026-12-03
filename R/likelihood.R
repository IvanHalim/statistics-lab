normal_mle <- function(x) {
  .numeric_vector(x, min_n = 2L)
  mu <- mean(x); v <- mean((x - mu)^2)
  if (v <= 0) stop("Normal variance MLE is on the zero boundary")
  list(mean = mu, variance = v, variance_unbiased = stats::var(x),
       se_mean = sqrt(v / length(x)), loglik = sum(stats::dnorm(x, mu, sqrt(v), log = TRUE)))
}

exponential_mle <- function(x, level = 0.95) {
  .numeric_vector(x, min_n = 2L); .level(level)
  if (any(x < 0) || sum(x) <= 0) stop("x must be nonnegative with positive sum")
  n <- length(x); s <- sum(x); rate <- n / s; a <- (1 - level) / 2
  # 2 * rate * sum(X) is exactly chi-square with 2n degrees of freedom.
  list(rate = rate, se = rate / sqrt(n),
       exact_interval = c(lower = stats::qchisq(a, 2 * n), upper = stats::qchisq(1 - a, 2 * n)) / (2 * s),
       loglik = n * log(rate) - rate * s)
}

exponential_lr_interval <- function(x, level = 0.95) {
  fit <- exponential_mle(x, level); n <- length(x)
  # Solve on a log rate-ratio scale to retain positivity and numerical stability.
  cutoff <- stats::qchisq(level, 1)
  deviance <- function(z) 2 * n * (expm1(z) - z) - cutoff
  left <- -1; right <- 1
  while (deviance(left) < 0) left <- left * 2
  while (deviance(right) < 0) right <- right * 2
  roots <- c(stats::uniroot(deviance, c(left, 0), tol = 1e-11)$root,
             stats::uniroot(deviance, c(0, right), tol = 1e-11)$root)
  stats::setNames(fit$rate * exp(roots), c("lower", "upper"))
}

# First-order delta method; the caller supplies a differentiable estimand's gradient.
delta_method <- function(estimate, covariance, gradient, value, level = 0.95) {
  .numeric_vector(estimate, "estimate"); .numeric_vector(gradient, "gradient")
  .scalar(value, "value"); .level(level)
  p <- length(estimate)
  if (length(gradient) != p || !is.matrix(covariance) || !is.numeric(covariance) ||
      any(!is.finite(covariance)) || !identical(dim(covariance), c(p, p)) ||
      !isTRUE(all.equal(covariance, t(covariance)))) stop("Invalid covariance/gradient dimensions or symmetry")
  if (min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values) < -1e-10)
    stop("covariance must be positive semidefinite")
  se <- sqrt(max(0, drop(t(gradient) %*% covariance %*% gradient)))
  q <- stats::qnorm((1 + level) / 2)
  c(estimate = value, se = se, lower = value - q * se, upper = value + q * se)
}

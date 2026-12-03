ecdf_band <- function(x, alpha = 0.05) {
  .numeric_vector(x); .level(alpha)
  values <- sort(unique(x)); Fn <- vapply(values, function(v) mean(x <= v), numeric(1))
  epsilon <- sqrt(log(2 / alpha) / (2 * length(x)))
  data.frame(x = values, ecdf = Fn, lower = pmax(0, Fn - epsilon), upper = pmin(1, Fn + epsilon))
}

# One-sample Hotelling T^2 with exact F reference under IID multivariate normality.
hotelling_test <- function(X, mu0 = rep(0, ncol(X))) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) || ncol(X) < 1 || nrow(X) <= ncol(X))
    stop("Require finite matrix with n > p")
  .numeric_vector(mu0, "mu0")
  if (length(mu0) != ncol(X)) stop("mu0 must match columns")
  n <- nrow(X); p <- ncol(X); S <- stats::cov(X)
  if (rcond(S) < 1e-12) stop("Sample covariance is singular or poorly conditioned")
  difference <- colMeans(X) - mu0; t2 <- n * drop(t(difference) %*% solve(S, difference))
  f <- (n - p) / (p * (n - 1)) * t2
  list(statistic = t2, f = f, df = c(p, n - p), p.value = stats::pf(f, p, n - p, lower.tail = FALSE))
}

# Right censoring only. At tied times, events occur before censoring.
kaplan_meier <- function(time, event, level = 0.95) {
  .numeric_vector(time, "time"); .level(level)
  if (is.logical(event)) event <- as.numeric(event)
  .numeric_vector(event, "event")
  if (length(event) != length(time) || any(time < 0) || any(!event %in% c(0, 1))) stop("Invalid time/event values")
  times <- sort(unique(time)); survival <- 1; greenwood <- 0
  out <- matrix(NA_real_, length(times), 8L)
  for (i in seq_along(times)) {
    t <- times[i]; at_risk <- sum(time >= t); d <- sum(time == t & event == 1); censored <- sum(time == t & event == 0)
    survival <- survival * (1 - d / at_risk)
    if (d > 0 && d < at_risk) greenwood <- greenwood + d / (at_risk * (at_risk - d))
    if (survival == 0) { se <- 0; lo <- 0; hi <- 0 }
    else if (survival == 1) { se <- 0; lo <- 1; hi <- 1 }
    else {
      se <- survival * sqrt(greenwood)
      transformed <- log(-log(survival)); s <- sqrt(greenwood) / abs(log(survival))
      q <- stats::qnorm((1 + level) / 2)
      lo <- exp(-exp(transformed + q * s)); hi <- exp(-exp(transformed - q * s))
    }
    out[i, ] <- c(t, at_risk, d, censored, survival, se, lo, hi)
  }
  out <- as.data.frame(out)
  names(out) <- c("time", "at_risk", "events", "censored", "survival", "se", "lower", "upper")
  out
}

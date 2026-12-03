# IID Bernoulli score interval, including boundary counts k=0 and k=n.
wilson_interval <- function(k, n, level = 0.95) {
  .count(n, "n"); .count(k, "k", 0); .level(level)
  if (k > n) stop("k must be <= n")
  z <- stats::qnorm((1 + level) / 2); p <- k / n
  center <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lower = max(0, center - half), upper = min(1, center + half))
}

mean_interval <- function(x, level = 0.95, sigma = NULL) {
  .numeric_vector(x, min_n = 2L); .level(level)
  if (is.null(sigma)) {
    se <- stats::sd(x) / sqrt(length(x)); critical <- stats::qt((1 + level) / 2, length(x) - 1)
    if (se <= 0) stop("Estimated-variance t interval requires positive sample variance")
  } else {
    .scalar(sigma, "sigma", 0, Inf, open = TRUE)
    se <- sigma / sqrt(length(x)); critical <- stats::qnorm((1 + level) / 2)
  }
  c(estimate = mean(x), se = se, lower = mean(x) - critical * se, upper = mean(x) + critical * se)
}

# Direction is always mean(x) - mean(y). Independent samples, unequal variances.
welch_test <- function(x, y, null = 0, level = 0.95) {
  .numeric_vector(x, "x", 2L); .numeric_vector(y, "y", 2L)
  .scalar(null, "null"); .level(level)
  vx <- stats::var(x) / length(x); vy <- stats::var(y) / length(y)
  if (vx + vy <= 0) stop("Both samples have zero variance")
  se <- sqrt(vx + vy); df <- (vx + vy)^2 / (vx^2 / (length(x) - 1) + vy^2 / (length(y) - 1))
  estimate <- mean(x) - mean(y); t <- (estimate - null) / se
  q <- stats::qt((1 + level) / 2, df)
  list(estimate = estimate, se = se, statistic = t, df = df,
       p.value = 2 * stats::pt(-abs(t), df), conf.int = c(lower = estimate - q * se, upper = estimate + q * se))
}

variance_interval <- function(x, level = 0.95) {
  .numeric_vector(x, min_n = 2L); .level(level)
  if (stats::var(x) <= 0) stop("Variance inference requires positive sample variance")
  df <- length(x) - 1; a <- (1 - level) / 2
  df * stats::var(x) / c(lower = stats::qchisq(1 - a, df), upper = stats::qchisq(a, df))
}

anova_oneway <- function(y, group) {
  .numeric_vector(y, "y", 3L)
  if (length(group) != length(y) || anyNA(group)) stop("Invalid group labels")
  group <- droplevels(factor(group)); k <- nlevels(group); n <- length(y)
  if (k < 2L || k >= n) stop("Require 2 <= groups < observations")
  means <- tapply(y, group, mean); sizes <- table(group)
  between <- sum(sizes * (means - mean(y))^2)
  within <- sum((y - means[as.integer(group)])^2)
  if (within <= 0) stop("Residual variation must be positive")
  f <- (between / (k - 1)) / (within / (n - k))
  list(statistic = unname(f), df = c(k - 1, n - k), p.value = stats::pf(f, k - 1, n - k, lower.tail = FALSE),
       ss_between = unname(between), ss_within = unname(within))
}

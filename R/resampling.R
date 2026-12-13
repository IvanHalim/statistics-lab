bootstrap_ci <- function(x, statistic = mean, B = 1999, level = 0.95,
                         method = c("percentile", "basic", "bca"), seed = 1) {
  .numeric_vector(x, min_n = 3L); .count(B, "B", 99L); .level(level)
  method <- match.arg(method)
  evaluate <- function(v) {
    z <- statistic(v); .scalar(z, "statistic result"); unname(z)
  }
  sample <- .bootstrap_sample(x, evaluate, B, seed)
  .bootstrap_interval(sample, x, evaluate, level, method)
}

# Reuse one empirical distribution for comparisons of interval constructions.
.bootstrap_sample <- function(x, evaluate, B, seed) {
  n <- length(x)
  list(theta = evaluate(x), draws = with_seed(seed,
    replicate(B, evaluate(x[sample.int(n, n, replace = TRUE)]))))
}

.bootstrap_interval <- function(sample, x, evaluate, level, method) {
  theta <- sample$theta; draws <- sample$draws; B <- length(draws)
  a <- (1 - level) / 2; probs <- c(a, 1 - a)
  z0 <- acceleration <- NULL
  if (method == "bca") {
    # Mid-rank bias correction for ties; clipping avoids infinite normal quantiles.
    prop <- (sum(draws < theta) + 0.5 * sum(draws == theta)) / B
    z0 <- stats::qnorm(min(1 - 1 / (2 * B), max(1 / (2 * B), prop)))
    jack <- vapply(seq_along(x), function(i) evaluate(x[-i]), numeric(1))
    centered <- mean(jack) - jack
    scale <- max(abs(centered))
    if (scale == 0) stop("BCa acceleration is undefined for a constant jackknife statistic")
    u <- centered / scale
    acceleration <- sum(u^3) / (6 * sum(u^2)^(3 / 2))
    z <- stats::qnorm(probs); den <- 1 - acceleration * (z0 + z)
    if (any(den <= 0)) stop("BCa adjusted probabilities are unstable for these data")
    probs <- stats::pnorm(z0 + (z0 + z) / den)
    if (probs[1] >= probs[2]) stop("BCa probabilities are not ordered")
  }
  ci <- unname(stats::quantile(draws, probs, type = 7))
  if (method == "basic") ci <- 2 * theta - rev(ci)
  list(estimate = theta, conf.int = stats::setNames(ci, c("lower", "upper")),
       se = stats::sd(draws), bias = mean(draws) - theta, draws = draws, method = method,
       probs = probs, z0 = z0, acceleration = acceleration)
}

permutation_test <- function(x, y, B = 4999, alternative = c("two.sided", "greater", "less"),
                             exact = NULL, seed = 1) {
  .numeric_vector(x, "x", 2L); .numeric_vector(y, "y", 2L); .count(B, "B")
  alternative <- match.arg(alternative)
  z <- c(x, y); nx <- length(x); n <- length(z)
  assignments <- choose(n, nx)
  if (is.null(exact)) exact <- assignments <= 50000
  if (!is.logical(exact) || length(exact) != 1L || is.na(exact)) stop("exact must be TRUE, FALSE or NULL")
  if (exact && assignments > 50000) stop("Exact enumeration exceeds 50,000 assignments; use exact=FALSE")
  # Remove the common origin BEFORE averaging. Subtracting a midpoint formed
  # from half endpoints also works when the raw data range would overflow.
  origin <- min(z) / 2 + max(z) / 2
  centered <- as.double(z) - origin
  unit <- max(abs(centered))
  if (unit > 0) centered <- centered / unit
  # Direct means avoid recovering the small complement from a rounded total.
  difference <- function(i) mean(centered[i]) - mean(centered[-i])
  observed <- difference(seq_len(nx))
  if (exact) draws <- utils::combn(n, nx, FUN = difference)
  else draws <- with_seed(seed, replicate(B, difference(sample.int(n, nx))))
  # Both means have magnitude at most one. Allow a few rounding errors in
  # the two means and their difference on this dimensionless scale.
  eps <- 8 * .Machine$double.eps
  extreme <- switch(alternative,
    two.sided = abs(draws) >= abs(observed) - eps,
    greater = draws >= observed - eps,
    less = draws <= observed + eps)
  p <- if (exact) mean(extreme) else (sum(extreme) + 1) / (B + 1)
  list(estimate = observed * unit, p.value = p, exact = exact, alternative = alternative,
       draws = draws * unit, permutations = length(draws))
}

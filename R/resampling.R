bootstrap_ci <- function(x, statistic = mean, B = 1999, level = 0.95,
                         method = c("percentile", "basic", "bca"), seed = 1) {
  .numeric_vector(x, min_n = 3L); .count(B, "B", 99L); .level(level)
  method <- match.arg(method)
  evaluate <- function(v) {
    z <- statistic(v); .scalar(z, "statistic result"); unname(z)
  }
  theta <- evaluate(x); n <- length(x)
  draws <- with_seed(seed, replicate(B, evaluate(x[sample.int(n, n, replace = TRUE)])))
  a <- (1 - level) / 2; probs <- c(a, 1 - a)
  if (method == "bca") {
    # Mid-rank bias correction for ties; clipping avoids infinite normal quantiles.
    prop <- (sum(draws < theta) + 0.5 * sum(draws == theta)) / B
    z0 <- stats::qnorm(min(1 - 1 / (2 * B), max(1 / (2 * B), prop)))
    jack <- vapply(seq_len(n), function(i) evaluate(x[-i]), numeric(1))
    centered <- mean(jack) - jack; denom <- 6 * sum(centered^2)^(3 / 2)
    if (denom == 0) stop("BCa acceleration is undefined for a constant jackknife statistic")
    acceleration <- sum(centered^3) / denom
    z <- stats::qnorm(probs); den <- 1 - acceleration * (z0 + z)
    if (any(den <= 0)) stop("BCa adjusted probabilities are unstable for these data")
    probs <- stats::pnorm(z0 + (z0 + z) / den)
    if (probs[1] >= probs[2]) stop("BCa probabilities are not ordered")
  }
  ci <- unname(stats::quantile(draws, probs, type = 7))
  if (method == "basic") ci <- 2 * theta - rev(ci)
  list(estimate = theta, conf.int = stats::setNames(ci, c("lower", "upper")),
       se = stats::sd(draws), bias = mean(draws) - theta, draws = draws, method = method)
}

permutation_test <- function(x, y, B = 4999, alternative = c("two.sided", "greater", "less"),
                             exact = NULL, seed = 1) {
  .numeric_vector(x, "x", 2L); .numeric_vector(y, "y", 2L); .count(B, "B")
  alternative <- match.arg(alternative)
  z <- c(x, y); nx <- length(x); ny <- length(y); n <- length(z)
  assignments <- choose(n, nx)
  if (is.null(exact)) exact <- assignments <= 50000
  if (!is.logical(exact) || length(exact) != 1L || is.na(exact)) stop("exact must be TRUE, FALSE or NULL")
  if (exact && assignments > 50000) stop("Exact enumeration exceeds 50,000 assignments; use exact=FALSE")
  difference <- function(i) sum(z[i]) / nx - (sum(z) - sum(z[i])) / ny
  observed <- mean(x) - mean(y)
  if (exact) draws <- utils::combn(n, nx, FUN = difference)
  else draws <- with_seed(seed, replicate(B, difference(sample.int(n, nx))))
  eps <- 64 * .Machine$double.eps * max(abs(z), abs(observed), .Machine$double.xmin)
  extreme <- switch(alternative,
    two.sided = abs(draws) >= abs(observed) - eps,
    greater = draws >= observed - eps,
    less = draws <= observed + eps)
  p <- if (exact) mean(extreme) else (sum(extreme) + 1) / (B + 1)
  list(estimate = observed, p.value = p, exact = exact, alternative = alternative,
       draws = draws, permutations = length(draws))
}

adjust_pvalues <- function(p, method = c("holm", "BH", "BY", "bonferroni")) {
  .numeric_vector(p, "p"); method <- match.arg(method)
  if (any(p < 0 | p > 1)) stop("p must be in [0,1]")
  m <- length(p); o <- order(p); ordered <- p[o]; r <- seq_len(m)
  adjusted <- switch(method,
    bonferroni = m * ordered,
    holm = cummax((m - r + 1) * ordered),
    BH = rev(cummin(rev(m / r * ordered))),
    BY = rev(cummin(rev(sum(1 / r) * m / r * ordered))))
  result <- p; result[o] <- pmin(1, adjusted); result
}

# Two-sided equal-size two-sample t test with common variance; n is PER ARM.
power_two_sample <- function(n, effect, sd = 1, alpha = 0.05) {
  .count(n, "n", 2); .scalar(effect, "effect"); .scalar(sd, "sd", 0, Inf, TRUE); .level(alpha)
  df <- 2 * n - 2; critical <- stats::qt(1 - alpha / 2, df)
  ncp <- abs(effect) / (sd * sqrt(2 / n))
  stats::pt(-critical, df, ncp = ncp) + stats::pt(critical, df, ncp = ncp, lower.tail = FALSE)
}

sample_size_two_sample <- function(effect, sd = 1, power = 0.8, alpha = 0.05, max_n = 1e7) {
  .scalar(effect, "effect"); .scalar(sd, "sd", 0, Inf, TRUE); .level(power); .level(alpha); .count(max_n, "max_n", 2)
  if (effect == 0) stop("A zero effect cannot attain power above alpha")
  if (power <= alpha) return(2L)
  if (power_two_sample(max_n, effect, sd, alpha) < power) stop("Required sample size exceeds max_n")
  lo <- 2; hi <- max_n
  while (lo < hi) {
    mid <- floor((lo + hi) / 2)
    if (power_two_sample(mid, effect, sd, alpha) >= power) hi <- mid else lo <- mid + 1
  }
  as.integer(lo)
}

simulate_peeking <- function(looks = seq(20, 200, 20), reps = 1000, alpha = 0.05, seed = 1) {
  .numeric_vector(looks, "looks"); .count(reps, "reps", 2); .level(alpha)
  if (any(looks < 2 | looks != floor(looks)) || is.unsorted(looks, strictly = TRUE))
    stop("looks must be strictly increasing integer per-arm sample sizes >= 2")
  results <- with_seed(seed, replicate(reps, {
    x <- stats::rnorm(max(looks)); y <- stats::rnorm(max(looks))
    p <- vapply(looks, function(n) welch_test(x[seq_len(n)], y[seq_len(n)])$p.value, numeric(1))
    c(fixed = utils::tail(p, 1) < alpha, unadjusted_peeking = any(p < alpha),
      bonferroni_looks = any(p < alpha / length(looks)))
  }))
  do.call(rbind, lapply(seq_len(nrow(results)), function(i)
    cbind(method = rownames(results)[i], mc_summary(results[i, ]))))
}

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

simulate_peeking <- function(looks = seq(20, 200, 20), reps = 1000, alpha = 0.05, seed = 1,
                             effect = 0, return_trials = FALSE) {
  .numeric_vector(looks, "looks"); .count(reps, "reps", 2); .level(alpha); .scalar(effect, "effect")
  if (!is.logical(return_trials) || length(return_trials) != 1L || is.na(return_trials))
    stop("return_trials must be TRUE or FALSE")
  if (any(looks < 2 | looks != floor(looks)) || is.unsorted(looks, strictly = TRUE))
    stop("looks must be strictly increasing integer per-arm sample sizes >= 2")
  k <- length(looks)
  thresholds <- c(fixed = alpha, unadjusted_peeking = alpha, bonferroni_looks = alpha / k)
  results <- with_seed(seed, replicate(reps, {
    x <- stats::rnorm(max(looks), mean = effect); y <- stats::rnorm(max(looks))
    path <- vapply(looks, function(n) {
      fit <- welch_test(x[seq_len(n)], y[seq_len(n)])
      c(p = fit$p.value, estimate = fit$estimate, se = fit$se, df = fit$df)
    }, numeric(4))
    first_crossing <- function(a) min(c(which(path["p", ] < a), k))
    chosen <- c(k, first_crossing(alpha), first_crossing(alpha / k))
    estimate <- path["estimate", chosen]
    margin <- stats::qt(1 - thresholds / 2, path["df", chosen]) * path["se", chosen]
    rbind(reject = path["p", chosen] < thresholds, n_per_arm = looks[chosen],
          estimate = estimate, lower = estimate - margin, upper = estimate + margin)
  }))
  if (return_trials) {
    return(data.frame(rep_id = rep(seq_len(reps), each = 3L),
                      method = rep(names(thresholds), reps),
                      n_per_arm = as.vector(results["n_per_arm", , ]),
                      reject = as.logical(results["reject", , ]),
                      estimate = as.vector(results["estimate", , ]),
                      lower = as.vector(results["lower", , ]),
                      upper = as.vector(results["upper", , ])))
  }
  do.call(rbind, lapply(seq_along(thresholds), function(i)
    cbind(method = names(thresholds)[i], mc_summary(results["reject", i, ]))))
}

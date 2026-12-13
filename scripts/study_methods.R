# Inference procedures used by run_experiments.R. Call after loading R/.
# One row per attempted interval, including fits that could not return endpoints.
study_fit <- function(method, code) {
  tryCatch({
    value <- as.numeric(code)  # estimate, lower, upper
    if (length(value) != 3L || any(!is.finite(value)) || value[2] > value[3])
      stop("Invalid estimate or interval")
    data.frame(method, estimate = value[1], lower = value[2], upper = value[3], error = "")
  }, error = function(e) data.frame(method, estimate = NA_real_, lower = NA_real_,
                                     upper = NA_real_, error = conditionMessage(e)))
}

mean_study <- function(x, B, seed) {
  t_fit <- study_fit("t", mean_interval(x)[c("estimate", "lower", "upper")])
  sample <- .bootstrap_sample(x, mean, B, seed)
  bootstrap <- lapply(c("percentile", "basic", "bca"), function(method) study_fit(method, {
    f <- .bootstrap_interval(sample, x, mean, 0.95, method)
    c(f$estimate, f$conf.int)
  }))
  do.call(rbind, c(list(t_fit), bootstrap))
}

slope_study <- function(x, y) {
  X <- cbind(intercept = 1, x = x)
  do.call(rbind, lapply(c("classical", "HC3"), function(method) study_fit(method, {
    row <- ols_table(ols_fit(X, y, method))[2, ]
    c(row$estimate, row$lower, row$upper)
  })))
}

missing_study <- function(x, y, m, seed) {
  cc <- study_fit("complete_case", mean_interval(y[!is.na(y)])[c("estimate", "lower", "upper")])
  designs <- list(MI_with_x = cbind(1, x), MI_intercept = matrix(1, length(x), 1))
  fits <- lapply(names(designs), function(method) study_fit(method, {
    if (all(!is.na(y))) {
      mean_interval(y)[c("estimate", "lower", "upper")]
    } else {
      pooled <- impute_normal_mean(designs[[method]], y, m, seed)$pooled
      c(pooled$estimate, pooled$conf.int)
    }
  }))
  do.call(rbind, c(list(cc), fits))
}

# Failures count in 'all' denominators and contribute neither a coverage nor a
# rejection event. Continuous performance measures describe returned intervals.
study_summary <- function(d) {
  ok <- d$error == ""
  error <- d$estimate[ok] - d$truth[ok]
  width <- d$upper[ok] - d$lower[ok]
  covered <- ok & d$lower <= d$truth & d$truth <= d$upper
  rejected <- ok & (d$upper < d$null | d$lower > d$null)
  below <- ok & d$upper < d$null
  n <- nrow(d); k <- sum(ok)
  se_mean <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_
  avg <- function(x) if (length(x)) mean(x) else NA_real_
  rate_se <- function(p) sqrt(p * (1 - p) / n)
  coverage <- mean(covered); rejection <- mean(rejected); fail <- mean(!ok)
  risk <- sqrt(avg(error^2))
  ci <- wilson_interval(sum(covered), n)
  data.frame(attempts = n, successes = k, failures = n - k, failure_rate = fail,
    failure_mcse = rate_se(fail), covered = sum(covered), coverage_all = coverage,
    coverage_mcse = rate_se(coverage), coverage_lo = ci[1], coverage_hi = ci[2],
    coverage_success = avg(covered[ok]), rejected = sum(rejected), reject_all = rejection,
    reject_mcse = rate_se(rejection), below_all = mean(below), below_mcse = rate_se(mean(below)),
    bias_success = avg(error), bias_mcse = se_mean(error), rmse_success = risk,
    rmse_mcse = if (is.finite(risk) && risk > 0) se_mean(error^2) / (2 * risk) else NA_real_,
    width_success = avg(width), width_mcse = se_mean(width), row.names = NULL)
}

study_groups <- function(d, fields, fun) {
  groups <- split(d, interaction(d[fields], drop = TRUE, lex.order = TRUE))
  out <- do.call(rbind, lapply(groups, function(g) {
    result <- fun(g)
    cbind(g[rep(1L, nrow(result)), fields, drop = FALSE], result, row.names = NULL)
  }))
  rownames(out) <- NULL
  out
}

paired_coverage <- function(d) {
  reference <- switch(d$study[1], mean = "t", slope = "classical", missing = "complete_case",
                       latency = "device_boot")
  covered <- function(g) g$error == "" & g$lower <= g$truth & g$truth <= g$upper
  ref <- d[d$method == reference, ]
  do.call(rbind, lapply(setdiff(unique(d$method), reference), function(method) {
    g <- d[d$method == method, ]
    index <- match(g$rep_id, ref$rep_id)
    stopifnot(!anyNA(index), nrow(g) == nrow(ref), !anyDuplicated(g$rep_id))
    change <- as.integer(covered(g)) - as.integer(covered(ref)[index])
    data.frame(method, reference, pairs = length(change), coverage_difference = mean(change),
               paired_mcse = stats::sd(change) / sqrt(length(change)))
  }))
}

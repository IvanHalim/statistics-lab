# Balanced two-period crossover. Parameters describe synthetic milliseconds.
.latency_model <- list(baseline = 1000, revision_ratio = 0.91, period_ratio = 0.98,
                       cold_ratio = 1.25, device_sd = 0.14, revision_sd = 0.18,
                       run_sd = c(0.10, 0.14))

simulate_repeated_latency <- function(devices = 24, runs = 12, seed = 1401) {
  .count(devices, "devices", 2); .count(runs, "runs")
  m <- .latency_model
  with_seed(seed, {
    baseline <- stats::rnorm(devices, sd = m$device_sd)
    response <- stats::rnorm(devices, sd = m$revision_sd)
    first_revision <- stats::rbinom(devices, 1, 0.5)
    d <- expand.grid(run = 0:runs, period = 1:2, device = seq_len(devices),
                     KEEP.OUT.ATTRS = FALSE)
    d$revision <- ifelse(d$period == 1, first_revision[d$device], 1 - first_revision[d$device])
    log_ms <- log(m$baseline) + baseline[d$device] +
      d$revision * (log(m$revision_ratio) + response[d$device]) +
      (d$period == 2) * log(m$period_ratio) + (d$run == 0) * log(m$cold_ratio)
    d$latency_ms <- exp(log_ms + stats::rnorm(nrow(d), sd = m$run_sd[1L + d$revision]))
    d[c("device", "period", "revision", "run", "latency_ms")]
  })
}

# Marginalize the normal random effects and mix the two equally likely periods.
repeated_latency_truth <- function() {
  m <- .latency_model
  by_revision <- vapply(0:1, function(r) {
    locations <- log(m$baseline) + r * log(m$revision_ratio) + c(0, log(m$period_ratio))
    s <- sqrt(m$device_sd^2 + r * m$revision_sd^2 + m$run_sd[r + 1L]^2)
    means <- exp(locations + s^2 / 2)
    component_p95 <- locations + stats::qnorm(0.95) * s
    log_q <- stats::uniroot(function(t) mean(stats::pnorm(t, locations, s)) - 0.95,
                            range(component_p95), tol = 1e-12)$root
    c(mean = mean(means), p95 = exp(log_q))
  }, numeric(2))
  by_revision[, 2L] - by_revision[, 1L]
}

paired_latency <- function(data, B = 999, level = 0.95, seed = 1402) {
  .count(B, "B", 99); .level(level)
  needed <- c("device", "run", "revision", "latency_ms")
  if (!is.data.frame(data) || !all(needed %in% names(data)) || anyNA(data[needed]))
    stop("Require complete device, run, revision and latency_ms columns")
  .numeric_vector(data$latency_ms, "latency_ms")
  .numeric_vector(data$run, "run")
  revision <- match(as.character(data$revision), c("0", "1")) - 1L
  if (any(data$latency_ms <= 0 | data$run < 0 | data$run != floor(data$run)) ||
      anyNA(revision) || anyDuplicated(data[c("device", "revision", "run")]))
    stop("Expected positive latency and unique numbered runs for each device and revision")
  id <- factor(data$device)
  keep <- data$run > 0
  device <- as.integer(id[keep]); D <- nlevels(id)
  revision <- revision[keep]
  counts <- table(factor(device, levels = seq_len(D)), factor(revision, levels = 0:1))
  if (D < 2 || any(counts == 0) || length(unique(as.vector(counts))) != 1L)
    stop("Require a balanced set of retained runs for both revisions of every device")

  # Sort once. Integer multiplicities give the inverse empirical CDF even
  # when a bootstrap sample contains several copies of the same device.
  arms <- lapply(0:1, function(r) {
    take <- which(revision == r)
    latency <- data$latency_ms[keep][take]
    order <- order(latency)
    list(ms = latency[order], id = device[take][order],
         means = as.numeric(tapply(latency, factor(device[take], levels = seq_len(D)), mean)))
  })
  n <- length(arms[[1]]$ms)
  rank95 <- ceiling(0.95 * n)
  delta <- arms[[2]]$means - arms[[1]]$means
  contrasts <- function(weight) {
    q <- vapply(arms, function(a) a$ms[which(cumsum(weight[a$id]) >= rank95)[1L]], numeric(1))
    c(mean = sum(weight * delta) / D, p95 = unname(diff(q)))
  }
  point <- contrasts(rep(1L, D))
  simulations <- with_seed(seed, {
    cluster <- replicate(B, contrasts(tabulate(sample.int(D, D, replace = TRUE), nbins = D)))
    iid <- replicate(B, {
      # Deliberate pseudoreplication for the teaching comparison.
      arm_stats <- vapply(arms, function(a) {
        values <- a$ms[sample.int(n, n, replace = TRUE)]
        c(mean = mean(values), p95 = sort(values, partial = rank95)[rank95])
      }, numeric(2))
      arm_stats[, 2L] - arm_stats[, 1L]
    })
    list(device_boot = cluster, iid_runs = iid)
  })
  critical <- stats::qt((1 + level) / 2, D - 1L)
  margin <- critical * stats::sd(delta) / sqrt(D)
  paired <- data.frame(target = "mean", method = "paired_t", estimate = point[1],
                       lower = point[1] - margin, upper = point[1] + margin, row.names = NULL)
  tail <- (1 - level) / 2
  intervals <- lapply(names(simulations), function(method) {
    ci <- apply(simulations[[method]], 1, stats::quantile, probs = c(tail, 1 - tail), names = FALSE)
    data.frame(target = names(point), method = method, estimate = unname(point),
               lower = ci[1, ], upper = ci[2, ], row.names = NULL)
  })
  do.call(rbind, c(list(paired), intervals))
}

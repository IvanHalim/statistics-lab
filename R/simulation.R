simulate_coverage <- function(n = 30, reps = 1000, distribution = c("normal", "exponential"),
                              level = 0.95, seed = 1) {
  .count(n, "n", 2); .count(reps, "reps", 2); .level(level); distribution <- match.arg(distribution)
  truth <- if (distribution == "normal") 0 else 1
  samples <- with_seed(seed, replicate(reps, {
    x <- if (distribution == "normal") stats::rnorm(n) else stats::rexp(n)
    ci <- mean_interval(x, level)
    c(covered = ci["lower"] <= truth && ci["upper"] >= truth,
      width = unname(ci["upper"] - ci["lower"]))
  }))
  cbind(distribution = distribution, n = n, mc_summary(samples[1, ]), mean_width = mean(samples[2, ]))
}

# Synthetic software start-up latency example. Units are milliseconds.
simulate_latency <- function(n = 240, seed = 314) {
  .count(n, "n", 20)
  with_seed(seed, {
    device_age <- stats::runif(n, 0, 6)
    revision <- stats::rbinom(n, 1, 0.5)
    load <- stats::runif(n, 0, 1)
    noise_sd <- 70 + 90 * load
    latency <- 1200 - 90 * revision + 45 * device_age + 200 * load + stats::rnorm(n, sd = noise_sd)
    data.frame(device_age = device_age, revision = revision, load = load, latency_ms = latency)
  })
}

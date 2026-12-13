# Rscript --vanilla scripts/run_experiments.R smoke|reference|full [output_directory]
source("scripts/load_lab.R")
source("scripts/study_methods.R")
args <- commandArgs(trailingOnly = TRUE)
profile <- if (length(args)) match.arg(args[1], c("smoke", "reference", "full")) else "smoke"
config <- switch(profile, smoke = c(reps = 12, B = 99, m = 5),
                 reference = c(reps = 400, B = 499, m = 25),
                 full = c(reps = 2000, B = 1999, m = 60))
reps <- config[["reps"]]; B <- config[["B"]]; m <- config[["m"]]
out <- if (length(args) >= 2L) args[2] else file.path("reports", "studies", profile)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
writeLines(c(paste("Profile", profile), paste(names(config), config),
             "level 0.95", "RNG Mersenne-Twister / Inversion / Rejection",
             "data_seed and analysis_seed are recorded per attempt in replicates.csv.gz",
             capture.output(sessionInfo())), file.path(out, "configuration.txt"))

tag <- function(fit, study, scenario, n, target, truth, id, data_seed, analysis_seed,
                null = truth, devices = NA_integer_, runs = NA_integer_) {
  data.frame(study, scenario, n, devices, runs, target, truth, null, rep_id = id,
             data_seed, analysis_seed, fit, row.names = NULL)
}

one_replicate <- function(i) {
  rows <- list()
  for (n in c(12, 48)) {
    for (distribution in c("normal", "exponential", "binary")) {
      seed <- match(distribution, c("normal", "exponential", "binary")) * 100000L + 3000L * n + i
      x <- with_seed(seed, switch(distribution, normal = rnorm(n), exponential = rexp(n),
                                  binary = rbinom(n, 1, 0.15)))
      truth <- switch(distribution, normal = 0, exponential = 1, binary = 0.15)
      rows[[length(rows) + 1L]] <- tag(mean_study(x, B, seed + 1000000L), "mean", distribution,
        n, "mean", truth, i, seed, seed + 1000000L)
    }
  }

  n <- 36; seed <- 2000000L + i
  common <- with_seed(seed, list(noise = rnorm(n), rare = rbinom(n, 1, 0.06)))
  for (scenario in c("constant", "heteroskedastic", "high_leverage", "rare_indicator")) {
    x <- seq(-1, 1, length.out = n)
    if (scenario == "high_leverage") x[n] <- 5
    if (scenario == "rare_indicator") x <- common$rare
    sd <- if (scenario %in% c("constant", "rare_indicator")) rep(1, n) else 0.4 + abs(x)
    y <- 1 + 0.5 * x + sd * common$noise
    rows[[length(rows) + 1L]] <- tag(slope_study(x, y), "slope", scenario, n, "slope", 0.5,
                                     i, seed, NA_integer_)
  }

  n <- 100; seed <- 3000000L + i
  pop <- with_seed(seed, {
    x <- rnorm(n); noise <- rnorm(n)
    list(x = x, noise = noise, y = 5 + 2 * x + noise, u = runif(n))
  })
  for (mechanism in c("MCAR", "MAR", "MNAR")) {
    p_obs <- switch(mechanism, MCAR = 0.65, MAR = plogis(0.7 - 1.2 * pop$x),
                    MNAR = plogis(0.7 - 1.2 * pop$x - 1.4 * pop$noise))
    y <- pop$y; y[pop$u > p_obs] <- NA_real_
    rows[[length(rows) + 1L]] <- tag(missing_study(pop$x, y, m, seed + 1000000L),
      "missing", mechanism, n, "mean", 5, i, seed, seed + 1000000L)
  }

  seed <- 5000000L + i
  parent <- simulate_repeated_latency(32, 12, seed)
  designs <- data.frame(devices = c(16, 16, 32), runs = c(6, 12, 6))
  truth <- repeated_latency_truth()
  for (j in seq_len(nrow(designs))) {
    D <- designs$devices[j]; r <- designs$runs[j]
    d <- parent[parent$device <= D & parent$run <= r, ]
    f <- paired_latency(d, B, seed = seed + 1000000L)
    f$error <- ""
    # A broken balanced-design analysis aborts the run, preventing publication
    # of a partial study. Expected fit failures in the other studies get rows.
    rows[[length(rows) + 1L]] <- tag(f[c("method", "estimate", "lower", "upper", "error")],
      "latency", paste0(D, "x", r), 2 * D * r, f$target, unname(truth[f$target]), i, seed,
      seed + 1000000L, ifelse(f$target == "mean", -50, 0), D, r)
  }
  do.call(rbind, rows)
}

result <- do.call(rbind, lapply(seq_len(reps), one_replicate))
con <- gzfile(file.path(out, "replicates.csv.gz"), "wt")
tryCatch(utils::write.csv(result, con, row.names = FALSE), finally = close(con))
fields <- c("study", "scenario", "n", "target", "truth", "null")
summary <- study_groups(result, c(fields, "method"), study_summary)
pairs <- study_groups(result, fields, paired_coverage)
utils::write.csv(summary, file.path(out, "performance.csv"), row.names = FALSE)
utils::write.csv(pairs, file.path(out, "paired_coverage.csv"), row.names = FALSE)
fails <- result[result$error != "", ]
failures <- if (nrow(fails)) aggregate(list(count = fails$method), fails[c("study", "scenario", "n", "method", "error")], length) else
  data.frame(study = character(), scenario = character(), n = integer(), method = character(),
             error = character(), count = integer())
utils::write.csv(failures, file.path(out, "failures.csv"), row.names = FALSE)
source("scripts/summarize_design.R")
summarize_design(out)
source("scripts/plot_studies.R")
plot_studies(summary, file.path(out, "comparisons.png"))
cat(sprintf("%s: %d datasets per scenario, %d interval attempts, %d returned errors.\n",
            profile, reps, nrow(result), nrow(fails)))

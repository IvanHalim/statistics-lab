# Run from the source tree. These tests exercise reporting outside the R package.
source("scripts/load_lab.R")
source("scripts/study_methods.R")
d <- data.frame(method = "t", estimate = c(0, 2, NA), lower = c(-1, 1, NA),
                upper = c(1, 3, NA), truth = 0, null = 0, error = c("", "", "singular"))
s <- study_summary(d)
stopifnot(s$attempts == 3, s$successes == 2, s$failures == 1, s$covered == 1,
          s$coverage_all == 1/3, s$coverage_success == 1/2, s$reject_all == 1/3,
          s$width_success == 2, s$bias_success == 1, s$rmse_success == sqrt(2),
          abs(s$coverage_mcse - sqrt((1/3)*(2/3)/3)) < 1e-14)
cat("PASS failed intervals remain in the coverage and rejection denominators\n")
s <- study_summary(d[rep(3, 4), ])
stopifnot(s$failures == 4, s$coverage_all == 0, s$coverage_hi > 0, is.na(s$width_success),
          is.na(s$coverage_success), is.na(s$rmse_success))
cat("PASS groups with no returned intervals report undefined conditional metrics\n")
a <- transform(d, study = "mean", rep_id = 1:3)
b <- a[c(3, 1, 2), ]; b$method <- "bca"; b[1, c("estimate", "lower", "upper", "error")] <- list(0, -1, 1, "")
pair <- paired_coverage(rbind(a, b))
stopifnot(pair$pairs == 3, pair$coverage_difference == 1/3, abs(pair$paired_mcse - sd(c(0, 0, 1))/sqrt(3)) < 1e-14)
cat("PASS paired Monte Carlo contrasts match dataset IDs across reordered rows\n")
f <- mean_study(rep(1, 8), 99, 1)
stopifnot(all(f$error[f$method %in% c("t", "bca")] != ""),
          all(f$error[f$method %in% c("percentile", "basic")] == ""))
cat("PASS degenerate binary samples retain their method-specific outcomes\n")
f <- slope_study(c(0, 0, 0, 1), c(0, 2, 3, 4))
stopifnot(f$error[f$method == "HC3"] != "", f$error[f$method == "classical"] == "")
cat("PASS a singleton design returns the classical interval and an HC3 failure\n")
f <- missing_study(1:6, c(1, 3, 2, 6, 4, 7), 5, 1)
stopifnot(all(f$error == ""), length(unique(f$lower)) == 1)
cat("PASS a fully observed replicate uses complete-data inference for all methods\n")

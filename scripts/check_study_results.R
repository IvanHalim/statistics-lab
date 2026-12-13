# Audit published study tables from their stored attempts using standard R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply a study output directory")
directory <- args[1]
read_table <- function(name) utils::read.csv(file.path(directory, name), stringsAsFactors = FALSE)
raw <- read_table("replicates.csv.gz")
summary <- read_table("performance.csv")
failures <- read_table("failures.csv")
key <- c("study", "scenario", "n", "target", "method")
stopifnot(!anyDuplicated(raw[c(key, "rep_id")]), !anyDuplicated(summary[key]),
          sum(summary$attempts) == nrow(raw), sum(failures$count) == sum(raw$error != ""))
near <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-10))
for (i in seq_len(nrow(summary))) {
  s <- summary[i, ]
  selected <- Reduce(`&`, lapply(key, function(k) raw[[k]] == s[[k]]))
  g <- raw[selected, ]
  returned <- is.finite(g$estimate) & is.finite(g$lower) & is.finite(g$upper)
  valid <- g[returned, ]
  covered <- sum(valid$lower <= valid$truth & valid$upper >= valid$truth)
  rejected <- sum(valid$lower > valid$null | valid$upper < valid$null)
  n <- nrow(g); k <- nrow(valid)
  stopifnot(n == s$attempts, k == s$successes, n-k == s$failures, all(returned == (g$error == "")),
            covered == s$covered, rejected == s$rejected, near(covered/n, s$coverage_all),
            near(rejected/n, s$reject_all), near(sqrt(covered*(n-covered)/n^3), s$coverage_mcse))
  if (k > 0) {
    delta <- valid$estimate - valid$truth
    stopifnot(near(covered/k, s$coverage_success), near(mean(delta), s$bias_success),
              near(sqrt(mean(delta^2)), s$rmse_success), near(mean(valid$upper-valid$lower), s$width_success))
  } else stopifnot(all(is.na(s[c("coverage_success", "bias_success", "rmse_success", "width_success")])))
}
cat(sprintf("Verified %d method/scenario rows against %d attempts and %d failures.\n",
            nrow(summary), nrow(raw), sum(failures$count)))

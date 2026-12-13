# Paired uncertainty for allocating the same number of warm measurements.
# Re-read the saved rows so this contrast can be reproduced without simulation.
summarize_design <- function(directory) {
  rows <- utils::read.csv(file.path(directory, "replicates.csv.gz"), stringsAsFactors = FALSE)
  selected <- rows[rows$study == "latency" & rows$method == "device_boot", ]
  summarize <- function(g) {
    a <- g[g$scenario == "32x6", ]
    b <- g[g$scenario == "16x12", ]
    index <- match(a$rep_id, b$rep_id)
    stopifnot(!anyNA(index), !anyDuplicated(a$rep_id), !anyDuplicated(b$rep_id), nrow(a) == nrow(b))
    b <- b[index, ]
    valid <- a$error == "" & b$error == ""
    width_diff <- ((a$upper - a$lower) - (b$upper - b$lower))[valid]
    covered <- function(x) x$error == "" & x$lower <= x$truth & x$truth <= x$upper
    coverage_diff <- as.integer(covered(a)) - as.integer(covered(b))
    data.frame(target = g$target[1], pairs = nrow(a), both_returned = sum(valid),
               width_32x6_minus_16x12_ms = mean(width_diff),
               width_difference_mcse = stats::sd(width_diff) / sqrt(sum(valid)),
               coverage_32x6_minus_16x12 = mean(coverage_diff),
               coverage_difference_mcse = stats::sd(coverage_diff) / sqrt(nrow(a)))
  }
  comparison <- do.call(rbind, lapply(split(selected, selected$target), summarize))
  utils::write.csv(comparison, file.path(directory, "device_allocation.csv"), row.names = FALSE)
}

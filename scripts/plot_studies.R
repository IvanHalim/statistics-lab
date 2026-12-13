plot_studies <- function(results, path) {
  grDevices::png(path, width = 1400, height = 980, res = 140, bg = "white")
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(2, 2), mar = c(4, 6.4, 3.2, 1.1), oma = c(0, 0, 1.2, 0))
  method_names <- c(t = "t", percentile = "Percentile", basic = "Basic", bca = "BCa",
                    classical = "Classical", HC3 = "HC3", complete_case = "Complete case",
                    MI_with_x = "MI with x", MI_intercept = "MI intercept only", mean = "Mean", p95 = "p95")
  panel <- function(d, groups, methods, value, lo, hi, xlabel, title, ref = NULL) {
    colors <- c("#126079", "#aa5827", "#587338", "#783c75")
    extent <- range(c(d[[lo]], d[[hi]], ref), finite = TRUE)
    padding <- max(diff(extent) * 0.08, 0.01)
    graphics::plot(NA_real_, xlim = extent + c(-padding, padding), ylim = c(0.5, length(groups) + 0.95),
         yaxt = "n", xlab = xlabel, ylab = "", main = title, bty = "l")
    graphics::axis(2, seq_along(groups), gsub("_", " ", groups), las = 1, tick = FALSE, cex.axis = 0.8)
    if (!is.null(ref)) graphics::abline(v = ref, col = "#888888", lty = 2)
    for (k in seq_along(methods)) {
      rows <- d[d$method == methods[k], ]
      y <- match(rows$scenario, groups) + (k - (length(methods) + 1) / 2) * 0.14
      graphics::segments(rows[[lo]], y, rows[[hi]], y, col = colors[k], lwd = 1.8)
      graphics::points(rows[[value]], y, pch = 16, cex = 0.8, col = colors[k])
    }
    graphics::legend("topleft", method_names[methods], col = colors[seq_along(methods)], pch = 16,
                     horiz = TRUE, bty = "n", cex = 0.65)
  }
  panel(subset(results, study == "mean" & n == 12), c("binary", "exponential", "normal"),
        c("t", "percentile", "basic", "bca"), "coverage_all", "coverage_lo", "coverage_hi",
        "Coverage per attempt (Wilson 95% interval)", "Mean intervals, n = 12", 0.95)
  panel(subset(results, study == "slope"), c("rare_indicator", "high_leverage", "heteroskedastic", "constant"),
        c("classical", "HC3"), "coverage_all", "coverage_lo", "coverage_hi",
        "Coverage per attempt (Wilson 95% interval)", "Slope intervals, n = 36", 0.95)
  missing <- subset(results, study == "missing")
  missing$lo <- missing$bias_success - 1.96 * missing$bias_mcse
  missing$hi <- missing$bias_success + 1.96 * missing$bias_mcse
  panel(missing, c("MNAR", "MAR", "MCAR"), c("complete_case", "MI_with_x", "MI_intercept"),
        "bias_success", "lo", "hi", "Bias (approx. 95% Monte Carlo interval)", "Missing-outcome mean", 0)
  lat <- subset(results, study == "latency" & method == "device_boot")
  lat$method <- lat$target
  lat$lo <- lat$width_success - 1.96 * lat$width_mcse
  lat$hi <- lat$width_success + 1.96 * lat$width_mcse
  panel(lat, c("32x6", "16x12", "16x6"), c("mean", "p95"), "width_success", "lo", "hi",
        "Mean interval width, ms (approx. 95% MC interval)", "Devices × warm runs per revision")
}

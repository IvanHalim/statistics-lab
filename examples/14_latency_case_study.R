# Generated from lessons/14_latency_case_study.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 100, digits = 5)
par(bg = "white")
d <- simulate_latency(n = 240, seed = 314)
print(head(d))
print(aggregate(latency_ms ~ revision, d, function(x) c(n = length(x), mean = mean(x), sd = sd(x))))
boxplot(latency_ms ~ revision, data = d, names = c("Old", "New"), col = c("#c9e2e7", "#ebc490"),
        ylab = "Startup latency (ms)", main = "Synthetic independent-device experiment")


unadjusted <- welch_test(d$latency_ms[d$revision == 1], d$latency_ms[d$revision == 0])
X <- model.matrix(~ revision + device_age + load, d)
adjusted_fit <- ols_fit(X, d$latency_ms, "HC3")
adjusted <- subset(ols_table(adjusted_fit), term == "revision")
print(data.frame(method = c("Welch", "Adjusted HC3"),
                 estimate = c(unadjusted$estimate, adjusted$estimate),
                 lower = c(unadjusted$conf.int[1], adjusted$lower),
                 upper = c(unadjusted$conf.int[2], adjusted$upper), row.names = NULL))


bootstrap_coefficients <- with_seed(141, replicate(999, {
  index <- sample.int(nrow(d), nrow(d), replace = TRUE)
  ols_fit(X[index, ], d$latency_ms[index])$coefficients["revision"]
}))
bootstrap_interval <- quantile(bootstrap_coefficients, c(0.025, 0.975))
print(bootstrap_interval)
hist(bootstrap_coefficients, breaks = 35, col = "#c9e2e7", border = "white",
     xlab = "Adjusted revision difference (ms)", main = "Pairs-bootstrap uncertainty")
abline(v = c(-90, -50, 0), col = c("#607c58", "#d98c35", "black"), lty = c(1, 2, 3))


decision <- if (adjusted$upper < -50) "Interval supports an improvement exceeding 50 ms" else
  if (adjusted$lower > -50) "Interval does not support the 50 ms target" else
    "Uncertainty spans the 50 ms target; more precision is needed"
cat(sprintf("Adjusted difference: %.1f ms (95%% interval %.1f to %.1f).\n",
            adjusted$estimate, adjusted$lower, adjusted$upper))
cat(decision, "\n")
residuals <- adjusted_fit$residuals
plot(d$load, residuals, pch = 16, cex = 0.6, col = "#195d73", xlab = "Load", ylab = "Residual (ms)")
abline(h = 0, col = "#d98c35")

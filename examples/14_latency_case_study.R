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


par(bg = "white")
bootstrap_coefficients <- with_seed(141, replicate(999, {
  index <- sample.int(nrow(d), nrow(d), replace = TRUE)
  ols_fit(X[index, ], d$latency_ms[index])$coefficients["revision"]
}))
bootstrap_interval <- quantile(bootstrap_coefficients, c(0.025, 0.975))
print(bootstrap_interval)
hist(bootstrap_coefficients, breaks = 35, col = "#c9e2e7", border = "white",
     xlab = "Adjusted revision difference (ms)", main = "Pairs-bootstrap uncertainty")
abline(v = c(-90, -50, 0), col = c("#607c58", "#d98c35", "black"), lty = c(1, 2, 3))


par(bg = "white")
decision <- if (adjusted$upper < -50) "Interval supports an improvement exceeding 50 ms" else
  if (adjusted$lower > -50) "Interval does not support the 50 ms target" else
    "Uncertainty spans the 50 ms target; more precision is needed"
cat(sprintf("Adjusted difference: %.1f ms (95%% interval %.1f to %.1f).\n",
            adjusted$estimate, adjusted$lower, adjusted$upper))
cat(decision, "\n")
residuals <- adjusted_fit$residuals
plot(d$load, residuals, pch = 16, cex = 0.6, col = "#195d73", xlab = "Load", ylab = "Residual (ms)")
abline(h = 0, col = "#d98c35")


par(bg = "white")
cross <- simulate_repeated_latency(devices = 24, runs = 12, seed = 1401)
warm <- subset(cross, run > 0)
truth <- repeated_latency_truth()
print(truth)
print(table(first_revision = cross$revision[cross$run == 0 & cross$period == 1]))
print(aggregate(latency_ms ~ period + cold, transform(cross, cold = run == 0), mean))
device <- with(warm, tapply(latency_ms, list(device, revision), mean))
plot(c(0, 1), range(device), type = "n", xaxt = "n", xlab = "Revision",
     ylab = "Device mean warm latency (ms)", main = "Two measurements of each device mean")
axis(1, 0:1, c("Old", "New"))
segments(0, device[, 1], 1, device[, 2], col = "#1c677c80")
points(rep(0:1, each = nrow(device)), c(device), pch = 16, cex = 0.55)


D <- nrow(device)
diffs <- device[, 2] - device[, 1]
ref_mean <- t.test(diffs)
q95 <- function(z) unname(quantile(z, 0.95, type = 1))
by_device_p95 <- with(warm, tapply(latency_ms, list(device, revision), q95))
p95 <- with(warm, q95(latency_ms[revision == 1]) - q95(latency_ms[revision == 0]))
print(c(mean_of_device_p95_differences = mean(by_device_p95[, 2] - by_device_p95[, 1]),
        marginal_p95_difference = p95))
# One resample. Repeated device IDs must contribute their full block each time.
blocks <- split(warm, factor(warm$device, levels = seq_len(D)))
ids <- with_seed(1402, sample.int(D, D, replace = TRUE))
resample <- do.call(rbind, blocks[ids])
print(c(distinct_devices = length(unique(ids)), paired_mean_draw = mean(diffs[ids]),
        marginal_p95_draw = with(resample, q95(latency_ms[revision == 1]) - q95(latency_ms[revision == 0]))))
stopifnot(nrow(resample) == nrow(warm))


intervals <- paired_latency(cross, B = 999, seed = 1402)
print(intervals)
primary <- subset(intervals, target == "mean" & method == "paired_t")
guardrail <- subset(intervals, target == "p95" & method == "device_boot")
stopifnot(max(abs(c(primary$lower, primary$upper) - ref_mean$conf.int)) < 1e-8,
          abs(guardrail$estimate - p95) < 1e-8)
print(c(mean_improvement_supported = primary$upper < -50,
        p95_guardrail_supported = guardrail$upper < 0))


evidence <- read.csv(file.path(LAB_ROOT, "reports", "studies", "reference", "performance.csv"))
designs <- subset(evidence, study == "latency" & method %in% c("device_boot", "iid_runs"),
                  select = c(scenario, target, method, attempts, failures, width_success,
                             width_mcse, coverage_all, coverage_mcse, below_all))
print(designs, row.names = FALSE)

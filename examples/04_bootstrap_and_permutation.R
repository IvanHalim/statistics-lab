# Generated from lessons/04_bootstrap_and_permutation.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
x <- with_seed(41, rlnorm(60, meanlog = 0, sdlog = 0.7))
fits <- lapply(c("percentile", "basic", "bca"), function(method)
  bootstrap_ci(x, statistic = mean, B = 1999, method = method, seed = 42))
print(do.call(rbind, lapply(fits, function(f)
  data.frame(method = f$method, estimate = f$estimate, lower = f$conf.int[1], upper = f$conf.int[2], se = f$se))))
hist(fits[[1]]$draws, breaks = 40, col = "#c9e2e7", border = "white",
     main = "Bootstrap distribution of a mean", xlab = "Bootstrap estimate")
abline(v = fits[[1]]$estimate, col = "#d98c35", lwd = 2)


tiny <- c(1, 2, 9)
indices <- expand.grid(i = 1:3, j = 1:3, k = 1:3)
exact_means <- rowMeans(matrix(tiny[as.matrix(indices)], ncol = 3))
print(data.frame(value = as.numeric(names(table(exact_means))),
                 probability = as.vector(table(exact_means)) / 27))
empirical_se <- sqrt(mean((exact_means - mean(tiny))^2))
analytic_se <- sqrt(mean((tiny - mean(tiny))^2) / length(tiny))
sampled <- bootstrap_ci(tiny, B = 4999, seed = 421)
print(c(enumerated = empirical_se, analytic = analytic_se, simulated = sampled$se))
stopifnot(abs(empirical_se - analytic_se) < 1e-12)


median_fit <- bootstrap_ci(x, statistic = median, method = "percentile", seed = 43)
print(median_fit[c("estimate", "conf.int", "se")])
degenerate_message <- tryCatch(bootstrap_ci(rep(2, 8), method = "bca"), error = conditionMessage)
print(degenerate_message)


v <- c(1, 2, 3, 4, 6, 15, 28)
b <- bootstrap_ci(v, B = 1999, method = "bca", seed = 422)
leave_one <- vapply(seq_along(v), function(i) mean(v[-i]), numeric(1))
u <- mean(leave_one) - leave_one
acc <- sum(u^3) / (6 * sum(u^2)^1.5)
midrank <- mean(b$draws < mean(v)) + 0.5 * mean(b$draws == mean(v))
z0 <- qnorm(midrank)  # strictly interior for this sample
z <- qnorm(c(0.025, 0.975))
adjusted <- pnorm(z0 + (z0 + z) / (1 - acc * (z0 + z)))
ordinary <- unname(quantile(b$draws, c(0.025, 0.975), type = 7))
print(data.frame(omitted = v, jackknife_mean = leave_one, influence = u))
print(rbind(percentile = ordinary, basic = 2 * mean(v) - rev(ordinary),
            bca = unname(quantile(b$draws, adjusted))))
print(c(z0 = z0, acceleration = acc, lower_probability = adjusted[1], upper_probability = adjusted[2]))
stopifnot(isTRUE(all.equal(acc, b$acceleration)), max(abs(adjusted - b$probs)) < 1e-12,
          max(abs(quantile(b$draws, adjusted) - b$conf.int)) < 1e-10)


par(bg = "white")
exact <- permutation_test(c(1, 2), c(3, 4))
print(exact[c("estimate", "p.value", "permutations")])
stopifnot(abs(exact$p.value - 1 / 3) < 1e-12)
a <- with_seed(44, rnorm(25, 0.4, 1))
b <- with_seed(45, rnorm(25, 0, 1))
mc <- permutation_test(a, b, exact = FALSE, B = 4999, seed = 46)
print(mc[c("estimate", "p.value", "permutations")])
hist(mc$draws, col = "#c9e2e7", border = "white", main = "Permutation null distribution",
     xlab = "Permuted difference in means")
abline(v = mc$estimate, col = "#d98c35", lwd = 2)


readings <- function(offset) {
  f <- permutation_test(offset + 0:2, offset + 10:12)
  c(contrast = f$estimate, p = f$p.value, assignments = f$permutations)
}
print(rbind(original = readings(0), offset = readings(1e15)))
stopifnot(readings(1e15)["p"] == 2 / choose(6, 3))

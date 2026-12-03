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


median_fit <- bootstrap_ci(x, statistic = median, method = "percentile", seed = 43)
print(median_fit[c("estimate", "conf.int", "se")])
degenerate_message <- tryCatch(bootstrap_ci(rep(2, 8), method = "bca"), error = conditionMessage)
print(degenerate_message)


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

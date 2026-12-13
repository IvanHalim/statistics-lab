# Generated from lessons/12_multivariate_inference.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
Sigma <- matrix(c(1, 0.8, 0.8, 1.5), 2)
X <- with_seed(121, matrix(rnorm(160), 80, 2) %*% chol(Sigma))
X <- sweep(X, 2, c(0.3, 0.1), "+")
colnames(X) <- c("metric_A", "metric_B")
result <- hotelling_test(X)
print(result)
print(cor(X))


par(bg = "white")
A <- matrix(c(2, 1, -1, 3), 2)
stopifnot(abs(hotelling_test(X)$statistic - hotelling_test(X %*% A)$statistic) < 1e-8)
n <- nrow(X); p <- ncol(X)
cutoff <- p * (n - 1) / (n - p) * qf(0.95, p, n - p)
angles <- seq(0, 2 * pi, length.out = 300)
unit_circle <- cbind(cos(angles), sin(angles))
ellipse <- sweep(sqrt(cutoff / n) * unit_circle %*% chol(cov(X)), 2, colMeans(X), "+")
plot(ellipse, type = "l", asp = 1, col = "#195d73", lwd = 2,
     xlab = "Mean of A", ylab = "Mean of B", main = "95% confidence region for the mean vector")
points(matrix(colMeans(X), nrow = 1), pch = 19)
points(0, 0, pch = 4, col = "#d98c35", lwd = 2)


print(tryCatch(hotelling_test(cbind(1:10, 2 * (1:10))), error = conditionMessage))
individual_p <- apply(X, 2, function(z) t.test(z)$p.value)
print(data.frame(individual_p = individual_p, Holm = adjust_pvalues(individual_p, "holm")))

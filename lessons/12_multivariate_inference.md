# 12 · Multivariate means and covariance geometry

**Question:** How do we test a vector of means while accounting for correlations?

Hotelling's one-sample statistic is
$T^2=n(\bar x-\mu_0)^TS^{-1}(\bar x-\mu_0)$.
For IID multivariate normal observations,
$[(n-p)/(p(n-1))]T^2\sim F_{p,n-p}$ under the null.
This is an omnibus test of a vector; it does not identify individual nonzero coordinates.

```r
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
```

The inverse covariance measures distance relative to the cloud's shape. A change
in a low-variance direction can be more surprising than a larger change along a
high-variance direction. Transforming coordinates invertibly does not change T-squared.

```r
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
```

## Why high dimension changes the problem

The sample covariance cannot be invertible when p is too large relative to n.
Even with n > p, near-collinearity makes inversion unreliable. Shrinkage covariance
estimation is a meaningful extension, but inserting it into the formula does not
preserve the same exact F reference automatically.

```r
print(tryCatch(hotelling_test(cbind(1:10, 2 * (1:10))), error = conditionMessage))
individual_p <- apply(X, 2, function(z) t.test(z)$p.value)
print(data.frame(individual_p = individual_p, Holm = adjust_pvalues(individual_p, "holm")))
```

**Exercise:** Why is "at least one component differs" compatible with neither
individual component passing a multiplicity-adjusted test in the same sample?

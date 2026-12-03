# 05 · Linear models, heteroskedasticity, and diagnostics

**Question:** What uncertainty does a regression coefficient carry, and what changes
when the noise variance depends on the predictors?

OLS minimizes $\|y-X\beta\|^2$. The formal solution is
$(X^TX)^{-1}X^Ty$, but the implementation solves with QR decomposition for better
numerical stability. Under constant-variance independent errors,
$\mathrm{Cov}(\hat\beta)=\sigma^2(X^TX)^{-1}$.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
d <- simulate_latency(n = 300, seed = 51)
X <- model.matrix(~ revision + device_age + load, d)
classical <- ols_fit(X, d$latency_ms)
robust <- ols_fit(X, d$latency_ms, covariance = "HC3")
print(ols_table(classical))
print(ols_table(robust))
reference <- lm(latency_ms ~ revision + device_age + load, data = d)
stopifnot(max(abs(classical$coefficients - coef(reference))) < 1e-8)
```

HC3 replaces the constant-variance covariance with
$(X^TX)^{-1} X^T\operatorname{diag}[e_i^2/(1-h_i)^2]X(X^TX)^{-1}$.
This changes standard errors, not the OLS coefficients. It does not repair
confounding, a wrong conditional mean, serial dependence, or measurement error.
Here its t reference with residual degrees of freedom is an approximation.

```r
par(mfrow = c(1, 2))
plot(classical$fitted, classical$residuals, pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Fitted latency", ylab = "Residual", main = "Residual structure")
abline(h = 0, col = "#d98c35")
plot(d$load, abs(classical$residuals), pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Load", ylab = "Absolute residual", main = "Changing noise variance")
par(mfrow = c(1, 1))
```

## Mean response versus a future observation

A confidence interval targets $E[Y\mid X=x]$. A prediction interval for a future
individual adds noise variance. HC3 alone provides no conditional noise model,
so the lab deliberately rejects an HC3 individual prediction interval.
For a controlled comparison, the next example uses homoskedastic normal data.

```r
small <- with_seed(52, { z <- seq(-2, 2, length.out = 60); data.frame(z = z, y = 1 + 2 * z + rnorm(60)) })
f <- ols_fit(model.matrix(~ z, small), small$y)
grid <- data.frame(z = seq(-2.5, 2.5, length.out = 100)); newX <- model.matrix(~ z, grid)
ci <- ols_predict(f, newX, "confidence"); pi <- ols_predict(f, newX, "prediction")
plot(small$z, small$y, pch = 16, cex = 0.5, xlab = "z", ylab = "Response", main = "Two different interval targets")
matlines(grid$z, ci[, c("lower", "upper")], col = "#195d73", lty = 1, lwd = 2)
matlines(grid$z, pi[, c("lower", "upper")], col = "#d98c35", lty = 2)
legend("topleft", c("Mean confidence", "Individual prediction"), col = c("#195d73", "#d98c35"), lty = c(1, 2), bty = "n")
```

## Collinearity is an identification issue

Adding the same predictor twice makes the coefficient vector nonidentifiable.
The implementation checks column rank and refuses the fit. Near-collinearity can
still create large uncertainty even when the design is technically full rank.

```r
print(tryCatch(ols_fit(cbind(X, duplicated_load = d$load), d$latency_ms), error = conditionMessage))
```

**Exercise:** Why can a model have useful predictions but uncertain individual
coefficients? Explain using two strongly correlated predictors.

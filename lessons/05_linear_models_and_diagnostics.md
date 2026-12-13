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
par(bg = "white", mfrow = c(1, 2))
plot(classical$fitted, classical$residuals, pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Fitted latency", ylab = "Residual", main = "Residual structure")
abline(h = 0, col = "#d98c35")
plot(d$load, abs(classical$residuals), pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Load", ylab = "Absolute residual", main = "Changing noise variance")
par(mfrow = c(1, 1))
```

## Follow six observations through the QR fit

For a tall full-rank design, write $X=QR$ with orthonormal columns in $Q$.
Project $y$ into the fitted subspace to obtain $Q^Ty$. Back substitution in
$R\hat\beta=Q^Ty$ recovers the coefficients. The fitted vector is $QQ^Ty$,
so the diagonal of $QQ^T$ is the vector of leverages $h_i=\sum_jQ_{ij}^2$.
The last predictor below lies beyond the rest of the sample.

```r
z6 <- c(-2, -1, 0, 1, 2, 6)
y6 <- c(0.3, 0.8, 2.2, 3.4, 3.7, 9.6)
A <- cbind(intercept = 1, z = z6)
decomp <- qr(A)
Q <- qr.Q(decomp)
R <- qr.R(decomp)
beta_qr <- backsolve(R, crossprod(Q, y6))  # pivot order is unchanged here
h <- rowSums(Q^2)
err <- y6 - drop(Q %*% crossprod(Q, y6))
reference6 <- lm(y6 ~ z6)
print(data.frame(z = z6, residual = err, leverage = h, deleted_residual = err / (1 - h)))
stopifnot(max(abs(beta_qr - coef(reference6))) < 1e-12,
          max(abs(h - hatvalues(reference6))) < 1e-12, abs(sum(h) - ncol(A)) < 1e-12)
```

Conditional on $X$, the coefficient covariance is $H X^T\Omega X H$, where
$H=(X^TX)^{-1}$. With independent equal-variance errors it reduces to
$\hat\sigma^2 H$. The ordinary residual for a high-leverage point is pulled
towards zero because that point helps fit its own value. Remove it from the fit
and its prediction error becomes $e_i/(1-h_i)$. HC3 inserts the square of this
deleted error into each diagonal entry of $\Omega$. Verify the deletion identity
with six separate `lm` fits.

```r
deleted <- vapply(seq_along(z6), function(i) {
  train <- data.frame(z = z6[-i], y = y6[-i])
  y6[i] - unname(predict(lm(y ~ z, train), data.frame(z = z6[i])))
}, numeric(1))
H <- chol2inv(R)
V3 <- H %*% crossprod(A * deleted) %*% H
print(cbind(classical_se = sqrt(diag(vcov(reference6))), hc3_se = sqrt(diag(V3))))
stopifnot(max(abs(deleted - err / (1 - h))) < 1e-12,
          max(abs(V3 - ols_fit(A, y6, "HC3")$vcov)) < 1e-12)
# A predictor level represented just once has h = 1.
print(tryCatch(ols_fit(cbind(1, c(0, 0, 0, 1)), c(2, 4, 3, 8), "HC3"), error = conditionMessage))
```

## Mean response versus a future observation

A confidence interval targets $E[Y\mid X=x]$. A prediction interval for a future
individual adds noise variance. HC3 alone provides no conditional noise model,
so the lab deliberately rejects an HC3 individual prediction interval.
For a controlled comparison, the next example uses homoskedastic normal data.

```r
par(bg = "white")
small <- with_seed(52, { z <- seq(-2, 2, length.out = 60); data.frame(z = z, y = 1 + 2 * z + rnorm(60)) })
f <- ols_fit(model.matrix(~ z, small), small$y)
grid <- data.frame(z = seq(-2.5, 2.5, length.out = 100)); newX <- model.matrix(~ z, grid)
ci <- ols_predict(f, newX, "confidence"); pi <- ols_predict(f, newX, "prediction")
plot(small$z, small$y, pch = 16, cex = 0.5, xlab = "z", ylab = "Response", main = "Two different interval targets")
matlines(grid$z, ci[, c("lower", "upper")], col = "#195d73", lty = 1, lwd = 2)
matlines(grid$z, pi[, c("lower", "upper")], col = "#d98c35", lty = 2)
legend("topleft", c("Mean confidence", "Individual prediction"), col = c("#195d73", "#d98c35"), lty = c(1, 2), bty = "n")
```

At a new design vector $a$, the estimated variance of the fitted mean is
$a^T\widehat{\mathrm{Cov}}(\hat\beta)a$. For one independent future observation,
add its noise variance. Under homoskedastic Gaussian errors the same residual-df
$t$ quantile scales both standard errors. In a heteroskedastic setting the future
noise variance at $a$ must be modeled separately.

```r
a <- matrix(c(1, 0), nrow = 1)
mean_var <- drop(a %*% f$vcov %*% t(a))
print(c(mean_se = sqrt(mean_var), individual_se = sqrt(mean_var + f$sigma2)))
ref_mean <- predict(lm(y ~ z, small), data.frame(z = 0), interval = "confidence")
stopifnot(max(abs(as.matrix(ols_predict(f, a)) - ref_mean)) < 1e-10)
```

**Exercise.** Repeat a measurement at the center of the design after collecting
many more independent training rows. Which band can keep substantial width?
**Solution.** As information about the mean increases, the first variance term
shrinks. A fresh measurement still has its own noise, so the prediction band can
remain wide.

## Collinearity is an identification issue

Adding the same predictor twice makes the coefficient vector nonidentifiable.
The implementation checks column rank and refuses the fit. Near-collinearity can
still create large uncertainty even when the design is technically full rank.

```r
print(tryCatch(ols_fit(cbind(X, duplicated_load = d$load), d$latency_ms), error = conditionMessage))
```

**Exercise:** Why can a model have useful predictions but uncertain individual
coefficients? Explain using two strongly correlated predictors.

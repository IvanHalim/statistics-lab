# Generated from lessons/05_linear_models_and_diagnostics.md; edit that source.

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


par(bg = "white", mfrow = c(1, 2))
plot(classical$fitted, classical$residuals, pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Fitted latency", ylab = "Residual", main = "Residual structure")
abline(h = 0, col = "#d98c35")
plot(d$load, abs(classical$residuals), pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Load", ylab = "Absolute residual", main = "Changing noise variance")
par(mfrow = c(1, 1))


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


par(bg = "white")
small <- with_seed(52, { z <- seq(-2, 2, length.out = 60); data.frame(z = z, y = 1 + 2 * z + rnorm(60)) })
f <- ols_fit(model.matrix(~ z, small), small$y)
grid <- data.frame(z = seq(-2.5, 2.5, length.out = 100)); newX <- model.matrix(~ z, grid)
ci <- ols_predict(f, newX, "confidence"); pi <- ols_predict(f, newX, "prediction")
plot(small$z, small$y, pch = 16, cex = 0.5, xlab = "z", ylab = "Response", main = "Two different interval targets")
matlines(grid$z, ci[, c("lower", "upper")], col = "#195d73", lty = 1, lwd = 2)
matlines(grid$z, pi[, c("lower", "upper")], col = "#d98c35", lty = 2)
legend("topleft", c("Mean confidence", "Individual prediction"), col = c("#195d73", "#d98c35"), lty = c(1, 2), bty = "n")


a <- matrix(c(1, 0), nrow = 1)
mean_var <- drop(a %*% f$vcov %*% t(a))
print(c(mean_se = sqrt(mean_var), individual_se = sqrt(mean_var + f$sigma2)))
ref_mean <- predict(lm(y ~ z, small), data.frame(z = 0), interval = "confidence")
stopifnot(max(abs(as.matrix(ols_predict(f, a)) - ref_mean)) < 1e-10)


print(tryCatch(ols_fit(cbind(X, duplicated_load = d$load), d$latency_ms), error = conditionMessage))

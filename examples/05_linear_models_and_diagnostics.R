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


par(mfrow = c(1, 2))
plot(classical$fitted, classical$residuals, pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Fitted latency", ylab = "Residual", main = "Residual structure")
abline(h = 0, col = "#d98c35")
plot(d$load, abs(classical$residuals), pch = 16, cex = 0.5, col = "#195d73",
     xlab = "Load", ylab = "Absolute residual", main = "Changing noise variance")
par(mfrow = c(1, 1))


small <- with_seed(52, { z <- seq(-2, 2, length.out = 60); data.frame(z = z, y = 1 + 2 * z + rnorm(60)) })
f <- ols_fit(model.matrix(~ z, small), small$y)
grid <- data.frame(z = seq(-2.5, 2.5, length.out = 100)); newX <- model.matrix(~ z, grid)
ci <- ols_predict(f, newX, "confidence"); pi <- ols_predict(f, newX, "prediction")
plot(small$z, small$y, pch = 16, cex = 0.5, xlab = "z", ylab = "Response", main = "Two different interval targets")
matlines(grid$z, ci[, c("lower", "upper")], col = "#195d73", lty = 1, lwd = 2)
matlines(grid$z, pi[, c("lower", "upper")], col = "#d98c35", lty = 2)
legend("topleft", c("Mean confidence", "Individual prediction"), col = c("#195d73", "#d98c35"), lty = c(1, 2), bty = "n")


print(tryCatch(ols_fit(cbind(X, duplicated_load = d$load), d$latency_ms), error = conditionMessage))

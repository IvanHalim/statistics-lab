# Generated from lessons/06_generalized_linear_models.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
d <- with_seed(61, {
  z <- rnorm(400); p <- plogis(-0.7 + 1.1 * z)
  data.frame(z = z, y = rbinom(400, 1, p))
})
X <- model.matrix(~ z, d)
custom <- logistic_irls(X, d$y)
reference <- glm(y ~ z, data = d, family = binomial())
print(cbind(custom = custom$coefficients, glm = coef(reference)))
stopifnot(max(abs(custom$coefficients - coef(reference))) < 1e-6)
print(c(iterations = custom$iterations, loglik = custom$loglik))


se <- sqrt(diag(custom$vcov))
print(data.frame(term = names(custom$coefficients), odds_ratio = exp(custom$coefficients),
                 lower = exp(custom$coefficients - qnorm(0.975) * se),
                 upper = exp(custom$coefficients + qnorm(0.975) * se)))
z <- seq(-3, 3, length.out = 200)
plot(z, plogis(custom$coefficients[1] + custom$coefficients[2] * z), type = "l",
     col = "#195d73", lwd = 2, ylim = c(0, 1), xlab = "Predictor", ylab = "Probability")


separation <- tryCatch(logistic_irls(cbind(1, seq(-2, 2, length.out = 20)), rep(c(0, 1), each = 10)),
                       error = conditionMessage)
print(separation)


counts <- with_seed(62, {
  load <- runif(200); exposure <- runif(200, 1, 4)
  events <- rpois(200, exposure * exp(0.3 + 0.8 * load))
  data.frame(load, exposure, events)
})
poisson <- glm(events ~ load + offset(log(exposure)), data = counts, family = poisson())
print(summary(poisson)$coefficients)
print(c(pearson_dispersion = sum(residuals(poisson, type = "pearson")^2) / df.residual(poisson)))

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


x8 <- c(-2, -1, -1, 0, 0, 1, 1, 2)
y8 <- c(0, 0, 1, 0, 1, 0, 1, 1)
A <- cbind(1, x8)
eta <- rep(0, length(y8))
p <- plogis(eta)
w <- p * (1 - p)
score <- drop(crossprod(A, y8 - p))
info <- crossprod(A, w * A)
step <- solve(info, score)
working_y <- eta + (y8 - p) / w
wls <- lm.wfit(A, working_y, w)$coefficients
ref_ll <- function(b) sum(dbinom(y8, 1, plogis(drop(A %*% b)), log = TRUE))
print(rbind(score = score, newton_step = step, weighted_ls_step = wls,
            converged = logistic_irls(A, y8)$coefficients))
print(c(start = ref_ll(c(0, 0)), after_step = ref_ll(step)))
stopifnot(max(abs(step - wls)) < 1e-12, ref_ll(step) > ref_ll(c(0, 0)))


bad <- c(0, 4)
eta <- drop(A %*% bad)
p <- plogis(eta)
direction <- solve(crossprod(A, A * (p * (1 - p))), crossprod(A, y8 - p))
fractions <- 2^-(0:8)
ll <- vapply(fractions, function(s) ref_ll(bad + s * direction), numeric(1))
accepted <- which(ll >= ref_ll(bad))[1]
print(data.frame(step_fraction = fractions[seq_len(accepted)], loglik = ll[seq_len(accepted)]))
stopifnot(accepted > 1, is.finite(ll[accepted]))
huge <- c(-1000, 1000)
print(pmax(huge, 0) + log1p(exp(-abs(huge))))


par(bg = "white")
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

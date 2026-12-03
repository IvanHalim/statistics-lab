# 06 · Generalized linear models and likelihood geometry

**Question:** How can regression respect binary outcomes and count-valued observations?

For Bernoulli data, logistic regression models
$\log[p_i/(1-p_i)]=x_i^T\beta$. The log likelihood is
$\sum_i[y_i\eta_i-\log(1+e^{\eta_i})]$.
Its score is $X^T(y-p)$ and negative Hessian is $X^TWX$, with
$W_{ii}=p_i(1-p_i)$. Newton updates lead to iteratively reweighted least squares.

The custom implementation uses a stable softplus expression and step halving when
a full Newton step lowers likelihood. It supports Bernoulli rows, not binomial
trial counts, observation weights, or regularization.

```r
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
```

## Odds ratios, probabilities, and asymptotic uncertainty

An exponentiated coefficient is an odds ratio for a one-unit change holding other
predictors fixed. It is not a risk ratio or a fixed change in probability.
Inverse observed information supplies approximate coefficient covariance.

```r
se <- sqrt(diag(custom$vcov))
print(data.frame(term = names(custom$coefficients), odds_ratio = exp(custom$coefficients),
                 lower = exp(custom$coefficients - qnorm(0.975) * se),
                 upper = exp(custom$coefficients + qnorm(0.975) * se)))
z <- seq(-3, 3, length.out = 200)
plot(z, plogis(custom$coefficients[1] + custom$coefficients[2] * z), type = "l",
     col = "#195d73", lwd = 2, ylim = c(0, 1), xlab = "Predictor", ylab = "Probability")
```

## Separation is not successful learning of an infinite coefficient

If a predictor perfectly separates the classes, a finite unpenalized MLE may not
exist. The lab raises an error for nonconvergence or extreme, unstable fits.
That is a conservative diagnostic, not a complete separation detector. Specialized
methods such as penalized likelihood or proper Bayesian priors are outside this implementation.

```r
separation <- tryCatch(logistic_irls(cbind(1, seq(-2, 2, length.out = 20)), rep(c(0, 1), each = 10)),
                       error = conditionMessage)
print(separation)
```

## Poisson GLM as a reference-backed extension

We use `stats::glm` directly for a Poisson log-link example; no custom Poisson
solver is claimed. A Poisson model assumes conditional variance equals the mean.
An exposure offset has fixed coefficient one and models a rate rather than a raw count.

```r
counts <- with_seed(62, {
  load <- runif(200); exposure <- runif(200, 1, 4)
  events <- rpois(200, exposure * exp(0.3 + 0.8 * load))
  data.frame(load, exposure, events)
})
poisson <- glm(events ~ load + offset(log(exposure)), data = counts, family = poisson())
print(summary(poisson)$coefficients)
print(c(pearson_dispersion = sum(residuals(poisson, type = "pearson")^2) / df.residual(poisson)))
```

**Exercise:** Why can a Poisson model's fitted means look reasonable while its
standard errors are misleading for strongly overdispersed data?

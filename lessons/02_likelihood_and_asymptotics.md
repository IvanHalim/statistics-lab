# 02 · Likelihood, sufficient statistics, and asymptotic inference

**Question:** How does a probability model become an estimator and an uncertainty interval?

For IID exponential observations with rate $\lambda$,
$\ell(\lambda)=n\log\lambda-\lambda\sum_i x_i$.
The score is $n/\lambda-\sum x_i$, so $\hat\lambda=n/\sum x_i$.
The factorization shows that the sum is sufficient for the rate. Fisher information
is $n/\lambda^2$, giving the asymptotic standard error $\hat\lambda/\sqrt n$.
The rate MLE is biased in finite samples; consistency does not imply unbiasedness.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
x <- with_seed(21, rexp(30, rate = 2))
fit <- exponential_mle(x)
print(fit)
rates <- seq(0.5, 4, length.out = 300)
loglik <- length(x) * log(rates) - rates * sum(x)
plot(rates, loglik - max(loglik), type = "l", lwd = 2, col = "#195d73",
     xlab = "Rate", ylab = "Relative log likelihood", main = "The likelihood's curvature")
abline(v = fit$rate, col = "#d98c35", lty = 2)
```

## Exact and asymptotic intervals answer the same parameter question

The pivot $2\lambda\sum X_i\sim\chi^2_{2n}$ gives an exact interval under the
exponential model. The likelihood-ratio set solves
$2[\ell(\hat\lambda)-\ell(\lambda)]\leq\chi^2_{1,0.95}$, using Wilks' asymptotic
reference. Solving in log-rate space guarantees positive endpoints.

```r
lr <- exponential_lr_interval(x)
wald <- fit$rate + c(-1, 1) * qnorm(0.975) * fit$se
print(rbind(exact = fit$exact_interval, likelihood_ratio = lr, wald = wald))
observed_lr <- 2 * (fit$loglik - (length(x) * log(lr) - lr * sum(x)))
stopifnot(max(abs(observed_lr - qchisq(0.95, 1))) < 1e-6)
```

## MLE bias and denominator choices

For a normal model, the variance MLE divides the residual sum of squares by $n$;
the familiar unbiased variance divides by $n-1$. Neither name by itself says which
has smaller mean squared error. Bias and MSE are different properties.

```r
n <- 8
variances <- with_seed(22, replicate(4000, {
  z <- rnorm(n, sd = 2); f <- normal_mle(z)
  c(MLE = f$variance, unbiased = f$variance_unbiased)
}))
print(data.frame(estimator = rownames(variances), bias = rowMeans(variances) - 4,
                 mse = rowMeans((variances - 4)^2)))
```

## Delta method for transformed parameters

For a differentiable $g$, approximately
$\mathrm{Var}(g(\hat\theta))=\nabla g^T\mathrm{Cov}(\hat\theta)\nabla g$.
For the exponential mean $g(\lambda)=1/\lambda$, the gradient is $-1/\lambda^2$.
Linearization is local: a ratio whose denominator is near zero is a poor candidate.

```r
transformed <- delta_method(fit$rate, matrix(fit$se^2, 1, 1), -1 / fit$rate^2, 1 / fit$rate)
print(transformed)
print(c(exact_mean_lower = 1 / fit$exact_interval[2], exact_mean_upper = 1 / fit$exact_interval[1]))
```

**Exercise:** Why does taking reciprocal endpoints in reversed order preserve an
interval's coverage, whereas constructing a new delta-method interval need not?

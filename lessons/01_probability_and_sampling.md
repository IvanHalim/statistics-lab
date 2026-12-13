# 01 · Probability, sampling, and the limits of the CLT

**Question:** Why do sample means stabilize, and when should we distrust that intuition?
We connect discrete expectations and Gamma simulations from introductory coursework
to sampling distributions, bias, consistency, and a counterexample.

For IID observations with finite variance, $E[\bar X]=\mu$ and
$\mathrm{Var}(\bar X)=\sigma^2/n$. The central limit theorem concerns the
distribution of a standardized **mean**, not the raw observations.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
outcomes <- c(0, 100, 400, 1000)
probabilities <- c(0.35, 0.4, 0.2, 0.05)
mu <- sum(outcomes * probabilities)
variance <- sum((outcomes - mu)^2 * probabilities)
draws <- with_seed(11, sample(outcomes, 10000, replace = TRUE, prob = probabilities))
print(c(theoretical_mean = mu, empirical_mean = mean(draws), theoretical_sd = sqrt(variance)))
barplot(rbind(probabilities, as.numeric(table(factor(draws, levels = outcomes))) / length(draws)),
        beside = TRUE, names.arg = outcomes, col = c("#195d73", "#d98c35"),
        legend.text = c("Theory", "Simulation"), main = "A discrete probability model")
```

## Gamma shape, rate, and scale

R's `rgamma` accepts a **rate** or **scale**. For shape $a$ and scale $b$,
the mean is $ab$ and variance is $ab^2$. Naming the parameter prevents a
reciprocal error that can quietly invalidate an experiment.

```r
par(bg = "white")
shape <- 2; scale <- 7
g <- with_seed(12, rgamma(10000, shape = shape, scale = scale))
print(c(empirical_mean = mean(g), theoretical_mean = shape * scale,
        empirical_variance = var(g), theoretical_variance = shape * scale^2))
hist(g, probability = TRUE, breaks = 45, col = "#c9e2e7", border = "white",
     main = "Gamma sample and generating density", xlab = "Value")
curve(dgamma(x, shape = shape, scale = scale), add = TRUE, col = "#195d73", lwd = 2)
```

## Consistency and mean squared error

For exponential data with rate 1, the sample mean is unbiased with MSE $1/n$.
The sample variance divided by $n$ is the estimated variance of the mean; it is not
the variance of an individual observation. Each row below uses 3,000 independent datasets.

```r
par(bg = "white")
sizes <- c(5, 20, 100, 500)
experiments <- lapply(sizes, function(n) {
  means <- with_seed(100 + n, replicate(3000, mean(rexp(n))))
  data.frame(n = n, bias = mean(means) - 1, mse = mean((means - 1)^2), theory = 1 / n)
})
print(do.call(rbind, experiments))
standardized <- with_seed(15, replicate(4000, sqrt(50) * (mean(rexp(50)) - 1)))
qqnorm(standardized, pch = 16, cex = 0.35, col = "#195d73", main = "Normal approximation to a sample mean")
qqline(standardized, col = "#d98c35", lwd = 2)
```

## A failure case: Cauchy observations

The Cauchy distribution has no finite population mean or variance. Its sample mean
has the same Cauchy distribution at every sample size. More data do not rescue the
mean as an estimator of a nonexistent expectation. The population median is well-defined.

```r
cauchy_results <- do.call(rbind, lapply(c(10, 100, 1000), function(n) {
  summaries <- with_seed(n + 500, replicate(1000, { z <- rcauchy(n); c(mean = mean(z), median = median(z)) }))
  data.frame(n = n, mean_IQR = IQR(summaries[1, ]), median_IQR = IQR(summaries[2, ]))
}))
print(cauchy_results)
```

**Interpretation:** A narrowing sampling distribution depends on both the estimator
and the data-generating model. The Cauchy example does not contradict the CLT;
it violates its finite-variance condition.

**Exercise:** For exponential samples, compare the MSE of the sample mean with
`(n * mean(x) + 5) / (n + 5)`. Which estimator benefits when the true mean is near 1,
and what changes when the true mean is 5?

# 08 · Hierarchical models and partial pooling

**Question:** How should we estimate several related group means when some are much noisier than others?

The implemented model is a normal observation model for **group estimates with known
standard errors**. It does not estimate raw within-group variances:

$$y_j\mid\theta_j\sim N(\theta_j,s_j^2),\quad
\theta_j\mid\mu,\tau^2\sim N(\mu,\tau^2).$$

Proper priors are $\mu\sim N(\mu_0,s_0^2)$ and
$\tau^2\sim\mathrm{InvGamma}(a_0,b_0)$.
The group conditional variance is $v_j=(s_j^{-2}+\tau^{-2})^{-1}$ and its mean is
$v_j(y_j/s_j^2+\mu/\tau^2)$. This is the mathematical source of partial pooling.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
y <- c(-3.0, -1.0, 0.2, 1.0, 2.8, 5.0)
se <- c(2.5, 0.4, 0.5, 0.7, 1.2, 3.0)
chains <- lapply(81:84, function(seed)
  hierarchical_normal(y, se, draws = 3000, burn = 1500, seed = seed, mu_sd = 5, a0 = 2, b0 = 1))
print(split_rhat(chains))
draws <- do.call(rbind, chains)
theta_columns <- paste0("theta", seq_along(y))
posterior_means <- colMeans(draws[, theta_columns])
print(data.frame(group = seq_along(y), observation = y, known_se = se, partially_pooled = posterior_means))
```

## Derive and check one complete sweep

1. **Group effects.** Keep the terms involving $\theta_j$ in the log posterior:
   $-\{(y_j-\theta_j)^2/s_j^2+(\theta_j-\mu)^2/\tau^2\}/2$. Completing the square
   gives the normal conditional above. Its mean can also be written
   $w_j y_j+(1-w_j)\mu$, with $w_j=\tau^2/(\tau^2+s_j^2)$. With $\tau^2=1$ the
   observation at SE 0.4 gets weight 0.86, while the one at SE 3 gets weight 0.10.
2. **Common mean.** Collect $\sum_j(\theta_j-\mu)^2/\tau^2+(\mu-\mu_0)^2/s_0^2$.
   The coefficient of $\mu^2$ is $P=J/\tau^2+1/s_0^2$. The linear term gives
   $m=(\sum_j\theta_j/\tau^2+\mu_0/s_0^2)/P$, hence $\mu\mid\cdot\sim N(m,1/P)$.
3. **Between-group variance.** With $t=\tau^2$, the group densities contribute
   $t^{-J/2}\exp[-\sum_j(\theta_j-\mu)^2/(2t)]$. Multiply by the prior kernel
   $t^{-(a_0+1)}e^{-b_0/t}$. This is an inverse gamma with shape $a_0+J/2$ and
   scale $b_0+\sum_j(\theta_j-\mu)^2/2$. Its reciprocal is gamma with that **rate**.

Compute one transition in update order. Each step conditions on the most recently
drawn values. This short calculation is checked against the first retained row of
the reusable sampler with warm-up set to zero just for this check.

```r
first <- with_seed(86, {
  mu <- rnorm(1, 0, 5)
  t <- 1 / rgamma(1, shape = 2, rate = 1)
  w <- t / (t + se^2)
  theta <- rnorm(length(y), w * y + (1 - w) * mu, sqrt(w * se^2))
  precision <- length(y) / t + 1 / 25
  mu <- rnorm(1, sum(theta) / t / precision, 1 / sqrt(precision))
  t <- 1 / rgamma(1, 2 + length(y) / 2, rate = 1 + sum((theta - mu)^2) / 2)
  c(mu, t, theta)
})
sampler_first <- hierarchical_normal(y, se, draws = 2, burn = 0, seed = 86, mu_sd = 5)[1, ]
print(rbind(worked = first, sampler = sampler_first))
stopifnot(max(abs(first - sampler_first)) < 1e-12)
```

These transitions leave the joint posterior invariant. Autocorrelation persists
after warm-up. Assess the chains before using their averages.

```r
par(bg = "white", mfrow = c(1, 2))
matplot(sapply(chains, function(x) x[, "mu"]), type = "l", lty = 1,
        col = c("#195d7380", "#d98c3580", "#607c5880", "#a16e8b80"),
        xlab = "Post-warmup iteration", ylab = "mu", main = "Four independently initialized chains")
acf(chains[[1]][, "tau2"], main = "Autocorrelation of tau squared")
par(mfrow = c(1, 1))
```

`split_rhat` is the **classical split** diagnostic, not modern rank-normalized
R-hat. Values near one do not prove convergence. Inspect traces, autocorrelation,
multiple initializations and sensitivity alongside the mean-specific diagnostics below.

## How much simulation error remains in a mean?

Let $\gamma_k$ be the lag-$k$ covariance of a stationary scalar chain. A Markov
chain central limit theorem gives variance approximately
$L/N$ for a pooled mean from independent, equally long chains, where
$L=\gamma_0+2\sum_{k\geq1}\gamma_k$. For batches of length $b$, estimate $L$ by
$b$ times the variance of consecutive, nonoverlapping batch averages *within* each
chain. Average these estimates across chains. The resulting numerical standard
error is $\sqrt{\hat L/N}$. The mean ESS is the number of independent posterior
draws with the same mean variance, $s_{\rm post}^2/\mathrm{MCSE}^2$.

```r
diag_mean <- mcmc_mean_diagnostics(chains)
print(diag_mean)
print(mcmc_mean_diagnostics(chains, batch_size = 100)[1:2, c("parameter", "ess_mean", "mcse_mean")])
shifted <- chains
shifted[[1]][, "mu"] <- shifted[[1]][, "mu"] + 4
print(c(original_Rhat = unname(split_rhat(chains)["mu"]),
        displaced_Rhat = unname(split_rhat(shifted)["mu"])))
```

The posterior SD describes uncertainty about a parameter given these observations.
MCSE describes the numerical precision of its estimated posterior mean. Batches
shorter than the dependence time can understate MCSE. Splitting and comparing
chains can reveal a displaced chain. All chains could still miss the same mode.
The within-chain batch calculation presupposes a common stationary distribution.

## An independent reference by integrating out the group effects

For fixed $t$, $y_j\mid\mu,t\sim N(\mu,s_j^2+t)$. Complete the square in $\mu$
as above with variances $D_j=s_j^2+t$. Integrating out $\mu$ contributes a factor
$\sqrt{v}$, where $v=(1/25+\sum_j1/D_j)^{-1}$. On the grid $z=\log t$, the
inverse-gamma density times the Jacobian gives $\exp(-2z-1/t)$. Normalize these
weights to compute the posterior means. This deterministic one-dimensional
quadrature uses the observations directly, independently of the Gibbs transitions.

```r
integrated <- function(z) {
  t <- exp(z)
  D <- se^2 + t
  v <- 1 / (1 / 25 + sum(1 / D))
  m <- v * sum(y / D)
  logw <- (log(v) - sum(log(D)) - m^2 / 25 - sum((y - m)^2 / D)) / 2 - 2*z - 1/t
  c(logw = logw, mu = m, tau2 = t)
}
grid_mean <- function(grid) {
  tab <- vapply(grid, integrated, numeric(3))
  weights <- exp(tab["logw", ] - max(tab["logw", ]))
  drop(tab[c("mu", "tau2"), ] %*% (weights / sum(weights)))
}
ref <- grid_mean(seq(-12, 10, length.out = 2001))
ref_fine <- grid_mean(seq(-14, 12, length.out = 4001))
check <- diag_mean[1:2, ]
print(data.frame(parameter = check$parameter, quadrature = ref, sampled = check$mean,
                 error_in_mcse = (check$mean - ref) / check$mcse_mean))
stopifnot(max(abs(ref - ref_fine)) < 1e-7,
          all(abs(check$mean - ref) < 6 * check$mcse_mean))
```

```r
par(bg = "white")
limits <- apply(draws[, theta_columns], 2, quantile, probs = c(0.025, 0.975))
plot(seq_along(y), y, pch = 1, ylim = range(c(y, limits)), xlab = "Group", ylab = "Mean",
     main = "Noisy groups borrow more information")
points(seq_along(y), posterior_means, pch = 19, col = "#195d73")
arrows(seq_along(y), limits[1, ], seq_along(y), limits[2, ], angle = 90, code = 3, length = 0.05, col = "#195d73")
legend("topleft", c("Observed estimate", "Posterior mean and 95% interval"), pch = c(1, 19),
       col = c("black", "#195d73"), bty = "n", cex = 0.8)
```

## Variance-prior sensitivity

With few groups, the between-group variance prior can matter substantially.
Changing it is a substantive model change, not merely a numerical tuning choice.

```r
alternative <- lapply(85:88, function(seed)
  hierarchical_normal(y, se, draws = 3000, burn = 1500, seed = seed, mu_sd = 5, a0 = 2, b0 = 4))
sensitive <- mcmc_mean_diagnostics(alternative)
print(data.frame(parameter = diag_mean$parameter[1:2], default = diag_mean$mean[1:2],
                 wider_prior = sensitive$mean[1:2], wider_prior_mcse = sensitive$mcse_mean[1:2],
                 wider_prior_Rhat = split_rhat(alternative)[1:2]))
```

**Exercise:** Explain why replacing all group estimates with their common average
is different from partial pooling, even if both reduce variability.

**Worked solution.** At fixed between-group variance, a group's own observation gets
weight $t/(t+s_j^2)$. Complete pooling sets this weight to zero for every group.
The Gibbs sampler averages the conditional estimates over uncertainty in both $t$
and the common mean. An imprecise group can borrow heavily while a precise group
retains a distinctive estimate.

# 11 · Nonparametric distributions and simultaneous uncertainty

**Question:** Can we estimate a distribution without choosing a normal, Gamma, or other parametric family?

The empirical distribution function is $F_n(t)=n^{-1}\sum_i I(X_i\leq t)$.
For IID observations, the Dvoretzky–Kiefer–Wolfowitz inequality gives
$P(\sup_t|F_n(t)-F(t)|>\epsilon)\leq2e^{-2n\epsilon^2}$.
Setting $\epsilon=\sqrt{\log(2/\alpha)/(2n)}$ produces a conservative simultaneous
confidence band. This is stronger than a collection of pointwise intervals.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
x <- with_seed(111, rexp(180, rate = 1))
band <- ecdf_band(x)
print(head(band))
plot(ecdf(x), main = "Distribution-free simultaneous ECDF band", xlab = "Value", ylab = "Cumulative probability",
     col = "#195d73", verticals = TRUE, do.points = FALSE)
lines(band$x, band$lower, type = "s", col = "#d98c35")
lines(band$x, band$upper, type = "s", col = "#d98c35")
curve(pexp(x), add = TRUE, lty = 2, lwd = 2)
```

The table reports right-continuous values at observed support points; the full band
is obtained by applying the same epsilon to the entire step function, including
its left limits and tails. Connecting rows with straight lines would change that function.

## Kernel density estimation is smoothing, not a confidence band

Bandwidth controls a bias–variance tradeoff. A visually detailed curve may mostly
describe sample noise. We use R's established `density()` implementation, and make
the bandwidth choice visible rather than presenting one smoothed curve as truth.

```r
par(bg = "white")
base <- density(x)
plot(base, col = "#195d73", lwd = 2, main = "Bandwidth changes the story", xlab = "Value")
lines(density(x, bw = base$bw / 2), col = "#d98c35")
lines(density(x, bw = base$bw * 2), col = "#607c58")
legend("topright", c("Default", "Half bandwidth", "Double bandwidth"),
       lty = 1, col = c("#195d73", "#d98c35", "#607c58"), bty = "n")
```

This Gaussian-kernel density estimator leaks some mass below zero for exponential
data. A boundary-aware estimator or transformed scale would address a different
modeling choice; a smooth curve alone does not respect physical support.

## Rank tests: interpret the null carefully

The Wilcoxon rank-sum test is often casually described as a median test. Without
additional assumptions such as a common-shape location-shift model, that description
is incomplete. The test depends on ordering probabilities and the distributions,
not just their medians. Here we use `stats::wilcox.test` directly.

```r
y <- with_seed(112, rexp(140, rate = 0.8))
print(wilcox.test(x, y, exact = FALSE, conf.int = FALSE))
print(c(sample_median_x = median(x), sample_median_y = median(y)))
```

**Exercise:** Why would a simultaneous ECDF band generally be wider than a 95%
confidence interval for F(t) at one prespecified threshold?

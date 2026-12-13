# 13 · Survival analysis and right censoring

**Question:** How do we estimate time-to-event behavior when follow-up ends before
some events occur? Think of component failure times or time until a service incident.

For distinct observed times, Kaplan–Meier estimates
$\hat S(t)=\prod_{t_j\leq t}(1-d_j/n_j)$, where $n_j$ is the risk set immediately
before the event time and $d_j$ is the event count. Censoring removes a subject from
later risk sets without counting an event. Independent, noninformative censoring
is essential for this simple marginal estimator.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
toy <- kaplan_meier(c(1, 2, 2, 3), c(1, 1, 0, 1))
print(toy)
stopifnot(max(abs(toy$survival - c(0.75, 0.5, 0))) < 1e-12)
```

At tied event/censoring times, the implementation counts events before removing
censored subjects. The toy example shows that one censoring at time 2 still belongs
to the risk set for the event at that time.

## Censoring is not an observed failure

```r
par(bg = "white")
d <- with_seed(131, {
  failure <- rexp(250, rate = 0.1)
  censor <- rexp(250, rate = 0.07)
  data.frame(time = pmin(failure, censor), event = as.integer(failure <= censor))
})
km <- kaplan_meier(d$time, d$event)
plot(c(0, km$time), c(1, km$survival), type = "s", col = "#195d73", lwd = 2,
     xlab = "Time", ylab = "Survival probability", ylim = c(0, 1), main = "Censoring changes the risk set")
curve(exp(-0.1 * x), add = TRUE, lty = 2)
naive <- 1 - ecdf(d$time)(sort(d$time))
lines(sort(d$time), naive, type = "s", col = "#d98c35")
legend("topright", c("Kaplan-Meier", "Generating survival", "Censoring counted as event"),
       col = c("#195d73", "black", "#d98c35"), lty = c(1, 2, 1), bty = "n", cex = 0.8)
```

## Greenwood uncertainty and tail limitations

Greenwood's variance estimate is
$\hat S(t)^2\sum_{t_j\leq t}d_j/[n_j(n_j-d_j)]$.
The implementation transforms to log(-log(S)) for pointwise intervals. At S=0 or
S=1 it returns boundary-degenerate intervals by convention; these are not evidence
of certainty about the true survival probability. Inferences in sparse tails are fragile.

```r
par(bg = "white")
print(tail(km, 8))
plot(c(0, km$time), c(1, km$survival), type = "s", col = "#195d73", lwd = 2,
     xlab = "Time", ylab = "Survival probability", ylim = c(0, 1), main = "Pointwise uncertainty")
lines(km$time, km$lower, type = "s", col = "#d98c35", lty = 2)
lines(km$time, km$upper, type = "s", col = "#d98c35", lty = 2)
print(c(censoring_fraction = mean(d$event == 0)))
```

The curve stays flat after the last observed time as a plotting convention; it does
not identify long-term survival beyond the available follow-up. This lab does not
implement delayed entry, competing risks, Cox regression, or informative-censoring corrections.

**Exercise:** If fragile devices are preferentially removed from follow-up before
they fail, what direction of bias might a simple Kaplan–Meier curve have?

# Generated from lessons/13_survival_and_censoring.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
toy <- kaplan_meier(c(1, 2, 2, 3), c(1, 1, 0, 1))
print(toy)
stopifnot(max(abs(toy$survival - c(0.75, 0.5, 0))) < 1e-12)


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


par(bg = "white")
print(tail(km, 8))
plot(c(0, km$time), c(1, km$survival), type = "s", col = "#195d73", lwd = 2,
     xlab = "Time", ylab = "Survival probability", ylim = c(0, 1), main = "Pointwise uncertainty")
lines(km$time, km$lower, type = "s", col = "#d98c35", lty = 2)
lines(km$time, km$upper, type = "s", col = "#d98c35", lty = 2)
print(c(censoring_fraction = mean(d$event == 0)))

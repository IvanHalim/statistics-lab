# Generated from lessons/01_probability_and_sampling.md; edit that source.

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


par(bg = "white")
shape <- 2; scale <- 7
g <- with_seed(12, rgamma(10000, shape = shape, scale = scale))
print(c(empirical_mean = mean(g), theoretical_mean = shape * scale,
        empirical_variance = var(g), theoretical_variance = shape * scale^2))
hist(g, probability = TRUE, breaks = 45, col = "#c9e2e7", border = "white",
     main = "Gamma sample and generating density", xlab = "Value")
curve(dgamma(x, shape = shape, scale = scale), add = TRUE, col = "#195d73", lwd = 2)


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


cauchy_results <- do.call(rbind, lapply(c(10, 100, 1000), function(n) {
  summaries <- with_seed(n + 500, replicate(1000, { z <- rcauchy(n); c(mean = mean(z), median = median(z)) }))
  data.frame(n = n, mean_IQR = IQR(summaries[1, ]), median_IQR = IQR(summaries[2, ]))
}))
print(cauchy_results)

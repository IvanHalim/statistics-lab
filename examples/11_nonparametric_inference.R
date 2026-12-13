# Generated from lessons/11_nonparametric_inference.md; edit that source.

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


par(bg = "white")
base <- density(x)
plot(base, col = "#195d73", lwd = 2, main = "Bandwidth changes the story", xlab = "Value")
lines(density(x, bw = base$bw / 2), col = "#d98c35")
lines(density(x, bw = base$bw * 2), col = "#607c58")
legend("topright", c("Default", "Half bandwidth", "Double bandwidth"),
       lty = 1, col = c("#195d73", "#d98c35", "#607c58"), bty = "n")


y <- with_seed(112, rexp(140, rate = 0.8))
print(wilcox.test(x, y, exact = FALSE, conf.int = FALSE))
print(c(sample_median_x = median(x), sample_median_y = median(y)))

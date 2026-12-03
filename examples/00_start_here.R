# Generated from lessons/00_start_here.md; edit that source.

source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
cat("R:", getRversion() |> as.character(), "\n")
print(mean_interval(c(101, 104, 99, 108, 103)))


normal_coverage <- simulate_coverage(n = 30, reps = 1000, seed = 100)
skewed_coverage <- simulate_coverage(n = 10, reps = 1000, distribution = "exponential", seed = 101)
print(rbind(normal_coverage, skewed_coverage))
stopifnot(normal_coverage$repetitions == 1000)


set.seed(42)
state_before <- .Random.seed
a <- with_seed(5, rnorm(4))
b <- with_seed(5, rnorm(4))
stopifnot(identical(a, b), identical(state_before, .Random.seed))
print(a)

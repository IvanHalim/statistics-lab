# 00 · Start here: what makes this a statistics lab?

This lab studies what conclusions data justify, how uncertainty is measured, and
which assumptions make those conclusions possible. It grows from introductory R
coursework into likelihood theory, resampling, multivariate inference, generalized
linear models, Bayesian hierarchies, missing data, and survival analysis.

**Prerequisites:** basic R vectors/data frames, algebra, elementary probability.
Calculus and matrix algebra help with the advanced derivations; simulations make
the consequences visible even before every derivation is familiar.

Every lesson follows question → model → derivation → implementation → experiment
→ interpretation. Core routines live in `R/`. Notebooks call that same source;
short hand calculations clarify the mathematics without becoming competing implementations.

## Load the lab

Run each notebook from the beginning. This setup works from the repository root or
the notebooks directory. All data are generated or available in standard R; no
API keys or external downloads are needed to execute the lessons.

```r
source(if (file.exists("scripts/load_lab.R")) "scripts/load_lab.R" else "../scripts/load_lab.R")
options(width = 95, digits = 5)
par(bg = "white")
cat("R:", getRversion() |> as.character(), "\n")
print(mean_interval(c(101, 104, 99, 108, 103)))
```

## Separate three kinds of uncertainty

1. **Sampling uncertainty:** another dataset would produce another estimate.
2. **Model uncertainty:** independence, normality, linearity, or the missingness model
   could be wrong. A small standard error does not validate these assumptions.
3. **Monte Carlo uncertainty:** a finite simulation only approximates the procedure's behavior.

The next experiment estimates the coverage of a nominal 95% interval. Its `mcse`
is uncertainty about the simulation's coverage estimate, not the uncertainty of
an individual sample mean. The Wilson limits describe simulation uncertainty too.

```r
normal_coverage <- simulate_coverage(n = 30, reps = 1000, seed = 100)
skewed_coverage <- simulate_coverage(n = 10, reps = 1000, distribution = "exponential", seed = 101)
print(rbind(normal_coverage, skewed_coverage))
stopifnot(normal_coverage$repetitions == 1000)
```

## Reproducibility is part of the model

`with_seed()` fixes the random-number algorithm and restores the caller's stream.
An experiment therefore does not silently change a later experiment. Floating-point
roundoff and library versions can still cause small cross-platform differences.

```r
set.seed(42)
state_before <- .Random.seed
a <- with_seed(5, rnorm(4))
b <- with_seed(5, rnorm(4))
stopifnot(identical(a, b), identical(state_before, .Random.seed))
print(a)
```

## Choose a path

- **Foundations:** 01 → 02 → 03 → 04 → 05.
- **Advanced inference:** 06 → 07 → 08 → 11 → 12 → 13.
- **Practical reliability:** 09 → 10 → 14, after foundations.

Read `docs/METHODS.md` for assumptions and equations, `docs/API.md` for the public
functions, and `VALIDATION_REPORT.md` for what was actually run. Exercise prompts
have discussion answers in `docs/EXERCISE_SOLUTIONS.md`.

**Exercise:** Would 100% simulated coverage establish a good interval procedure?
Consider interval width, replication count, and whether the simulated world resembles
the application.

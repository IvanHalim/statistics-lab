# A dependency-free test runner. Works from the source root and in R CMD check.
if (file.exists("scripts/load_lab.R")) source("scripts/load_lab.R") else library(statslab)
passed <- failed <- 0L
test <- function(name, code) {
  tryCatch({ force(code); passed <<- passed + 1L; cat(sprintf("PASS %s\n", name)) },
           error = function(e) { failed <<- failed + 1L; cat("FAIL", name, ":", conditionMessage(e), "\n") })
}
near <- function(actual, expected, tol = 1e-9) {
  if (!isTRUE(all.equal(unname(actual), unname(expected), tolerance = tol, check.attributes = FALSE)))
    stop("Numerical disagreement: ", paste(actual, collapse = ","), " vs ", paste(expected, collapse = ","))
}
errors <- function(code) {
  caught <- tryCatch({ force(code); FALSE }, error = function(e) TRUE)
  if (!caught) stop("Expected an error")
}
x <- c(2, 3, 5, 7, 11, 13, 17); y <- c(1, 2, 4, 8, 12)
test("t interval matches t.test", near(mean_interval(x)[c("lower", "upper")], t.test(x)$conf.int))
test("known-sigma interval analytic", near(mean_interval(x, sigma = 2)["se"], 2 / sqrt(length(x))))
test("Welch statistic and df match R", {
  z <- welch_test(x, y); r <- t.test(x, y)
  near(z$statistic, r$statistic); near(z$df, r$parameter); near(z$p.value, r$p.value); near(z$conf.int, r$conf.int)
})
test("Welch nonzero null", near(welch_test(x, y, null = 2)$p.value, t.test(x, y, mu = 2)$p.value))
test("Welch permits one constant sample", near(welch_test(rep(3, 5), y)$p.value, t.test(rep(3, 5), y)$p.value))
test("Wilson interval matches uncorrected score test", near(wilson_interval(7, 20), prop.test(7, 20, correct = FALSE)$conf.int))
test("Wilson boundary counts", { near(wilson_interval(0, 10)[1], 0); near(wilson_interval(10, 10)[2], 1) })
test("variance pivot inversion", {
  ci <- variance_interval(x); df <- length(x) - 1
  near(pchisq(df * var(x) / ci, df), c(0.975, 0.025))
})
test("ANOVA equals aov", {
  d <- datasets::PlantGrowth; f <- anova_oneway(d$weight, d$group)
  ref <- summary(aov(weight ~ group, d))[[1]]
  near(f$statistic, ref[1, "F value"]); near(f$p.value, ref[1, "Pr(>F)"])
})
test("normal likelihood stationary point", {
  fit <- normal_mle(x); near(fit$mean, mean(x)); near(fit$variance, var(x) * (length(x) - 1) / length(x))
  opt <- optim(c(0, 0), function(b) -sum(dnorm(x, b[1], exp(b[2]), log = TRUE)), method = "BFGS")
  near(c(fit$mean, sqrt(fit$variance)), c(opt$par[1], exp(opt$par[2])), 1e-4)
})
test("exponential exact pivot", {
  f <- exponential_mle(x); near(f$rate, length(x) / sum(x))
  near(pchisq(2 * sum(x) * f$exact_interval, 2 * length(x)), c(0.025, 0.975))
})
test("likelihood-ratio endpoints hit cutoff", {
  ci <- exponential_lr_interval(x); n <- length(x); f <- exponential_mle(x)
  near(2 * (f$loglik - (n * log(ci) - ci * sum(x))), rep(qchisq(0.95, 1), 2), 1e-7)
})
test("delta method analytic linear map", {
  c <- matrix(c(2, 0.5, 0.5, 3), 2); g <- c(1, -2)
  near(delta_method(c(1, 2), c, g, -3)["se"], sqrt(12))
})
test("seeded routines restore random stream", {
  set.seed(99); before <- .Random.seed
  with_seed(123, rnorm(100)); stopifnot(identical(before, .Random.seed))
  try(with_seed(88, stop("intentional")), silent = TRUE); stopifnot(identical(before, .Random.seed))
})
test("with_seed restores seed absence", {
  old <- .Random.seed; rm(".Random.seed", envir = .GlobalEnv)
  with_seed(1, rnorm(1)); stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  assign(".Random.seed", old, envir = .GlobalEnv)
})
test("bootstrap reproducible and basic interval identity", {
  a <- bootstrap_ci(x, B = 999); b <- bootstrap_ci(x, B = 999, method = "basic")
  near(a$draws, b$draws); near(b$conf.int, 2 * mean(x) - rev(a$conf.int))
})
test("bootstrap mean SE approaches analytic empirical SE", {
  a <- bootstrap_ci(x, B = 10000, seed = 2)
  near(a$se, sd(x) * sqrt((length(x) - 1) / length(x)^2), 0.025)
})
test("BCa finite ordered interval", {
  a <- bootstrap_ci(x, B = 999, method = "bca"); stopifnot(all(is.finite(a$conf.int)), diff(a$conf.int) > 0)
})
test("exact permutation known enumeration", {
  f <- permutation_test(c(1, 2), c(3, 4)); near(f$p.value, 1 / 3); stopifnot(f$permutations == 6)
  near(permutation_test(c(1, 2), c(3, 4), alternative = "less")$p.value, 1 / 6)
})
test("permutation ties count as extreme", near(permutation_test(c(1, 1), c(1, 1))$p.value, 1))
test("permutation inference is invariant to small units", near(permutation_test(c(1, 2) * 1e-14, c(3, 4) * 1e-14)$p.value, 1 / 3))
test("Monte Carlo permutation cannot report zero", {
  f <- permutation_test(1:12, 101:112, exact = FALSE, B = 99)
  stopifnot(f$p.value >= 1 / 100)
})
d <- with_seed(50, { z <- rnorm(120); data.frame(z = z, w = rnorm(120), y = 2 + 3 * z + rnorm(120)) })
X <- model.matrix(~ z + w, d); ref <- lm(y ~ z + w, d); fit <- ols_fit(X, d$y)
test("QR OLS coefficients match lm", near(fit$coefficients, coef(ref)))
test("OLS classical covariance matches vcov", near(fit$vcov, vcov(ref)))
test("OLS leverage matches hatvalues", near(fit$leverage, hatvalues(ref)))
test("OLS coefficient inference matches summary.lm", near(ols_table(fit)$p.value, coef(summary(ref))[, 4]))
test("OLS confidence predictions match predict.lm", {
  a <- ols_predict(fit, X[1:4, , drop = FALSE]); b <- predict(ref, d[1:4, ], interval = "confidence")
  near(as.matrix(a), b)
})
test("OLS prediction intervals match predict.lm", near(as.matrix(ols_predict(fit, X[1:4, ], "prediction")), predict(ref, d[1:4, ], interval = "prediction")))
test("HC3 agrees with independent sum of outer products", {
  f <- ols_fit(X, d$y, "HC3"); A <- solve(crossprod(X)); meat <- matrix(0, 3, 3)
  for (i in seq_len(nrow(X))) meat <- meat + tcrossprod(X[i, ]) * (resid(ref)[i] / (1 - hatvalues(ref)[i]))^2
  near(f$vcov, A %*% meat %*% A)
})
binary <- with_seed(55, rbinom(nrow(X), 1, plogis(drop(X %*% c(-0.5, 0.7, -0.2)))))
test("logistic IRLS matches glm coefficients and information", {
  f <- logistic_irls(X, binary); r <- glm(binary ~ d$z + d$w, family = binomial())
  near(f$coefficients, coef(r), 1e-6); near(f$vcov, vcov(r), 1e-5)
  near(f$loglik, as.numeric(logLik(r)), 1e-8)
})
test("logistic separation fails explicitly", errors(logistic_irls(cbind(1, seq(-3, 3, length.out = 20)), rep(c(0, 1), each = 10))))
test("beta conjugate update and variance", {
  f <- beta_binomial(7, 10, 2, 3); near(c(f$alpha, f$beta, f$mean), c(9, 6, 0.6)); near(f$variance, 9 * 6 / (15^2 * 16))
})
test("zero-data beta posterior is prior", near(beta_binomial(0, 0, 2, 3)$mean, 0.4))
test("beta-binomial predictive sums to one and correct mean", {
  f <- beta_binomial_predictive(20, 2, 3); near(sum(f$probability), 1); near(sum(f$successes * f$probability), 8)
})
test("beta-binomial predictive with no future trials", near(beta_binomial_predictive(0, 2, 3)$probability, 1))
test("normal conjugate update by precisions", {
  f <- normal_normal(c(1, 3), c(2, 1), prior_mean = 0, prior_sd = 2)
  near(f$mean, 3.25 / 1.5); near(f$sd^2, 1 / 1.5)
})
test("NIG known posterior and predictive scales", {
  f <- normal_inverse_gamma(c(1, 2, 3), 0, 1, 2, 1)
  near(c(f$mean, f$kappa, f$alpha, f$beta), c(1.5, 4, 3.5, 3.5))
  stopifnot(diff(f$predictive_interval) > diff(f$mean_interval))
})
test("hierarchical posterior has positive variance and shrinkage", {
  f <- hierarchical_normal(c(-6, 0, 6), rep(5, 3), draws = 3000, burn = 500, seed = 7)
  stopifnot(all(f[, "tau2"] > 0), abs(mean(f[, "theta1"])) < 6, abs(mean(f[, "theta3"])) < 6)
})
test("Gibbs conditional expectation identity", {
  yj <- c(-1, 1, 3); sj <- rep(2, 3)
  f <- hierarchical_normal(yj, sj, draws = 12000, burn = 1000, seed = 12)
  v <- 1 / (1 / sj[1]^2 + 1 / f[, "tau2"])
  conditional <- v * (yj[1] / sj[1]^2 + f[, "mu"] / f[, "tau2"])
  # Broad tolerance accounts for autocorrelation; this is a moment smoke check.
  stopifnot(abs(mean(f[, "theta1"]) - mean(conditional)) < 0.12)
})
test("Gibbs posterior means agree with independent one-dimensional quadrature", {
  yy <- c(-1, 1, 3); ss <- c(1, 2, 1.5); mu0 <- 0; prior_sd <- 3
  # Integrate out mu analytically, integrate log(tau2) numerically.
  components <- function(z) {
    tau2 <- exp(z); D <- ss^2 + tau2
    V <- 1 / (1 / prior_sd^2 + sum(1 / D)); M <- V * sum(yy / D)
    logdet <- sum(log(D)) + log1p(prior_sd^2 * sum(1 / D))
    quad <- sum(yy^2 / D) - sum(yy / D)^2 * V
    logweight <- -0.5 * (logdet + quad) - 3 * z - 1 / tau2 + z
    c(weight = exp(logweight), mu = M, theta1 = (yy[1] / ss[1]^2 + M / tau2) / (1 / ss[1]^2 + 1 / tau2))
  }
  norm <- integrate(Vectorize(function(z) components(z)["weight"]), -14, 14, rel.tol = 1e-8)$value
  targets <- vapply(c("mu", "theta1"), function(nm)
    integrate(Vectorize(function(z) { a <- components(z); a["weight"] * a[nm] }), -14, 14, rel.tol = 1e-8)$value / norm, numeric(1))
  chain <- hierarchical_normal(yy, ss, draws = 20000, burn = 2000, seed = 919, mu_sd = prior_sd)
  stopifnot(max(abs(colMeans(chain[, c("mu", "theta1")]) - targets)) < 0.08)
})
test("split R-hat detects displaced chains", {
  a <- with_seed(91, lapply(1:4, function(i) matrix(rnorm(4000), ncol = 2)))
  stopifnot(all(split_rhat(a) < 1.02)); a[[1]] <- a[[1]] + 5
  stopifnot(all(split_rhat(a) > 1.2))
})
for (method in c("holm", "BH", "BY", "bonferroni")) local({
  method <- method
  test(paste("multiplicity", method, "matches p.adjust including ties"), {
    p <- c(a = 0, b = 0.03, c = 0.03, d = 0.8, e = 1, f = 0.001)
    near(adjust_pvalues(p, method), p.adjust(p, method)); stopifnot(identical(names(adjust_pvalues(p, method)), names(p)))
  })
})
test("noncentral t power matches power.t.test strict two-sided", near(power_two_sample(40, 0.5), power.t.test(n = 40, delta = 0.5, sd = 1, strict = TRUE)$power))
test("zero effect yields alpha", near(power_two_sample(20, 0), 0.05))
test("sample size is minimal integer attaining power", {
  n <- sample_size_two_sample(0.5); stopifnot(power_two_sample(n, 0.5) >= 0.8, power_two_sample(n - 1, 0.5) < 0.8)
})
test("peeking is pathwise at least as liberal as final look", {
  f <- simulate_peeking(reps = 200); stopifnot(f$estimate[2] >= f$estimate[1], f$estimate[3] <= f$estimate[2])
})
test("Huber symmetric location and translation", {
  xh <- c(-3, -2, -1, 0, 1, 2, 3); near(huber_location(xh)$estimate, 0)
  near(huber_location(xh + 8)$estimate, 8)
})
test("Huber limits outlier impact", {
  xh <- c(-3:3, 1000); stopifnot(abs(huber_location(xh)$estimate) < 2, mean(xh) > 100)
})
test("Rubin pooling hand calculation", {
  p <- rubin_pool(c(1, 2, 3), rep(4, 3)); near(p$within, 4); near(p$between, 1); near(p$total, 4 + 4 / 3)
})
test("Rubin finite-data df and zero between variance", {
  p <- rubin_pool(rep(2, 5), rep(4, 5), df_complete = 20); stopifnot(is.finite(p$df), p$df < 20); near(p$se, 2)
})
test("proper imputation produces variation and positive uncertainty", {
  yy <- d$y; yy[1:40] <- NA; out <- impute_normal_mean(X, yy, m = 30, seed = 5)
  stopifnot(out$pooled$between > 0, out$pooled$total > out$pooled$within)
  near(out$missing_fraction, 1 / 3)
})
test("DKW endpoints and monotonicity", {
  f <- ecdf_band(c(1, 1, 3, 4)); near(f$ecdf, c(0.5, 0.75, 1))
  stopifnot(all(f$lower >= 0), all(f$upper <= 1), all(diff(f$lower) >= 0))
})
test("univariate Hotelling equals squared t-test", {
  f <- hotelling_test(matrix(x, ncol = 1), 0); near(f$statistic, unname(t.test(x)$statistic)^2); near(f$p.value, t.test(x)$p.value)
})
test("Hotelling invariant to invertible linear transform", {
  Z <- as.matrix(d[, c("z", "w")]); A <- matrix(c(2, 1, -1, 3), 2)
  near(hotelling_test(Z)$statistic, hotelling_test(Z %*% A)$statistic)
})
test("Kaplan-Meier tied events and censoring hand calculation", {
  f <- kaplan_meier(c(1, 2, 2, 3), c(1, 1, 0, 1)); near(f$survival, c(0.75, 0.5, 0))
  near(f$at_risk, c(4, 3, 1)); near(f$se[2], 0.25)
})
test("Kaplan-Meier all-censored curve", near(kaplan_meier(1:5, rep(0, 5))$survival, rep(1, 5)))
test("Kaplan-Meier no censoring equals empirical survival", {
  f <- kaplan_meier(c(1, 2, 2, 4), rep(1, 4)); near(f$survival, c(0.75, 0.25, 0))
})
test("normal t-interval coverage calibrated to Monte Carlo error", {
  f <- simulate_coverage(reps = 3000, seed = 122)
  stopifnot(abs(f$estimate - 0.95) < 4 * sqrt(0.95 * 0.05 / 3000))
})
test("MC Wilson intervals valid at zero events", {
  f <- mc_summary(rep(0, 100)); stopifnot(f$lower == 0, f$upper > 0)
})
test("synthetic data generation reproducible", stopifnot(identical(simulate_latency(), simulate_latency())))
test("stopping rules retain paired paths and the correct interval at a single look", {
  path <- simulate_peeking(looks = 25, reps = 10, seed = 301, effect = 0.4, return_trials = TRUE)
  first <- with_seed(301, t.test(rnorm(25, 0.4), rnorm(25)))
  near(path$estimate[1], diff(first$estimate) * -1)
  near(c(path$lower[1], path$upper[1]), first$conf.int)
  stopifnot(all(path$n_per_arm == 25), all(path$reject == (path$lower > 0 | path$upper < 0)))
  a <- path[path$method == "fixed", ]; b <- path[path$method == "bonferroni_looks", ]
  near(a$upper, b$upper)
})
test("early stopping and critical values reproduce the published aggregate", {
  d <- simulate_peeking(reps = 30, return_trials = TRUE)
  ref <- simulate_peeking(reps = 30)
  near(ref$estimate, vapply(ref$method, function(m) mean(d$reject[d$method == m]), numeric(1)))
  stopifnot(all(d$reject == (d$lower > 0 | d$upper < 0)),
            all(d$n_per_arm[d$method == "fixed"] == 200))
})
# Input failures are part of the public contract.
test("reject missing and infinite inference data", { errors(mean_interval(c(1, NA))); errors(welch_test(c(1, Inf), y)) })
test("reject zero-variance t and variance intervals", { errors(mean_interval(rep(3, 5))); errors(variance_interval(rep(3, 5))) })
test("reject invalid counts and levels", { errors(wilson_interval(11, 10)); errors(wilson_interval(1.2, 10)); errors(mean_interval(x, level = 1)) })
test("reject degenerate likelihoods", { errors(normal_mle(rep(1, 3))); errors(exponential_mle(c(0, 0))); errors(exponential_mle(c(-1, 2))) })
test("reject invalid delta covariance", errors(delta_method(c(1, 2), diag(c(1, -1)), c(1, 1), 3)))
test("reject invalid bootstrap statistics", { errors(bootstrap_ci(x, statistic = range)); errors(bootstrap_ci(rep(2, 5), method = "bca")) })
test("cap exact permutation enumeration", errors(permutation_test(1:15, 16:30, exact = TRUE)))
test("reject rank-deficient designs", errors(ols_fit(cbind(1, 1, 1:10), 1:10)))
test("reject HC3 prediction intervals", errors(ols_predict(ols_fit(X, d$y, "HC3"), X, "prediction")))
test("reject invalid logistic outcomes", errors(logistic_irls(X, d$y)))
test("reject invalid Bayesian priors", { errors(beta_binomial(1, 2, alpha = 0)); errors(hierarchical_normal(1:3, c(1, 0, 1))) })
test("reject invalid p-values and designs", { errors(adjust_pvalues(c(-1, 0.2))); errors(sample_size_two_sample(0)); errors(simulate_peeking(c(20, 10))) })
test("reject zero MAD and invalid missing data", { errors(huber_location(rep(1, 5))); errors(impute_normal_mean(X, d$y)) })
test("reject singular multivariate covariance", errors(hotelling_test(cbind(1:5, 1:5))))
test("reject invalid survival outcomes", { errors(kaplan_meier(c(-1, 2), c(0, 1))); errors(kaplan_meier(1:2, c(1, 2))) })
# Integer numerators let us classify assignments independently of the
# production floating-point statistic. Enumerate Boolean masks instead of combn.
perm_oracle <- function(x, y, alt) {
  z <- c(x, y); n <- length(z); nx <- length(x); ny <- length(y)
  masks <- lapply(0:(2^n - 1), function(k) as.logical(intToBits(k)[seq_len(n)]))
  masks <- Filter(function(mask) sum(mask) == nx, masks)
  numerator <- function(mask) ny * sum(z[mask]) - nx * sum(z[!mask])
  nums <- vapply(masks, numerator, numeric(1))
  obs <- ny * sum(x) - nx * sum(y)
  extreme <- switch(alt, two.sided = abs(nums) >= abs(obs), less = nums <= obs,
                    greater = nums >= obs)
  list(p = mean(extreme), draws = sort(nums / (nx * ny)), estimate = obs / (nx * ny))
}
test("regression: common offset preserves the reported exact inference", {
  for (shift in c(0, -1e15, 1e15)) {
    f <- permutation_test(0:2 + shift, 10:12 + shift)
    near(f$p.value, 2/20); near(f$estimate, -10)
  }
})
test("exact ties, unequal arms, units and all tails agree with integer masks", {
  for (groups in list(list(c(0, 0, 1), c(1, 2)), list(c(-2, 1), c(0, 0, 4, 5)),
                      list(c(0, 1), c(0, 0, 1)), list(c(4, 4), c(4, 4, 4)))) {
    for (alt in c("two.sided", "less", "greater")) {
      ref <- perm_oracle(groups[[1]], groups[[2]], alt)
      for (units in c(1e-110, 1, 1024, 1e100)) {
        shift <- if (units == 1 || units == 1024) 1e15 else 0
        f <- permutation_test(groups[[1]] * units + shift, groups[[2]] * units + shift,
                              alternative = alt)
        near(f$p.value, ref$p); near(sort(as.numeric(f$draws)) / units, ref$draws)
        near(f$estimate / units, ref$estimate)
      }
    }
  }
})
test("centered tolerance distinguishes nearby unequal permutation statistics", {
  v <- c(0, 1e-9, 1, 2, 4)
  for (alt in c("two.sided", "greater", "less")) {
    f <- permutation_test(v[1:2], v[3:5], alternative = alt)
    ref <- perm_oracle(round(v[1:2] * 1e9), round(v[3:5] * 1e9), alt)
    near(f$p.value, ref$p)
  }
})
test("Monte Carlo tails reproduce independent sampled integer assignments and plus-one", {
  z <- c(0, 1, 1, 4, 7, 10, 10); nx <- 3; ny <- 4; B <- 499
  nums <- with_seed(707, replicate(B, {
    sel <- sample.int(length(z), nx)
    ny * sum(z[sel]) - nx * sum(z[-sel])
  }))
  obs <- ny * sum(z[1:nx]) - nx * sum(z[-(1:nx)])
  set.seed(608); saved <- .Random.seed
  for (alt in c("two.sided", "less", "greater")) {
    b <- sum(switch(alt, two.sided = abs(nums) >= abs(obs), less = nums <= obs, greater = nums >= obs))
    for (shift in c(0, 1e15)) {
      f <- permutation_test(z[1:nx] + shift, z[-(1:nx)] + shift, B, alt, exact = FALSE, seed = 707)
      near(f$draws, nums / (nx * ny)); near(f$p.value, (b + 1) / (B + 1))
      stopifnot(!f$exact, f$permutations == B, identical(saved, .Random.seed))
    }
  }
})
test("permutation modes preserve RNG kind and missing caller seed", {
  original_kind <- RNGkind()
  original_seed <- .Random.seed
  tryCatch({
    RNGkind("L'Ecuyer-CMRG")
    rm(".Random.seed", envir = .GlobalEnv)
    permutation_test(1:3, 4:6, exact = TRUE)
    permutation_test(1:3, 4:6, B = 19, exact = FALSE, seed = 23)
    stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    stopifnot(RNGkind()[1] == "L'Ecuyer-CMRG")
  }, finally = {
    do.call(RNGkind, as.list(original_kind))
    assign(".Random.seed", original_seed, envir = .GlobalEnv)
  })
})
test("permutation comparisons survive extreme units and a constant pool", {
  tiny <- .Machine$double.xmin
  near(permutation_test(c(1, 2) * tiny, c(3, 4) * tiny)$p.value, 1/3)
  near(permutation_test(c(-1.7e308, -1.6e308), c(1.6e308, 1.7e308))$p.value, 1/3)
  near(permutation_test(rep(1e308, 2), rep(1e308, 3))$p.value, 1)
})
test("BCa mean acceleration and tie-adjusted levels have independent formulas", {
  x <- c(1, 1, 2, 5, 10)
  fit <- bootstrap_ci(x, B = 1999, method = "bca", seed = 9)
  u <- x - mean(x); a <- sum(u^3) / (6 * sum(u^2)^1.5)
  z0 <- qnorm(mean(fit$draws < mean(x)) + mean(fit$draws == mean(x))/2)
  z <- qnorm(c(0.025, 0.975))
  p <- pnorm(z0 + (z0 + z)/(1 - a * (z0 + z)))
  near(fit$acceleration, a); near(fit$z0, z0); near(fit$probs, p)
  near(fit$conf.int, quantile(fit$draws, p))
  near(bootstrap_ci(x*1e-110, B = 199, method = "bca")$acceleration, a)
})
test("batch-means MCSE matches a hand calculation and retains remainder in mean", {
  a <- matrix(c(0, 2, 1, 3, 4, 2, 6, 4, 9), ncol = 1)
  b <- a + 1
  f <- mcmc_mean_diagnostics(list(a, b), batch_size = 2)
  near(f$mcse_mean^2, 2 * var(c(1, 2, 3, 5)) / 18)
  near(f$mean, mean(c(a, b))); near(f$ess_mean * f$mcse_mean^2, var(c(a, b)))
  stopifnot(f$batches_per_chain == 4, f$draws == 18)
})
test("IID batch-means ESS and MCSE agree with independent-draw theory", {
  chains <- with_seed(292, lapply(1:4, function(i) matrix(rnorm(16384), ncol = 1)))
  f <- mcmc_mean_diagnostics(chains)
  stopifnot(abs(f$mcse_mean * sqrt(f$draws) - 1) < 0.12,
            abs(f$ess_mean / f$draws - 1) < 0.24)
})
test("AR(1) mean ESS tracks the known long-run variance for both signs", {
  for (phi in c(0.8, -0.5)) {
    chains <- with_seed(294, lapply(1:4, function(i)
      matrix(arima.sim(list(ar = phi), n = 16384, sd = sqrt(1 - phi^2)), ncol = 1)))
    f <- mcmc_mean_diagnostics(chains)
    truth <- (1 + phi) / (1 - phi)
    stopifnot(abs(f$mcse_mean / sqrt(truth / f$draws) - 1) < 0.15,
              abs(f$ess_mean / (f$draws / truth) - 1) < 0.28)
  }
})
test("MCMC diagnostics reject uninformative batches and inconsistent chain coordinates", {
  a <- matrix(1:40, 20, dimnames = list(NULL, c("mu", "tau2")))
  errors(mcmc_mean_diagnostics(list(a, a[, 2:1])))
  errors(mcmc_mean_diagnostics(list(a, a), batch_size = 6))
  errors(mcmc_mean_diagnostics(list(a * 0, a * 0)))
  errors(split_rhat(list(a, a[-1, ])))
})
test("proper imputations match analytic conditional mean and predictive variance", {
  z <- seq(-1, 1, length.out = 30)
  y <- with_seed(110, 5 + 2*z + rnorm(30))
  y[seq(2, 30, by = 3)] <- NA_real_
  A <- cbind(1, z); obs <- !is.na(y); fit <- lm(y ~ z, subset = obs)
  c_m <- colSums(A[!obs, , drop = FALSE]); H <- summary(fit)$cov.unscaled
  target <- (sum(y[obs]) + sum(c_m * coef(fit))) / length(y)
  v <- deviance(fit)/(df.residual(fit)-2) *
    (sum(!obs) + drop(crossprod(c_m, H %*% c_m))) / length(y)^2
  out <- impute_normal_mean(A, y, m = 4000, seed = 111)
  stopifnot(abs(mean(out$estimates) - target) < 5*sqrt(v/4000))
  near(var(out$estimates), v, 0.10)
})
test("crossover has randomized order, two periods and one cold run per revision", {
  d <- simulate_repeated_latency(40, 5, seed = 711)
  stopifnot(identical(d, simulate_repeated_latency(40, 5, seed = 711)),
            nrow(d) == 40 * 2 * 6, all(table(d$device, d$revision) == 6),
            all(table(d$device[d$run == 0]) == 2),
            length(unique(d$revision[d$period == 1])) == 2)
  stopifnot(all(tapply(d$revision, list(d$device, d$period), function(x) length(unique(x))) == 1))
})
test("warm-only analysis agrees with paired t and explicit resampling of whole devices", {
  d <- simulate_repeated_latency(6, 3, seed = 55)
  w <- subset(d, run > 0); blocks <- split(w, w$device)
  calc <- function(rows) {
    a <- rows$latency_ms[rows$revision == 1]; b <- rows$latency_ms[rows$revision == 0]
    c(mean = mean(a) - mean(b), p95 = unname(quantile(a, .95, type = 1) - quantile(b, .95, type = 1)))
  }
  draws <- with_seed(14, replicate(199, {
    chosen <- sample.int(6, 6, replace = TRUE)
    calc(do.call(rbind, blocks[chosen]))
  }))
  fit <- paired_latency(d, B = 199, seed = 14)
  ends <- t(apply(draws, 1, quantile, c(.025, .975)))
  cb <- fit[fit$method == "device_boot", ]
  near(cb$estimate, calc(w)); near(as.matrix(cb[c("lower", "upper")]), ends)
  paired <- t.test(vapply(blocks, function(z) calc(z)["mean"], numeric(1)))
  near(c(fit$lower[1], fit$upper[1]), paired$conf.int)
  d$latency_ms[d$run == 0] <- 1e8; near(paired_latency(d, 199, seed = 14)$upper, fit$upper)
})
test("repeated study truth agrees with a large independent sample of device clusters", {
  d <- subset(simulate_repeated_latency(40000, 1, 641), run == 1)
  by_arm <- split(d$latency_ms, d$revision)
  contrast <- function(fun) fun(by_arm[[2]]) - fun(by_arm[[1]])
  truth <- repeated_latency_truth()
  stopifnot(abs(contrast(mean) - truth["mean"]) < 6,
            abs(contrast(function(x) unname(quantile(x, .95))) - truth["p95"]) < 13,
            truth["mean"] < -50, truth["p95"] > 0)
})
test("paired latency validates whole devices, balance, number and measurement units", {
  d <- simulate_repeated_latency(4, 3)
  errors(paired_latency(d[-2, ])); errors(paired_latency(rbind(d, d[2, ])))
  errors(paired_latency(subset(d, device == 1)))
  d$latency_ms[1] <- -1; errors(paired_latency(d))
})
cat(sprintf("\nRESULT: %d passed, %d failed\n", passed, failed))
if (failed > 0L) stop("Test suite failed", call. = FALSE)

huber_location <- function(x, k = 1.345, tol = 1e-8, max_iter = 200) {
  .numeric_vector(x, min_n = 3); .scalar(k, "k", 0, Inf, TRUE)
  .scalar(tol, "tol", 0, 1, TRUE); .count(max_iter, "max_iter")
  mu <- stats::median(x); scale <- stats::mad(x)
  if (scale <= 0) stop("MAD is zero; Huber location with fixed MAD scale is undefined")
  for (i in seq_len(max_iter)) {
    u <- (x - mu) / scale; w <- pmin(1, k / pmax(abs(u), .Machine$double.eps))
    next_mu <- sum(w * x) / sum(w)
    if (abs(next_mu - mu) < tol * (1 + abs(mu)))
      return(list(estimate = next_mu, scale = scale, iterations = i))
    mu <- next_mu
  }
  stop("Huber iteration did not converge")
}

rubin_pool <- function(estimates, variances, level = 0.95, df_complete = Inf) {
  .numeric_vector(estimates, "estimates", 2); .numeric_vector(variances, "variances", 2); .level(level)
  if (length(estimates) != length(variances) || any(variances <= 0)) stop("Positive within-imputation variances must match estimates")
  if (length(df_complete) != 1L || is.na(df_complete) || df_complete <= 0) stop("Invalid complete-data degrees of freedom")
  m <- length(estimates); W <- mean(variances); B <- stats::var(estimates)
  T <- W + (1 + 1 / m) * B; lambda <- (1 + 1 / m) * B / T
  old_df <- if (lambda == 0) Inf else (m - 1) / lambda^2
  df <- old_df
  if (is.finite(df_complete)) {
    observed_df <- (df_complete + 1) / (df_complete + 3) * df_complete * (1 - lambda)
    df <- 1 / (1 / old_df + 1 / observed_df)
  }
  q <- stats::qt((1 + level) / 2, df); estimate <- mean(estimates)
  list(estimate = estimate, within = W, between = B, total = T, se = sqrt(T),
       df = df, lambda = lambda, conf.int = c(estimate - q * sqrt(T), estimate + q * sqrt(T)))
}

# Proper normal-regression posterior predictive imputation with flat beta,
# p(sigma2) proportional to 1/sigma2; requires an identifiable observed-data model.
impute_normal_mean <- function(X, y, m = 30, seed = 1, level = 0.95) {
  .design(X); .count(m, "m", 2); .level(level)
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != nrow(X) || any(is.infinite(y))) stop("Invalid y")
  observed <- !is.na(y)
  if (all(observed) || !any(observed)) stop("y must contain both observed and missing values")
  fit <- ols_fit(X[observed, , drop = FALSE], y[observed])
  if (fit$sigma2 <= 0) stop("Observed regression needs positive residual variance")
  bread <- fit$vcov / fit$sigma2; root <- chol(bread)
  estimates <- variances <- numeric(m)
  with_seed(seed, {
    for (i in seq_len(m)) {
      sigma2 <- fit$df * fit$sigma2 / stats::rchisq(1, fit$df)
      beta <- fit$coefficients + sqrt(sigma2) * drop(t(root) %*% stats::rnorm(ncol(X)))
      complete <- y
      complete[!observed] <- stats::rnorm(sum(!observed), drop(X[!observed, , drop = FALSE] %*% beta), sqrt(sigma2))
      estimates[i] <- mean(complete); variances[i] <- stats::var(complete) / length(complete)
    }
    list(pooled = rubin_pool(estimates, variances, level, length(y) - 1),
         estimates = estimates, variances = variances, missing_fraction = mean(!observed))
  })
}

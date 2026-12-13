beta_binomial <- function(k, n, alpha = 1, beta = 1, level = 0.95) {
  .count(n, "n", 0); .count(k, "k", 0); .level(level)
  .scalar(alpha, "alpha", 0, Inf, TRUE); .scalar(beta, "beta", 0, Inf, TRUE)
  if (k > n) stop("k must be <= n")
  a <- alpha + k; b <- beta + n - k; tail <- (1 - level) / 2
  list(alpha = a, beta = b, mean = a / (a + b), variance = a * b / ((a + b)^2 * (a + b + 1)),
       credible_interval = stats::qbeta(c(tail, 1 - tail), a, b))
}

beta_binomial_predictive <- function(m, alpha, beta) {
  .count(m, "m", 0); .scalar(alpha, "alpha", 0, Inf, TRUE); .scalar(beta, "beta", 0, Inf, TRUE)
  k <- 0:m
  p <- exp(lchoose(m, k) + lbeta(alpha + k, beta + m - k) - lbeta(alpha, beta))
  data.frame(successes = k, probability = p)
}

normal_normal <- function(y, se, prior_mean = 0, prior_sd = 10, level = 0.95) {
  .numeric_vector(y, "y"); .numeric_vector(se, "se")
  .scalar(prior_mean, "prior_mean"); .scalar(prior_sd, "prior_sd", 0, Inf, TRUE); .level(level)
  if (length(se) == 1L) se <- rep(se, length(y))
  if (length(se) != length(y) || any(se <= 0)) stop("se must be positive and match y")
  v <- 1 / (1 / prior_sd^2 + sum(1 / se^2))
  m <- v * (prior_mean / prior_sd^2 + sum(y / se^2)); q <- stats::qnorm((1 + level) / 2)
  list(mean = m, sd = sqrt(v), credible_interval = c(m - q * sqrt(v), m + q * sqrt(v)))
}

# mu | sigma2 ~ N(m0, sigma2/kappa0); sigma2 ~ InvGamma(alpha0, beta0).
normal_inverse_gamma <- function(x, m0 = 0, kappa0 = 0.01, alpha0 = 2, beta0 = 1, level = 0.95) {
  .numeric_vector(x, min_n = 2L); .scalar(m0, "m0"); .level(level)
  for (nm in c("kappa0", "alpha0", "beta0")) .scalar(get(nm), nm, 0, Inf, TRUE)
  n <- length(x); k <- kappa0 + n; m <- (kappa0 * m0 + n * mean(x)) / k
  a <- alpha0 + n / 2
  b <- beta0 + sum((x - mean(x))^2) / 2 + kappa0 * n * (mean(x) - m0)^2 / (2 * k)
  q <- stats::qt(c((1 - level) / 2, (1 + level) / 2), 2 * a)
  list(mean = m, kappa = k, alpha = a, beta = b, df = 2 * a,
       mean_interval = m + q * sqrt(b / (a * k)),
       predictive_interval = m + q * sqrt(b * (k + 1) / (a * k)))
}

# Normal-normal hierarchy with KNOWN observation standard errors.
# y_j|theta_j ~ N(theta_j,se_j^2); theta_j|mu,tau2 ~ N(mu,tau2)
# mu ~ N(mu0,mu_sd^2); tau2 ~ InvGamma(a0,b0). Priors are proper.
hierarchical_normal <- function(y, se, draws = 2000, burn = 1000, seed = 1,
                                mu0 = 0, mu_sd = 10, a0 = 2, b0 = 1) {
  .numeric_vector(y, "y", 2L); .numeric_vector(se, "se", 2L)
  if (length(y) != length(se) || any(se <= 0)) stop("se must be positive and match y")
  .count(draws, "draws", 2); .count(burn, "burn", 0); .scalar(mu0, "mu0")
  for (nm in c("mu_sd", "a0", "b0")) .scalar(get(nm), nm, 0, Inf, TRUE)
  with_seed(seed, {
    J <- length(y); theta <- y; mu <- stats::rnorm(1, mu0, mu_sd)
    tau2 <- 1 / stats::rgamma(1, shape = a0, rate = b0)
    out <- matrix(NA_real_, draws, J + 2L)
    colnames(out) <- c("mu", "tau2", paste0("theta", seq_len(J)))
    for (i in seq_len(draws + burn)) {
      v <- 1 / (1 / se^2 + 1 / tau2)
      theta <- stats::rnorm(J, v * (y / se^2 + mu / tau2), sqrt(v))
      vm <- 1 / (J / tau2 + 1 / mu_sd^2)
      mu <- stats::rnorm(1, vm * (sum(theta) / tau2 + mu0 / mu_sd^2), sqrt(vm))
      tau2 <- 1 / stats::rgamma(1, a0 + J / 2, rate = b0 + sum((theta - mu)^2) / 2)
      if (i > burn) out[i - burn, ] <- c(mu, tau2, theta)
    }
    out
  })
}

.check_chains <- function(chains) {
  if (!is.list(chains) || length(chains) < 2L) stop("Provide at least two chains")
  first <- chains[[1L]]
  valid <- function(x) is.matrix(x) && is.numeric(x) && ncol(x) >= 1L &&
    nrow(x) >= 8L && identical(dim(x), dim(first)) &&
    identical(colnames(x), colnames(first)) && all(is.finite(x))
  if (!all(vapply(chains, valid, logical(1))))
    stop("Chains must be finite, equal-sized matrices with matching columns and >=8 draws")
}

# Classical split R-hat, educational diagnostic (not rank-normalized modern R-hat).
split_rhat <- function(chains) {
  .check_chains(chains)
  half <- floor(nrow(chains[[1]]) / 2)
  halves <- unlist(lapply(chains, function(x) list(x[seq_len(half), , drop = FALSE],
    x[(nrow(x) - half + 1):nrow(x), , drop = FALSE])), recursive = FALSE)
  W <- Reduce(`+`, lapply(halves, function(x) apply(x, 2, stats::var))) / length(halves)
  means <- do.call(rbind, lapply(halves, colMeans)); B <- half * apply(means, 2, stats::var)
  if (any(W <= 0)) stop("R-hat is undefined for constant within-chain draws")
  sqrt(((half - 1) / half * W + B / half) / W)
}

# Nonoverlapping batch means, estimated separately within independent chains.
mcmc_mean_diagnostics <- function(chains, batch_size = NULL) {
  .check_chains(chains)
  n <- nrow(chains[[1L]])
  if (is.null(batch_size)) batch_size <- min(floor(sqrt(n)), floor(n / 4L))
  .count(batch_size, "batch_size", 2L)
  batches <- floor(n / batch_size)
  if (batches < 4L) stop("Need at least four complete batches per chain")
  groups <- rep(seq_len(batches), each = batch_size)
  spectrum <- lapply(chains, function(x) {
    means <- rowsum(x[seq_along(groups), , drop = FALSE], groups) / batch_size
    batch_size * apply(means, 2, stats::var)
  })
  long_run_var <- Reduce(`+`, spectrum) / length(chains)
  if (any(long_run_var <= 0)) stop("Mean MCSE is undefined for zero batch-means variance")
  draws <- do.call(rbind, chains)
  posterior_sd <- apply(draws, 2, stats::sd)
  mcse <- sqrt(long_run_var / nrow(draws))
  parameters <- colnames(draws)
  if (is.null(parameters)) parameters <- paste0("V", seq_len(ncol(draws)))
  data.frame(parameter = parameters, mean = colMeans(draws), posterior_sd = posterior_sd,
             ess_mean = (posterior_sd / mcse)^2, mcse_mean = mcse,
             draws = nrow(draws), batch_size = batch_size, batches_per_chain = batches,
             row.names = NULL)
}

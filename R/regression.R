ols_fit <- function(X, y, covariance = c("classical", "HC3")) {
  .design(X, y); covariance <- match.arg(covariance)
  n <- nrow(X); p <- ncol(X); q <- qr(X)
  beta <- qr.coef(q, y); fitted <- drop(X %*% beta); residuals <- y - fitted
  # QR inverse avoids forming X'X for coefficient estimation or its inverse.
  ri <- backsolve(qr.R(q), diag(p)); bread <- matrix(0, p, p)
  bread[q$pivot, q$pivot] <- tcrossprod(ri)
  leverage <- rowSums(qr.Q(q)^2); sigma2 <- sum(residuals^2) / (n - p)
  if (covariance == "HC3") {
    if (any(1 - leverage < 1e-10)) stop("HC3 undefined at leverage one")
    scaled <- X * as.numeric(residuals / (1 - leverage))
    vcov <- bread %*% crossprod(scaled) %*% bread
  } else vcov <- sigma2 * bread
  if (is.null(colnames(X))) colnames(X) <- paste0("b", seq_len(p))
  names(beta) <- colnames(X); dimnames(vcov) <- list(colnames(X), colnames(X))
  list(coefficients = beta, vcov = vcov, residuals = residuals, fitted = fitted,
       sigma2 = sigma2, df = n - p, leverage = leverage, covariance = covariance,
       X = X, y = y)
}

ols_table <- function(fit, level = 0.95) {
  .level(level)
  se <- sqrt(diag(fit$vcov)); t <- fit$coefficients / se
  # HC3 uses the residual-df t reference as a finite-sample approximation.
  q <- stats::qt((1 + level) / 2, fit$df)
  data.frame(term = names(fit$coefficients), estimate = unname(fit$coefficients),
             se = unname(se), statistic = unname(t),
             p.value = unname(2 * stats::pt(-abs(t), fit$df)),
             lower = unname(fit$coefficients - q * se),
             upper = unname(fit$coefficients + q * se), row.names = NULL)
}

ols_predict <- function(fit, newX, interval = c("confidence", "prediction"), level = 0.95) {
  interval <- match.arg(interval); .level(level)
  if (!is.matrix(newX) || !is.numeric(newX) || any(!is.finite(newX)) || nrow(newX) < 1L ||
      ncol(newX) != length(fit$coefficients)) stop("newX has invalid values or columns")
  if (!is.null(colnames(newX)) && !identical(colnames(newX), names(fit$coefficients)))
    stop("newX column names/order must match the fitted design")
  if (interval == "prediction" && fit$covariance != "classical")
    stop("HC3 estimates coefficient uncertainty, not a conditional noise model for prediction")
  estimate <- drop(newX %*% fit$coefficients)
  v <- rowSums((newX %*% fit$vcov) * newX)
  if (interval == "prediction") v <- v + fit$sigma2
  se <- sqrt(pmax(0, v)); q <- stats::qt((1 + level) / 2, fit$df)
  data.frame(fit = estimate, lower = estimate - q * se, upper = estimate + q * se)
}

# Newton/IRLS with line search. Bernoulli outcomes only; no penalization or weights.
logistic_irls <- function(X, y, tol = 1e-8, max_iter = 100) {
  .design(X, y); .scalar(tol, "tol", 0, 1, open = TRUE); .count(max_iter, "max_iter")
  if (any(!y %in% c(0, 1))) stop("y must be Bernoulli outcomes 0 or 1")
  softplus <- function(z) pmax(z, 0) + log1p(exp(-abs(z)))
  loglik <- function(b) { eta <- drop(X %*% b); sum(y * eta - softplus(eta)) }
  b <- rep(0, ncol(X)); ll <- loglik(b); converged <- FALSE
  for (iteration in seq_len(max_iter)) {
    eta <- drop(X %*% b); mu <- stats::plogis(eta); w <- mu * (1 - mu)
    info <- crossprod(X, X * w); score <- drop(crossprod(X, y - mu))
    step <- tryCatch(solve(info, score), error = function(e) stop("Singular information: check separation or scaling"))
    scale <- 1
    while (scale > 2^-25 && loglik(b + scale * step) < ll - 1e-12) scale <- scale / 2
    if (scale <= 2^-25) stop("IRLS line search failed; rescale predictors")
    next_b <- b + scale * step; next_ll <- loglik(next_b)
    if (max(abs(next_b - b)) < tol * (1 + max(abs(b)))) {
      b <- next_b; ll <- next_ll; converged <- TRUE; break
    }
    b <- next_b; ll <- next_ll
    if (max(abs(b)) > 1e6) break
  }
  if (!converged) stop("IRLS did not converge; possible separation, poor scaling, or too few iterations")
  mu <- stats::plogis(drop(X %*% b)); info <- crossprod(X, X * (mu * (1 - mu)))
  if (rcond(info) < 1e-12 || any(mu < 1e-10 | mu > 1 - 1e-10))
    stop("Unstable logistic fit; check separation or extreme predictors")
  names(b) <- if (is.null(colnames(X))) paste0("b", seq_len(ncol(X))) else colnames(X)
  list(coefficients = b, vcov = solve(info), fitted = mu, loglik = ll,
       iterations = iteration, converged = TRUE)
}

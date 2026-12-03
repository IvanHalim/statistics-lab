# Internal validators intentionally reject missing data: omission must be explicit.
.numeric_vector <- function(x, name = "x", min_n = 1L) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < min_n || any(!is.finite(x)))
    stop(name, " must be a finite numeric vector of length >= ", min_n, call. = FALSE)
  invisible(x)
}
.scalar <- function(x, name, lower = -Inf, upper = Inf, open = FALSE) {
  .numeric_vector(x, name)
  if (length(x) != 1L || x < lower || x > upper ||
      (open && (x == lower || x == upper))) stop("Invalid ", name, call. = FALSE)
  invisible(x)
}
.count <- function(x, name, lower = 1L) {
  .scalar(x, name, lower, .Machine$integer.max)
  if (x != floor(x)) stop(name, " must be an integer", call. = FALSE)
  invisible(x)
}
.level <- function(level) .scalar(level, "level", 0, 1, open = TRUE)
.design <- function(X, y = NULL) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) || ncol(X) < 1L ||
      nrow(X) <= ncol(X)) stop("X must be a finite n x p numeric matrix with n > p", call. = FALSE)
  if (qr(X)$rank < ncol(X)) stop("X must have full column rank", call. = FALSE)
  if (!is.null(y)) {
    .numeric_vector(y, "y")
    if (length(y) != nrow(X)) stop("X and y have incompatible dimensions", call. = FALSE)
  }
  invisible(X)
}

# Evaluate reproducibly without changing the caller's random stream or RNG kind.
with_seed <- function(seed, code) {
  .count(seed, "seed", 0L)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(code)
}

mc_summary <- function(indicator, level = 0.95) {
  if (is.logical(indicator)) indicator <- as.numeric(indicator)
  .numeric_vector(indicator, "indicator", 2L)
  if (any(!indicator %in% c(0, 1))) stop("indicator must contain only 0 and 1")
  p <- mean(indicator); n <- length(indicator)
  ci <- wilson_interval(sum(indicator), n, level)
  data.frame(estimate = p, mcse = sqrt(p * (1 - p) / n),
             lower = ci[1], upper = ci[2], repetitions = n, row.names = NULL)
}

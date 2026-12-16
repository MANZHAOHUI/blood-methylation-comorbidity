# ==============================================================
# Calibrated concordance analysis
#
# Functions for comparing the genome-wide effect vectors of two cohorts with a permutation null that
# preserves the structure of the permuted cohort, a critical value, a detection limit and a spike-in
# check of both. Base R only.
#
#   cc_effects()   effect vector of an exposure in one cohort (one coefficient per feature)
#   cc_test()      concordance of a cohort with the effect vector of another cohort: Spearman correlation,
#                  permutation null, one-sided P value, critical value and detection limit
#   cc_spikein()   spike-in experiment: type I error, power at the detection limit and empirical
#                  detection limit of a comparison made with cc_test()
#
# Conventions
#   M        numeric matrix, features (CpGs) in rows and samples in columns, with row names; M values for
#            methylation arrays. No missing values.
#   design   model matrix with one row per sample, in the order of the columns of M. It contains the
#            exposure column (0/1 for case-control status) and all covariates, including the intercept.
#   a        named numeric vector: the effect vector of the other (fixed) cohort, e.g. from cc_effects().
#   The cohort passed as M and design is the one whose labels are permuted. In the analysis for which these
#   functions were written this was the smaller cohort of each pair.
#
# The coefficient of the exposure is computed as M g / (g' g), where g is the exposure residualised on the
# other columns of the design (Frisch-Waugh-Lovell). It equals the ordinary least-squares coefficient of
# the exposure in the full model, so one permutation costs one matrix product.
# ==============================================================

.cc_check <- function(M, design, exposure) {
  if (!is.matrix(M) || !is.numeric(M)) stop("M must be a numeric matrix (features x samples)")
  if (is.null(rownames(M))) stop("M must have row names (feature identifiers)")
  if (anyNA(M)) stop("M contains missing values")
  if (!is.matrix(design) || nrow(design) != ncol(M)) stop("design must be a matrix with one row per column of M")
  j <- which(colnames(design) == exposure)
  if (length(j) != 1L) stop("design must contain exactly one column named '", exposure, "'")
  q0 <- qr(design[, -j, drop = FALSE])
  if (q0$rank < ncol(design) - 1L) stop("the covariate part of the design matrix is rank deficient")
  g <- as.numeric(design[, j])
  if (sum(qr.resid(q0, g)^2) < 1e-10 * sum(g^2)) stop("the exposure is collinear with the covariates")
  list(q0 = q0, g = g)
}
.cc_coef <- function(M, q0, g) {
  gres <- qr.resid(q0, g)
  as.numeric(M %*% gres) / sum(gres^2)
}
# Ranks with average ranks for ties, as rank(); a faster path is taken when there are no ties
.cc_rank <- function(x) {
  o <- order(x, method = "radix")
  if (is.unsorted(x[o], strictly = TRUE)) return(rank(x))
  r <- numeric(length(x)); r[o] <- seq_along(x)
  r
}
# raz: ranks of the fixed vector, centred and scaled to unit sum of squares; returns the Spearman correlation
.cc_rho <- function(raz, y) {
  r <- .cc_rank(y)
  sum(raz * r) / sqrt(sum((r - mean(r))^2))
}
.cc_common <- function(M, a) {
  if (is.null(names(a)) || !is.numeric(a)) stop("a must be a named numeric vector")
  cm <- intersect(names(a), rownames(M))
  if (length(cm) < 100L) stop("fewer than 100 features are common to a and M (", length(cm), ")")
  av <- unname(a[cm])
  if (anyNA(av)) stop("a contains missing values among the common features")
  ra <- rank(av); raz <- ra - mean(ra); raz <- raz / sqrt(sum(raz^2))
  list(ib = match(cm, rownames(M)), a = av, raz = raz, n = length(cm))
}

#' Effect vector of an exposure in one cohort
#' @return named numeric vector, one least-squares coefficient of the exposure per feature
cc_effects <- function(M, design, exposure = "groupcase") {
  k <- .cc_check(M, design, exposure)
  stats::setNames(.cc_coef(M, k$q0, k$g), rownames(M))
}

#' Concordance of a cohort with the effect vector of another cohort
#' @param n_perm number of label permutations
#' @param alpha one-sided significance level that defines the critical value
#' @param power power that defines the detection limit
#' @param seed optional random seed
#' @return list with the Spearman correlation (rho), the number of common features, the permutation null,
#'   the one-sided P value (1 + b) / (1 + B), the null mean and SD, the critical value
#'   (null mean + qnorm(1 - alpha) null SD) and the detection limit
#'   (null mean + (qnorm(1 - alpha) + qnorm(power)) null SD)
cc_test <- function(M, design, a, exposure = "groupcase", n_perm = 1000L, alpha = 0.05, power = 0.80, seed = NULL) {
  k <- .cc_check(M, design, exposure); cm <- .cc_common(M, a)
  if (n_perm < 100L) stop("n_perm must be at least 100")
  if (!is.null(seed)) set.seed(seed)
  rho <- .cc_rho(cm$raz, .cc_coef(M, k$q0, k$g)[cm$ib])
  null <- numeric(n_perm)
  for (i in seq_len(n_perm)) null[i] <- .cc_rho(cm$raz, .cc_coef(M, k$q0, sample(k$g))[cm$ib])
  nm <- mean(null); ns <- stats::sd(null)
  list(rho = rho, n_common = cm$n, n_perm = n_perm, null = null,
       p = (1 + sum(null >= rho)) / (n_perm + 1), null_mean = nm, null_sd = ns,
       critical = nm + stats::qnorm(1 - alpha) * ns,
       limit = nm + (stats::qnorm(1 - alpha) + stats::qnorm(power)) * ns,
       alpha = alpha, power = power, exposure = exposure)
}

#' Spike-in check of a comparison made with cc_test()
#'
#' The labels of the cohort are shuffled, which removes its own signal, and a shared component
#' lambda * a is added to the shuffled effect vector. This is exactly what adding lambda * a[j] to feature j
#' in the samples labelled as exposed would do to the least-squares coefficients. lambda_1 is the value at
#' which the mean concordance of n_ref reference null vectors rises by (detection limit - null mean); the
#' spike is applied at strengths * lambda_1. Each replicate is tested against the null stored in 'test'.
#' @param test result of cc_test() for the same M, design, a and exposure
#' @param strengths spike strengths in units of lambda_1; must start at 0 and contain 1
#' @param n_rep replicates
#' @param n_ref reference null vectors used to calibrate lambda_1
#' @return list with by_strength (data frame: strength, lambda, target and mean concordance, shift in null
#'   SD, detection rate, rate expected under the normal approximation), type1_error, power_at_limit,
#'   limit_empirical (concordance at which the target power is reached, by linear interpolation; NA if the
#'   detection rate does not cross it within the strengths) and the replicate concordances (rho)
cc_spikein <- function(M, design, a, test, strengths = c(0, 0.5, 0.75, 1, 1.25), n_rep = 500L, n_ref = 10L, seed = NULL) {
  k <- .cc_check(M, design, test$exposure); cm <- .cc_common(M, a)
  if (cm$n != test$n_common) stop("'test' was not computed on the same features")
  if (strengths[1] != 0 || !(1 %in% strengths) || is.unsorted(strengths, strictly = TRUE))
    stop("strengths must be strictly increasing, start at 0 and contain 1")
  if (!is.null(seed)) set.seed(seed)
  shift <- test$limit - test$null_mean
  X0 <- matrix(NA_real_, cm$n, n_ref)
  for (r in seq_len(n_ref)) X0[, r] <- .cc_coef(M, k$q0, sample(k$g))[cm$ib]
  r0 <- mean(vapply(seq_len(n_ref), function(r) .cc_rho(cm$raz, X0[, r]), 0))
  f <- function(l) mean(vapply(seq_len(n_ref), function(r) .cc_rho(cm$raz, X0[, r] + l * cm$a), 0)) - r0 - shift
  up <- 2 * (shift / sqrt(1 - shift^2)) * stats::mad(X0[, 1L]) / stats::mad(cm$a)
  if (!is.finite(up) || up <= 0) stop("no starting value for lambda")
  n_double <- 0L
  while (f(up) < 0) { up <- 2 * up; n_double <- n_double + 1L; if (n_double > 30L) stop("the detection limit is not reached for any lambda") }
  lambda <- strengths * stats::uniroot(f, c(0, up), tol = up * 1e-4)$root
  rm(X0)
  rho <- matrix(NA_real_, n_rep, length(strengths))
  for (i in seq_len(n_rep)) {
    x <- .cc_coef(M, k$q0, sample(k$g))[cm$ib]
    for (j in seq_along(strengths)) rho[i, j] <- .cc_rho(cm$raz, if (lambda[j] == 0) x else x + lambda[j] * cm$a)
  }
  ns <- sort(test$null); n <- length(ns)
  p <- (1 + n - findInterval(as.vector(rho), ns, left.open = TRUE)) / (n + 1)
  rate <- colMeans(matrix(p < test$alpha, n_rep, length(strengths))); mn <- colMeans(rho)
  z <- stats::qnorm(1 - test$alpha)
  j <- which(rate[-length(rate)] < test$power & rate[-1L] >= test$power)
  emp <- if (length(j)) mn[j[1]] + (test$power - rate[j[1]]) * (mn[j[1] + 1L] - mn[j[1]]) / (rate[j[1] + 1L] - rate[j[1]]) else NA_real_
  list(by_strength = data.frame(strength = strengths, lambda = lambda, rho_target = test$null_mean + strengths * shift,
                                rho_mean = mn, shift_in_null_sd = (mn - test$null_mean) / test$null_sd, detection_rate = rate,
                                expected_rate = stats::pnorm(strengths * (z + stats::qnorm(test$power)) - z)),
       type1_error = rate[1], power_at_limit = rate[strengths == 1], limit_stated = test$limit, limit_empirical = emp,
       n_rep = n_rep, rho = rho)
}

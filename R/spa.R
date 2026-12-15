# Saddlepoint approximation for the null distribution of GenT statistics.
#
# Under H0, zs ~ N(0, LD), so any statistic y = zs' W zs is distributed as
# sum_k lambda_k chi^2_1, where lambda are the eigenvalues of W %*% LD
# (equivalently of LD^{1/2} W LD^{1/2}). The Gamma approximation in gent()
# matches only the first two moments of this distribution; the saddlepoint
# approximation below uses its full cumulant generating function.

#' Eigenvalues of the null distribution of y = zs' W zs when zs ~ N(0, LD)
#'
#' @param LD LD matrix.
#' @param W symmetric weight matrix, or NULL for the identity.
#' @return eigenvalues of LD^{1/2} W LD^{1/2} (non-zero ones are those of W LD).
#' @noRd
gent_null_eigenvalues = function(LD, W = NULL) {
  if (is.null(W)) return(eigen(LD, symmetric = TRUE, only.values = TRUE)$values)
  W = (W + t(W)) / 2
  if (all(W[row(W) != col(W)] == 0) && all(diag(W) >= 0)) {
    # diagonal non-negative weights: eigenvalues of S LD S with S = diag(sqrt(w))
    w = diag(W); k = w > 0; s = sqrt(w[k])
    if (!any(k)) return(0)
    return(eigen(s * LD[k, k, drop = FALSE] * rep(s, each = sum(k)),
                 symmetric = TRUE, only.values = TRUE)$values)
  }
  # generic weights: write LD = M M' (M = U D^{1/2} over positive eigenvalues of LD,
  # so a singular LD is fine); the non-zero eigenvalues of W LD are those of M' W M.
  e = eigen(LD, symmetric = TRUE)
  pos = e$values > 1e-10 * max(e$values)
  M = sweep(e$vectors[, pos, drop = FALSE], 2, sqrt(e$values[pos]), "*")
  eigen(crossprod(M, W %*% M), symmetric = TRUE, only.values = TRUE)$values
}

#' Saddlepoint upper-tail probability for a weighted sum of chi-square(1) variables
#'
#' Computes P(Q > q) for Q = sum_k lambda_k chi^2_1 with the Lugannani-Rice
#' formula in Barndorff-Nielsen's r* form (Kuonen 1999, Biometrika 86:929).
#' Negative lambda (indefinite weight matrices) are allowed.
#' @param q observed statistic.
#' @param lambda eigenvalues defining Q.
#' @return upper-tail probability.
#' @noRd
spa_quadform = function(q, lambda) {
  if (!length(lambda) || all(lambda == 0)) return(as.numeric(q < 0))
  lambda = lambda[abs(lambda) > 1e-10 * max(abs(lambda))]
  if (max(lambda) <= 0) stop("lambda has no positive entry")
  if (q <= 0 && min(lambda) > 0) return(1)
  K = function(t) -0.5 * sum(log1p(-2 * lambda * t))
  K1 = function(t) sum(lambda / (1 - 2 * lambda * t))
  K2 = function(t) sum(2 * lambda^2 / (1 - 2 * lambda * t)^2)
  mu = sum(lambda); k2 = 2 * sum(lambda^2); k3 = 8 * sum(lambda^3)
  # at q = mu the formula is 0/0; use its limit, 1/2 minus a skewness correction
  centre = 0.5 - k3 / k2^1.5 / (6 * sqrt(2 * pi))
  if (abs(q - mu) <= 1e-6 * sqrt(k2)) return(centre)
  # bracket the saddlepoint t solving K'(t) = q inside the domain of K
  if (q > mu) {
    lo = 0; hi = (1 - 1e-12) / (2 * max(lambda))
  } else {
    hi = 0
    if (min(lambda) < 0) {
      lo = (1 - 1e-12) / (2 * min(lambda))
    } else {
      lo = -1 / (2 * max(lambda))
      while (K1(lo) > q) lo = 2 * lo
    }
  }
  t = stats::uniroot(function(t) K1(t) - q, c(lo, hi), tol = 1e-12 / max(abs(lambda)))$root
  w = sign(t) * sqrt(max(2 * (t * q - K(t)), 0))
  v = t * sqrt(K2(t))
  if (!is.finite(w) || w == 0 || v / w <= 0) return(centre)
  stats::pnorm(w + log(v / w) / w, lower.tail = FALSE)
}

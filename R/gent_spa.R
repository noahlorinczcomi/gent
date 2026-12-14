# Saddlepoint upper tail P(Q > q), Q = sum_k lambda_k chi^2_1 (Kuonen 1999, Biometrika 86:929).
# Pure R port of mgcvST src/spa_quadform.h; negative lambda (indefinite A) are allowed.
spa_quadform = function(q, lambda) {
  lambda = lambda[abs(lambda) > 1e-10 * max(abs(lambda))]
  if (max(lambda) <= 0) stop("lambda has no positive entry")
  if (q <= 0 & min(lambda) > 0) return(1)
  K = function(t) -0.5 * sum(log1p(-2 * lambda * t))
  K1 = function(t) sum(lambda / (1 - 2 * lambda * t))
  K2 = function(t) sum(2 * lambda^2 / (1 - 2 * lambda * t)^2)
  mu = sum(lambda); k2 = 2 * sum(lambda^2); k3 = 8 * sum(lambda^3)
  centre = 0.5 - k3 / k2^1.5 / (6 * sqrt(2 * pi))
  if (abs(q - mu) <= 1e-6 * sqrt(k2)) return(centre)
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
  t = uniroot(function(t) K1(t) - q, c(lo, hi), tol = 1e-12 / max(abs(lambda)))$root
  w = sign(t) * sqrt(max(2 * (t * q - K(t)), 0))
  v = t * sqrt(K2(t))
  if (!is.finite(w) | w == 0 | v / w <= 0) return(centre)
  pnorm(w + log(v / w) / w, lower.tail = FALSE)
}

# Same interface as gent(); pval is now the saddlepoint P value, pval_gamma the original one.
gent_spa = function(zs = NULL, LD, A = NULL, xqtl_Z = NULL, chisquares = NULL) {
  if (!is.null(A) & !is.null(xqtl_Z)) stop("give A or xqtl_Z, not both")
  if (is.null(A) & is.null(xqtl_Z)) {
    lambda = eigen(LD, symmetric = TRUE, only.values = TRUE)$values
    y = sum(zs^2)
  } else if (!is.null(A)) {
    A = (A + t(A)) / 2
    y = c(t(zs) %*% A %*% zs)
    if (all(A[row(A) != col(A)] == 0) & all(diag(A) >= 0)) {
      w = diag(A); k = w > 0; s = sqrt(w[k])
      lambda = eigen(s * LD[k, k, drop = FALSE] * rep(s, each = sum(k)),
                     symmetric = TRUE, only.values = TRUE)$values
    } else {
      e = eigen(LD, symmetric = TRUE); pos = e$values > 1e-10 * max(e$values)
      M = sweep(e$vectors[, pos, drop = FALSE], 2, sqrt(e$values[pos]), "*")
      lambda = eigen(crossprod(M, A %*% M), symmetric = TRUE, only.values = TRUE)$values
    }
  } else {
    xqtl_Z = as.matrix(xqtl_Z)
    w = rowSums(xqtl_Z^2) / sqrt(nrow(xqtl_Z) * ncol(xqtl_Z))
    y = sum(w * zs^2)
    k = w > 0; s = sqrt(w[k])
    lambda = eigen(s * LD[k, k, drop = FALSE] * rep(s, each = sum(k)),
                   symmetric = TRUE, only.values = TRUE)$values
  }
  if (!is.null(chisquares)) y = sum(chisquares)
  mu = sum(lambda)
  sigma2 = 2 * sum(lambda^2)
  beta = mu / sigma2
  alpha = beta * mu
  out = list(pval = spa_quadform(y, lambda),
             pval_gamma = pgamma(y, shape = alpha, rate = beta, lower.tail = FALSE),
             shape = alpha, rate = beta, mu_h0 = mu, sigma2_h0 = sigma2)
  out = lapply(out, c)
  return(out)
}

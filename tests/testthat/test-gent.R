test_that("gent() returns a named list with the expected five components", {
  result <- gent(rnorm(5), diag(5))
  expect_named(result, c("pval", "shape", "rate", "mu_h0", "sigma2_h0"))
})

test_that("gent() returns length-1 numeric values for each component", {
  result <- gent(rnorm(5), diag(5))
  for (nm in names(result)) {
    expect_length(result[[nm]], 1L)
    expect_true(is.numeric(result[[nm]]))
  }
})

test_that("gent() p-value is in [0, 1]", {
  set.seed(1)
  result <- gent(rnorm(5), diag(5))
  expect_gte(result$pval, 0)
  expect_lte(result$pval, 1)
})

test_that("gent() null distribution parameters are correct for identity LD", {
  # With LD = I_m, tr(LD)=m, tr(LD^2)=m, so mu=m, sigma2=2m
  m <- 5
  result <- gent(rep(0, m), diag(m))
  expect_equal(result$mu_h0, m)
  expect_equal(result$sigma2_h0, 2 * m)
  # shape = mu^2 / sigma2 = m^2 / (2m) = m/2
  expect_equal(result$shape, m / 2)
  # rate = mu / sigma2 = m / (2m) = 1/2
  expect_equal(result$rate, 0.5)
})

test_that("gent() all-zero Z-statistics return p-value of 1", {
  result <- gent(rep(0, 5), diag(5))
  expect_equal(result$pval, 1)

  set.seed(7)
  R <- cov2cor(rWishart(1, 50, diag(5))[, , 1])
  result2 <- gent(rep(0, 5), R)
  expect_equal(result2$pval, 1)
})

test_that("gent() large Z-statistics yield a small p-value", {
  result <- gent(rep(5, 10), diag(10))
  expect_lt(result$pval, 0.05)
})

test_that("gent() shape and rate parameters are positive", {
  set.seed(42)
  result <- gent(rnorm(8), diag(8))
  expect_gt(result$shape, 0)
  expect_gt(result$rate, 0)
})

test_that("gent() with weight matrix A = I is identical to standard call", {
  set.seed(3)
  zs <- rnorm(5)
  r1 <- gent(zs, diag(5))
  r2 <- gent(zs, diag(5), A = diag(5))
  expect_equal(r1$pval,    r2$pval,    tolerance = 1e-10)
  expect_equal(r1$mu_h0,   r2$mu_h0,   tolerance = 1e-10)
  expect_equal(r1$sigma2_h0, r2$sigma2_h0, tolerance = 1e-10)
})

test_that("gent() with chisquares gives same p-value as passing zs directly", {
  zs <- c(2, 1, 0, 0, 0)
  r1 <- gent(zs, diag(5))
  r2 <- gent(zs, diag(5), chisquares = zs^2)
  expect_equal(r1$pval, r2$pval)
})

test_that("gent() returns a finite p-value for a correlated LD matrix", {
  set.seed(7)
  R <- cov2cor(rWishart(1, 50, diag(5))[, , 1])
  result <- gent(rnorm(5), R)
  expect_true(is.finite(result$pval))
})

test_that("gent() p-value decreases monotonically as signal strength grows", {
  LD <- diag(5)
  pvals <- sapply(c(0, 1, 3, 5, 8), function(mu) gent(rep(mu, 5), LD)$pval)
  expect_true(all(diff(pvals) <= 0))
})

# ---- saddlepoint approximation (method = "saddlepoint") ----

test_that("gent() defaults to the saddlepoint approximation", {
  set.seed(5)
  zs <- rnorm(6)
  R <- cov2cor(rWishart(1, 50, diag(6))[, , 1])
  expect_identical(gent(zs, R), gent(zs, R, method = "saddlepoint"))
  expect_true(is.finite(gent(zs, R, method = "gamma")$pval))
  expect_error(gent(zs, R, method = "exact"))
})

test_that("saddlepoint P-value tracks the exact chi-square tail for identity LD", {
  # with LD = I_m the statistic is exactly chi-square(m)
  m <- 10
  for (q in c(5, 15, 30, 60, 120)) {
    p <- gent(chisquares = q, LD = diag(m), method = "saddlepoint")$pval
    expect_equal(p, pchisq(q, m, lower.tail = FALSE), tolerance = 0.05)
  }
})

test_that("saddlepoint handles a non-diagonal positive weight matrix", {
  # A = 3 * (projection onto a 4-dim subspace), LD = I => statistic is 3 * chi-square(4)
  set.seed(9)
  m <- 8
  Q <- qr.Q(qr(matrix(rnorm(m * 4), m)))
  A <- 3 * tcrossprod(Q)
  zs <- rnorm(m) * 2
  y <- c(t(zs) %*% A %*% zs)
  p <- gent(zs, diag(m), A = A, method = "saddlepoint")$pval
  expect_equal(p, pchisq(y / 3, 4, lower.tail = FALSE), tolerance = 0.05)
})

test_that("saddlepoint eigenvalues reproduce the Gamma moments for generic weights", {
  set.seed(2)
  m <- 7
  R <- cov2cor(rWishart(1, 30, diag(m))[, , 1])
  B <- matrix(rnorm(m * m), m)
  for (A in list(crossprod(B) / m, diag(runif(m)))) {
    lam <- gent_null_eigenvalues(R, A)
    g <- gent(rnorm(m), R, A = A)
    expect_equal(sum(lam), g$mu_h0)
    expect_equal(2 * sum(lam^2), g$sigma2_h0)
  }
})

test_that("saddlepoint gives a valid P-value for an indefinite weight matrix", {
  set.seed(4)
  m <- 6
  A <- diag(c(2, 1, 1, -1, -0.5, 0.5))
  p <- gent(rnorm(m), diag(m), A = A, method = "saddlepoint")$pval
  expect_true(is.finite(p) && p >= 0 && p <= 1)
})

test_that("saddlepoint works with xQTL weights and all-zero Z-statistics", {
  set.seed(8)
  m <- 6
  R <- cov2cor(rWishart(1, 40, diag(m))[, , 1])
  X <- matrix(rnorm(m * 3), m)
  p <- gent(rnorm(m), R, xqtl_Z = X, method = "saddlepoint")$pval
  expect_true(is.finite(p) && p >= 0 && p <= 1)
  expect_equal(gent(rep(0, m), R, method = "saddlepoint")$pval, 1)
})

test_that("gent() rejects A and xqtl_Z together", {
  expect_error(gent(rnorm(3), diag(3), A = diag(3), xqtl_Z = matrix(1, 3, 2)), "not both")
})

test_that("gent() uses zs' A zs and treats a non-symmetric A as its symmetric part", {
  set.seed(12)
  m <- 5
  R <- cov2cor(rWishart(1, 30, diag(m))[, , 1])
  A <- matrix(runif(m * m), m)
  As <- (A + t(A)) / 2
  zs <- rnorm(m)
  for (meth in c("gamma", "saddlepoint")) {
    expect_equal(gent(zs, R, A = A, method = meth), gent(zs, R, A = As, method = meth))
  }
  # statistic is zs' A zs, not zs' A^2 zs: with LD = I and A = 3 * (rank-2 projection P),
  # the null is exactly 3 * chisq_2 (which the Gamma matches exactly), so P = P(chisq_2 > zs' P zs).
  # Under zs' A^2 zs = 9 zs' P zs this would not hold.
  Q <- qr.Q(qr(matrix(rnorm(m * 2), m)))
  P <- tcrossprod(Q)
  expect_equal(gent(zs, diag(m), A = 3 * P, method = "gamma")$pval,
               pchisq(c(t(zs) %*% P %*% zs), 2, lower.tail = FALSE), tolerance = 1e-10)
})

test_that("gent() with xqtl_Z works for a single-SNP gene", {
  r <- gent(2, matrix(1), xqtl_Z = matrix(c(1.5, -0.5), 1), method = "gamma")
  # one SNP: statistic is w * z^2 with null w * chisq_1, so P = P(chisq_1 > z^2)
  expect_equal(r$pval, pchisq(4, 1, lower.tail = FALSE), tolerance = 1e-10)
  r2 <- gent(2, matrix(1), xqtl_Z = matrix(c(1.5, -0.5), 1), method = "saddlepoint")
  expect_equal(r2$pval, pchisq(4, 1, lower.tail = FALSE), tolerance = 0.05)
})

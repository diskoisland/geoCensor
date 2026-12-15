skip_if_not_installed("robustbase")

make_comp <- function(n = 400, p = 6, seed = 3) {
  set.seed(seed)
  sig <- diag(p - 1); sig[1, 2] <- sig[2, 1] <- 0.6
  z <- matrix(rnorm(n * (p - 1)), n) %*% chol(sig)
  x <- exp(z %*% t(.ilr_basis(p)))
  x <- x / rowSums(x) * 1e6
  colnames(x) <- paste0("E", seq_len(p))
  x
}

test_that("classical compositional PCA equals ordinary PCA on clr values", {
  x <- make_comp()
  m <- pca_coda(x, method = "classical")
  clr <- log(x) - rowMeans(log(x))
  pc <- stats::prcomp(clr)
  k <- ncol(x) - 1
  expect_equal(unname(m$eigenvalues), pc$sdev[seq_len(k)]^2, tolerance = 1e-10)
  for (j in seq_len(k))
    expect_equal(abs(sum(m$loadings[, j] * pc$rotation[, j])), 1, tolerance = 1e-8)
  expect_equal(unname(colSums(m$loadings)), rep(0, k), tolerance = 1e-10)
  expect_equal(sum(m$explained), 1)
})

test_that("results don't depend on units, closure or the ilr basis", {
  x <- make_comp()
  a <- pca_coda(x)
  b <- pca_coda(x * 1000)                                   # change of units
  c <- pca_coda(x * runif(nrow(x), 0.1, 10))                # rows rescaled (closure)
  expect_equal(a$loadings, b$loadings, tolerance = 1e-8)
  expect_equal(a$loadings, c$loadings, tolerance = 1e-8)
  expect_equal(a$distance, c$distance, tolerance = 1e-8)
  # A different orthonormal ilr basis gives the same clr loadings (MCD is affine equivariant).
  p <- ncol(x); q <- qr.Q(qr(matrix(rnorm((p - 1)^2), p - 1)))
  basis2 <- .ilr_basis(p) %*% q
  clr <- log(x) - rowMeans(log(x))
  fit2 <- .with_seed(1L, robustbase::covMcd(clr %*% basis2, alpha = 0.75))
  l2 <- basis2 %*% eigen(fit2$cov, symmetric = TRUE)$vectors
  for (j in seq_len(p - 1))
    expect_equal(abs(sum(a$loadings[, j] * l2[, j])), 1, tolerance = 1e-6)
})

test_that("the robust fit resists a cluster of outliers that captures classical PC1", {
  x <- make_comp(n = 500)
  out <- x[1:40, ]; out[, "E6"] <- out[, "E6"] * 200        # 8% strongly enriched in E6
  y <- rbind(x, out)
  clean <- pca_coda(x, method = "classical")
  cl <- pca_coda(y, method = "classical")
  rb <- pca_coda(y, method = "robust")
  # classical PC1 is pulled towards E6; robust PC1 stays with the clean structure
  expect_gt(abs(cl$loadings["E6", 1]), 0.8)
  expect_gt(abs(sum(rb$loadings[, 1] * clean$loadings[, 1])), 0.95)
  expect_gte(mean(rb$outlier[501:540]), 0.9)
  expect_lt(mean(rb$outlier[1:500]), 0.08)
})

test_that("inputs are checked", {
  x <- make_comp(n = 50)
  expect_error(pca_coda(x[, 1:2]), "three columns")
  y <- x; y[1, 1] <- 0; expect_error(pca_coda(y), "positive")
  y <- x; y[1, 1] <- NA; expect_error(pca_coda(y), "positive")
  y <- x; colnames(y)[2] <- "E1"; expect_error(pca_coda(y), "unique")
  expect_error(pca_coda(x, alpha = 0.3), "alpha")
  expect_error(pca_coda(x[1:8, ]), "twice as many")
  expect_s3_class(pca_coda(x[1:8, ], method = "classical"), "geocensor_pca_coda")
  # same seed, same answer, and the caller's random stream is left alone
  set.seed(99); before <- .Random.seed
  expect_identical(pca_coda(x)$loadings, pca_coda(x)$loadings)
  expect_identical(.Random.seed, before)
  expect_error(pca_coda(x, seed = 1.5), "seed")
})

test_that("classical full-covariance distances require enough samples", {
  x <- make_comp(n = 50)
  expect_error(pca_coda(x[1:2, 1:3], method = "classical"),
               "at least as many samples as elements")
  expect_error(pca_coda(x[1:5, ], method = "classical"),
               "full-covariance distances")
  # The boundary n = p is sufficient when its p - 1 log-ratios are independent.
  fit <- pca_coda(x[1:6, ], method = "classical")
  expect_length(fit$distance, 6L)
  expect_true(all(is.finite(fit$distance)))
})

test_that("exact log-ratio dependencies give a clear full-covariance error", {
  z <- seq(-1, 1, length.out = 50)
  dependent <- cbind(A = exp(z), B = exp(2 * z), C = exp(3 * z))
  proportional <- make_comp(n = 50)
  proportional[, "E2"] <- 2 * proportional[, "E1"]
  for (x in list(dependent, proportional)) {
    expect_error(pca_coda(x, method = "classical"),
                 "ilr covariance is singular or numerically non-invertible")
    # covMcd also warns about the exact lower-dimensional support.
    expect_error(suppressWarnings(pca_coda(x, method = "robust")),
                 "full-covariance distances require independent log-ratios")
  }
})

test_that("valid fits retain their clr reconstruction and full-covariance distances", {
  x <- make_comp(n = 80)
  rownames(x) <- paste0("record_", seq_len(nrow(x)))
  clr <- log(x) - rowMeans(log(x))
  basis <- .ilr_basis(ncol(x))
  for (method in c("classical", "robust")) {
    fit <- pca_coda(x, method = method)
    covariance <- fit$loadings %*% diag(fit$eigenvalues) %*% t(fit$loadings)
    residual <- sweep(clr, 2, fit$center)
    expect_equal(fit$scores %*% t(fit$loadings), residual, tolerance = 1e-10)
    expect_identical(rownames(fit$scores), rownames(x))
    distance2 <- stats::mahalanobis(residual %*% basis, rep(0, ncol(basis)),
                                  t(basis) %*% covariance %*% basis)
    expect_equal(fit$distance^2, distance2, tolerance = 1e-10)
    expect_equal(fit$cutoff, sqrt(stats::qchisq(0.975, ncol(x) - 1)))
  }
})

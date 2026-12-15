skip_if_not_installed("robustbase")

resid_setup <- function() {
  set.seed(1)
  n <- 400
  xy <- data.frame(record_id = sprintf("r%03d", 1:n), x_m = stats::runif(n, 0, 5e5), y_m = stats::runif(n, 0, 5e5))
  east <- xy$x_m / 5e5
  x <- cbind(Ag = exp(stats::rnorm(n, 0, 0.3) + 2 * east), Cd = exp(stats::rnorm(n, 0, 0.3) + 2 * east),
             Fe = exp(stats::rnorm(n)), Ti = exp(stats::rnorm(n)), K = exp(stats::rnorm(n)))
  hot <- 1:10; x[hot, "Ag"] <- x[hot, "Ag"] * 20               # local Ag-only anomalies
  rownames(x) <- xy$record_id
  list(fit = pca_coda(x), xy = xy, hot = hot, x = x)
}

test_that("residuals decompose the clr value exactly and flag Ag-only anomalies", {
  z <- resid_setup(); f <- z$fit
  m <- pca_coda_map(f, z$xy, value = "residual", element = c("Ag", "Cd"), n_components = 1)
  d <- m$data
  expect_setequal(levels(d$panel), c("Ag", "Cd"))
  ag <- d[d$element == "Ag", ]
  clr <- log(z$x) - rowMeans(log(z$x))
  rec <- f$center[["Ag"]] + f$scores[, 1] * f$loadings["Ag", 1]
  expect_equal(unname(ag$log_residual), unname(clr[, "Ag"] - rec), tolerance = 1e-8)
  expect_equal(ag$value, exp(ag$log_residual))
  expect_true(all(ag$log_residual[z$hot] > log(4)))
  expect_lt(mean(ag$log_residual[-z$hot] > log(4)), 0.02)
  expect_s3_class(m$plot, "ggplot")
  expect_match(m$plot$labels$caption, "Ag: PC1-PC1 hold")
  expect_identical(ag$record_id, z$xy$record_id)
  # all components kept but one: residual is the last component only; K = 0 gives clr - centre
  m0 <- pca_coda_map(f, z$xy, value = "residual", element = "Ag", n_components = 0)
  expect_equal(unname(m0$data$log_residual), unname(clr[, "Ag"] - f$center[["Ag"]]), tolerance = 1e-8)
})

test_that("cell residual maps report median ratios and counts beyond the threshold", {
  z <- resid_setup()
  m <- pca_coda_map(z$fit, z$xy, value = "residual", element = "Ag", n_components = 1, cell_size = 1e5)
  expect_true(all(c("n_high", "n_low") %in% names(m$data)))
  expect_equal(sum(m$data$n_high), sum(pca_coda_map(z$fit, z$xy, value = "residual", element = "Ag",
                                                   n_components = 1)$data$log_residual >= log(4)))
  expect_true(all(m$data$value > 0))
  two <- pca_coda_map(list(A = z$fit, B = z$fit), list(z$xy, z$xy), value = "residual",
                      element = c("Ag", "Cd"), n_components = 1)
  expect_setequal(levels(two$data$panel), c("A: Ag", "A: Cd", "B: Ag", "B: Cd"))
})

test_that("residual arguments are validated", {
  z <- resid_setup()
  expect_error(pca_coda_map(z$fit, z$xy, value = "residual"), "needs element")
  expect_error(pca_coda_map(z$fit, z$xy, value = "residual", element = "Hg"), "not in the fit")
  expect_error(pca_coda_map(z$fit, z$xy, value = "residual", element = "Ag", n_components = 4), "n_components")
  expect_error(pca_coda_map(z$fit, z$xy, value = "residual", element = "Ag", ratio_threshold = 1), "ratio_threshold")
})

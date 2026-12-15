# Regressions for the private re-review of 1.3.1.9003 (1 December 2026).

rank_one_inputs <- function(ef0 = 0.001, n = 60) {
  set.seed(5)
  x <- outer(stats::runif(n, 5, 10), c(1, 1.5, 2, 2.5))   # exact rank one: a perfect fit is possible
  dimnames(x) <- list(sprintf("r%02d", 1:n), paste0("E", 1:4))
  ef <- stats::setNames(rep(ef0, 4), colnames(x)); mdl <- stats::setNames(rep(1e-9, 4), colnames(x))
  structure(list(x = x, s = sqrt((ef0 * x)^2 + (0.5e-9)^2), status = matrix("exact", n, 4, dimnames = dimnames(x)),
                 mdl = mdl, error_fraction = ef), class = "geocensor_pmf_inputs")
}

test_that("H1: raise-only tuning keeps fractions below the lowering floor", {
  inp <- rank_one_inputs(0.001)
  tu <- pmf_tune_uncertainty(inp, p = 1, n_iter = 2, n_starts = 1, robust = FALSE, max_iter = 500)
  expect_equal(unname(tu$inputs$error_fraction), rep(0.001, 4))
  expect_true(all(tu$history$error_fraction == 0.001))
  expect_true(is.na(tu$settings$min_error_fraction))
  expect_false(any(grepl("floor", tu$inputs$rules)))
})

test_that("H1: raise-only with max_error_fraction below 0.01 is valid again", {
  inp <- rank_one_inputs(0.001)
  expect_no_error(tu <- pmf_tune_uncertainty(inp, p = 1, n_iter = 1, max_error_fraction = 0.005,
                                             n_starts = 1, robust = FALSE, max_iter = 200))
  expect_true(all(tu$inputs$error_fraction <= 0.005))
  # an invalid floor is not even read in raise-only mode ...
  expect_no_error(pmf_tune_uncertainty(inp, p = 1, n_iter = 1, min_error_fraction = -1,
                                       n_starts = 1, robust = FALSE, max_iter = 50))
  # ... but is still rejected when lowering
  expect_error(pmf_tune_uncertainty(inp, p = 1, inflate_only = FALSE, max_error_fraction = 0.005),
               "min_error_fraction")
})

test_that("H1: raise-only update rule is the .9002 rule (max(spread*ef, ef), capped)", {
  set.seed(11)
  n <- 120; G <- cbind(stats::rlnorm(n), stats::rlnorm(n, 0, 0.5))
  F <- rbind(c(10, 5, 1, 2, 8), c(1, 6, 9, 3, 0.5)); x <- G %*% F
  x <- x * exp(matrix(stats::rnorm(length(x), 0, c(0.3, 0.05, 0.2, 0.02, 0.1)), n, byrow = TRUE))
  dimnames(x) <- list(sprintf("r%03d", 1:n), paste0("E", 1:5))
  ef0 <- stats::setNames(c(0.05, 0.002, 0.1, 0.004, 0.05), colnames(x))
  inp <- structure(list(x = x, s = sweep(x, 2, ef0, `*`), status = matrix("exact", n, 5, dimnames = dimnames(x)),
                        mdl = stats::setNames(rep(1e-9, 5), colnames(x)), error_fraction = ef0),
                   class = "geocensor_pmf_inputs")
  tu <- pmf_tune_uncertainty(inp, p = 2, n_iter = 2, n_starts = 2, robust = FALSE, max_iter = 300)
  h <- tu$history
  for (r in 0:1) {
    a <- h[h$round == r, ]; b <- h[h$round == r + 1L, ]
    expect_equal(b$error_fraction, pmin(pmax(a$error_fraction * a$spread, a$error_fraction), 1))
  }
  expect_true(any(tu$inputs$error_fraction < 0.01))   # fractions below the lowering floor survive
})

test_that("H1: sixth positional argument is subset again", {
  inp <- rank_one_inputs(0.1)
  tu <- pmf_tune_uncertainty(inp, 1, 1L, TRUE, 1, "E4", n_starts = 1, robust = FALSE, max_iter = 50)
  expect_identical(colnames(tu$inputs$x), c("E1", "E2", "E3"))
  expect_identical(names(formals(pmf_tune_uncertainty))[1:7],
                   c("inputs", "p", "n_iter", "inflate_only", "max_error_fraction", "subset", "min_error_fraction"))
})

test_that("H1: lowering keeps its floor; tuning records the seed it used", {
  inp <- rank_one_inputs(0.1)
  tu <- pmf_tune_uncertainty(inp, p = 1, n_iter = 2, inflate_only = FALSE, n_starts = 1, robust = FALSE, max_iter = 500)
  expect_true(all(tu$inputs$error_fraction >= 0.01))
  expect_identical(tu$settings$seed, 1L)                       # pmf()'s default, recorded
  expect_true(any(grepl("seed 1", tu$inputs$rules, fixed = TRUE)))
  tu2 <- pmf_tune_uncertainty(inp, p = 1, n_iter = 1, seed = 77L, n_starts = 1, robust = FALSE, max_iter = 50)
  expect_identical(tu2$settings$seed, 77L)
  expect_true(any(grepl("seed 77", tu2$inputs$rules, fixed = TRUE)))
})

# ---- P3 writer hardening (re-review N1-N3), reviewer's synthetic cases -------
writer_case <- function() {
  set.seed(715); n <- 80L
  X <- matrix(exp(stats::rnorm(n * 5, sd = .05)), n, 5, dimnames = list(sprintf("r%03d", 1:n), c("Ag", "Cd", "As", "Cu", "Fe")))
  xy <- data.frame(record_id = rownames(X), x_m = seq_len(n) * 20000, y_m = 0, job = rep(c("A", "B"), length.out = n))
  geo <- sf::st_sf(unit = "one", geometry = sf::st_sfc(sf::st_polygon(list(rbind(c(-1, -1), c(2e6, -1), c(2e6, 100), c(-1, 100), c(-1, -1)))), crs = 5070))
  sites <- data.frame(x_m = 20000, y_m = 0, commodity = "Silver", name = "synthetic")
  list(X = X, xy = xy, geo = geo, sites = sites)
}

test_that("N1: quiet and mixed reports write maps without scale warnings", {
  skip_if_not_installed("sf"); skip_if_not_installed("ggplot2")
  w <- writer_case(); fit <- pca_coda(w$X, method = "classical")
  a <- anomaly_report(fit, w$xy, c("Ag", "Cd"), n_components = 1, batch = "job", sites = w$sites,
                      site_patterns = c(Ag = "Silver", Cd = "Silver"), geology = w$geo, geology_col = "unit",
                      min_unit_samples = 1, n_perm = 9, seed = 33, crs = 5070)
  expect_identical(a$elements$anomalies, c(0L, 0L))
  d <- tempfile("quiet-"); expect_no_warning(files <- write_anomaly_report(a, d, borders = FALSE))
  expect_true(all(file.exists(files)))
  Xm <- w$X; Xm[1:4, "Cd"] <- 100 * Xm[1:4, "Cd"]
  fm <- pca_coda(Xm, method = "classical")
  mixed <- anomaly_report(fm, w$xy, c("Ag", "Cd"), n_components = 0, batch = "job", sites = w$sites,
                          site_patterns = c(Ag = "Silver", Cd = "Silver"), geology = w$geo, geology_col = "unit",
                          min_unit_samples = 1, n_perm = 9, crs = 5070)
  expect_gt(mixed$elements$anomalies[mixed$elements$element == "Cd"], 0)
  expect_no_warning(write_anomaly_report(mixed, tempfile("mixed-"), borders = FALSE))
})

test_that("N2: HTML names the PCA method actually used and a centre-only reconstruction", {
  skip_if_not_installed("sf"); skip_if_not_installed("ggplot2")
  w <- writer_case(); Xm <- w$X; Xm[1:4, "Cd"] <- 100 * Xm[1:4, "Cd"]
  fm <- pca_coda(Xm, method = "classical")
  r0 <- anomaly_report(fm, w$xy, "Cd", n_components = 0, n_perm = 9, crs = 5070)
  expect_identical(r0$settings$pca_method, "classical")
  d <- tempfile("label-"); write_anomaly_report(r0, d, borders = FALSE)
  html <- paste(readLines(file.path(d, "report.html")), collapse = " ")
  expect_match(html, "classical compositional PCA", fixed = TRUE)
  expect_false(grepl("robust compositional PCA", html, fixed = TRUE))
  expect_false(grepl("PC1-PC0", html, fixed = TRUE))
  expect_match(html, "compositional centre", fixed = TRUE)
  expect_output(print(r0), "compositional centre")
  expect_false(any(grepl("PC1-PC0", capture.output(print(r0)), fixed = TRUE)))
  r1 <- anomaly_report(fm, w$xy, "Cd", n_components = 1, n_perm = 9, crs = 5070)
  d1 <- tempfile("label1-"); write_anomaly_report(r1, d1, borders = FALSE)
  expect_match(paste(readLines(file.path(d1, "report.html")), collapse = " "), "PC1-PC1 of the classical compositional PCA", fixed = TRUE)
})

test_that("N3: min_unit_samples must be a whole number; integers write", {
  skip_if_not_installed("sf"); skip_if_not_installed("ggplot2")
  w <- writer_case(); fit <- pca_coda(w$X, method = "classical")
  expect_error(anomaly_report(fit, w$xy, "Ag", n_components = 1, geology = w$geo, geology_col = "unit",
                              min_unit_samples = 1.5, n_perm = 9, crs = 5070), "whole number")
  a <- anomaly_report(fit, w$xy, "Ag", n_components = 1, geology = w$geo, geology_col = "unit",
                      min_unit_samples = 2, n_perm = 9, crs = 5070)
  expect_identical(a$settings$min_unit_samples, 2L)
  d <- tempfile("frac-"); expect_no_error(write_anomaly_report(a, d, borders = FALSE))
  expect_match(paste(readLines(file.path(d, "report.html")), collapse = " "), "units with >= 2 samples", fixed = TRUE)
})

# Regression cases for the private V10 review (30 November 2026), F1-F10.
# Each test rebuilds the reviewer's reproduction and checks the corrected result.

v10_tuning_inputs <- function() {
  set.seed(42)
  n <- 600; m <- 5
  x0 <- outer(stats::runif(n, 5, 10), c(1, 1.5, 2, 2.5, 3))
  x <- pmax(x0 + matrix(stats::rnorm(n * m), n, m), 0.01)
  dimnames(x) <- list(sprintf("r%03d", 1:n), paste0("E", 1:m))
  structure(list(x = x, s = 0.1 * x, status = matrix("exact", n, m, dimnames = dimnames(x)),
                 mdl = stats::setNames(rep(1e-6, m), colnames(x)),
                 error_fraction = stats::setNames(rep(0.1, m), colnames(x))),
            class = "geocensor_pmf_inputs")
}

test_that("F1: tuning applies the MAD consistency constant once", {
  set.seed(1201)
  z <- stats::rnorm(1e5)
  expect_equal(stats::mad(z), 1, tolerance = 0.01)   # reference: spread of N(0, 1) is ~1
  tu <- pmf_tune_uncertainty(v10_tuning_inputs(), p = 1, n_iter = 2, n_starts = 1,
                             max_iter = 1000, robust = FALSE)
  r <- tu$fit$scaled_residuals
  last <- tu$history[tu$history$round == 2, ]
  expect_equal(unname(last$spread), unname(apply(r, 2, stats::mad)), tolerance = 1e-12)
  # reviewer's corrected error fractions (old code gave 0.180339 for E1)
  expect_equal(unname(tu$inputs$error_fraction), c(0.112981448939715, 0.1, 0.1, 0.1, 0.1), tolerance = 1e-6)
})

test_that("F2: a 1.3.1 positional pca_coda_map() call keeps its meaning", {
  set.seed(731)
  x <- matrix(exp(stats::rnorm(120 * 5)), ncol = 5, dimnames = list(NULL, c("Ag", "Cd", "Fe", "Ti", "K")))
  xy <- data.frame(x_m = seq(0, 200000, length.out = 120), y_m = seq(0, 100000, length.out = 120))
  f <- pca_coda(x, method = "classical")
  b <- pca_coda_map(f, xy, "score", 1, 50000, 3)          # fit, coords, value, component, cell_size, min_records
  expect_equal(nrow(b$data), 5L)                           # five 50 km cells, not 120 points
  expect_true(all(c("xmin", "xmax", "n_records") %in% names(b$data)))
  named <- pca_coda_map(f, xy, value = "score", component = 1, cell_size = 50000, min_records = 3)
  expect_equal(b$data, named$data)
  expect_identical(names(formals(pca_coda_map))[1:13],
    c("fit", "coords", "value", "component", "cell_size", "min_records", "limits", "n_labels",
      "borders", "crs", "panel_spacing", "frame", "state_labels"))
})

v10_labelled <- function() {
  set.seed(33)
  x <- matrix(exp(stats::rnorm(40 * 4)), 40, 4, dimnames = list(paste0("id", 1:40), c("Ag", "Cu", "Zn", "Pb")))
  s <- 0.2 * x + 0.05; w <- c(rep(1, 20), rep(40, 20))
  list(x = x, s = s, w = w, fit = pmf(x, s, p = 1, n_starts = 1, max_iter = 500, weights = w, robust = FALSE))
}

test_that("F3: refits reject inputs whose records are reordered or unlabelled", {
  d <- v10_labelled()
  ix <- nrow(d$x):1
  bad <- list(x = d$x[ix, , drop = FALSE], s = d$s[ix, , drop = FALSE])
  expect_error(pmf_constrained(bad, d$fit, zero = list(F1 = "Ag"), max_iter = 100, tol = 1e-7),
               "different order")
  expect_error(pmf_share_range(bad, d$fit, factor = "F1", element = "Ag", multipliers = c(0, 2),
                               max_iter = 100, tol = 1e-7), "different order")
  coords <- data.frame(record_id = rownames(d$x), x_m = seq_len(40) * 1000, y_m = 0)
  expect_error(pmf_bootstrap(bad, d$fit, coords, cell_size = 5000, n_boot = 2), "different order")
  other <- list(x = `rownames<-`(d$x, paste0("z", 1:40)), s = d$s)
  expect_error(pmf_constrained(other, d$fit, zero = list(F1 = "Ag")), "different records")
  unl <- list(x = `rownames<-`(d$x, NULL), s = d$s)
  expect_error(pmf_constrained(unl, d$fit, zero = list(F1 = "Ag")), "row names")
  # the same records in the same order are accepted and keep their IDs
  ok <- suppressWarnings(pmf_constrained(list(x = d$x, s = d$s), d$fit, zero = list(F1 = "Ag"),
                                         max_iter = 100, tol = 1e-7))
  expect_identical(rownames(ok$contributions$control), rownames(d$x))
})

test_that("F4: the start-selection score is explicit; scores are separate", {
  set.seed(3)
  n <- 50; m <- 6; p <- 2
  G <- matrix(exp(stats::rnorm(n * p)), n, p); F <- matrix(exp(stats::rnorm(p * m)), p, m)
  x0 <- G %*% F; s <- 0.2 * x0 + 0.2
  x <- pmax(x0 + matrix(stats::rnorm(n * m), n, m) * s, 0.01)
  contam <- sample(length(x), round(0.08 * length(x))); x[contam] <- x[contam] * stats::runif(length(contam), 5, 20)
  colnames(x) <- paste0("E", 1:m)
  fit <- pmf(x, s, p = 2, n_starts = 8, seed = 617, max_iter = 2000, tol = 1e-8, select = "Q_huber")
  def <- pmf(x, s, p = 2, n_starts = 8, seed = 617, max_iter = 2000, tol = 1e-8)
  expect_identical(def$selection, "Q_robust")             # default: documented linear-tail ranking
  expect_equal(def$Q_robust, min(def$starts$Q_robust))
  expect_equal(which.min(def$starts$Q_robust), 8L)
  huber <- function(r, a) sum(ifelse(abs(r) > a, 2 * a * abs(r) - a^2, r^2))
  expect_identical(fit$selection, "Q_huber")
  expect_equal(which.min(fit$starts$Q_huber), 2L)            # Huber ranking picks start 2
  expect_equal(fit$Q_huber, min(fit$starts$Q_huber))
  expect_equal(fit$starts$Q_huber[c(2, 8)], c(5057.557, 5585.035), tolerance = 1e-5)
  expect_equal(fit$Q_huber, huber(fit$scaled_residuals, 4), tolerance = 1e-8)
  # residuals 1, 2, 10 at alpha = 4: Huber 69, linear-tail Q_robust 45, EPA exclusion 5
  x1 <- matrix(c(11, 12, 20), 3, 1); s1 <- matrix(1, 3, 1)
  o <- geoCensor:::.pmf_fit(x1, s1, 1, TRUE, 4, max_iter = 1, tol = 1,
                            start = list(G = matrix(10, 3, 1), F = matrix(1, 1, 1)), accelerate = FALSE)
  r <- (x1 - o$G %*% o$F) / s1
  expect_equal(o$Q_huber, huber(r, 4))
  expect_equal(o$Q_robust, sum(ifelse(abs(r) > 4, 4 * abs(r), r^2)))
  expect_equal(o$Q_epa, sum(r[abs(r) <= 4]^2))
  ob <- local({
    # the score definitions at r = 1, 2, 10
    rr <- c(1, 2, 10)
    c(huber = huber(rr, 4), linear = sum(ifelse(abs(rr) > 4, 4 * abs(rr), rr^2)), epa = sum(rr[abs(rr) <= 4]^2))
  })
  expect_equal(unname(ob), c(69, 45, 5))
  expect_equal(fit$Q_ratio_epa, fit$Q_epa / fit$Q_expected)
})

test_that("F4: cross-validation chooses and scores on the same explicit criterion", {
  expect_identical(eval(formals(pmf_cv)$select)[1], "Q_robust")
  expect_identical(eval(formals(pmf)$select)[1], "Q_robust")
  r <- matrix(c(1, 2, 10), 3, 1); w <- rep(1, 3)
  expect_equal(geoCensor:::.pmf_score(r, w, TRUE, 4, "Q_huber"), 69 / 3)
  expect_equal(geoCensor:::.pmf_score(r, w, TRUE, 4, "Q_robust"), 45 / 3)
  expect_equal(geoCensor:::.pmf_score(r, w, FALSE, 4, "Q_huber"), 105 / 3)
  # the alternative criterion is applied and recorded consistently
  set.seed(3)
  G <- matrix(exp(stats::rnorm(100)), 50, 2); F <- matrix(exp(stats::rnorm(12)), 2, 6)
  x <- G %*% F; s <- 0.2 * x + 0.2
  x <- pmax(x + matrix(stats::rnorm(300), 50, 6) * s, 0.01); x[c(3, 77, 150)] <- x[c(3, 77, 150)] * 15
  colnames(x) <- paste0("E", 1:6)
  a <- pmf(x, s, p = 2, n_starts = 6, seed = 617, select = "Q_huber")
  expect_identical(a$selection, "Q_huber")
  expect_equal(a$Q_huber, min(a$starts$Q_huber))
})

test_that("F5: an exact rank-one fit converges instead of failing", {
  fit <- pmf(matrix(1, 20, 3), matrix(0.1, 20, 3), p = 1, robust = FALSE, n_starts = 1, seed = 6)
  expect_true(fit$starts$converged)
  expect_equal(fit$Q_true, 0, tolerance = 1e-12)
  G <- geoCensor:::.pmf_fit_G(matrix(1, 5, 3), matrix(0.1, 5, 3), fit$profiles, rep(1, 5), FALSE, 4)
  expect_true(all(is.finite(G)))
})

test_that("F6: pmf_map() rejects ambiguous fit IDs before matching coordinates", {
  set.seed(5)
  x <- matrix(stats::runif(80, 0.1, 5), 20, 4, dimnames = list(NULL, c("Ag", "Cu", "Zn", "Pb")))
  mk <- function(ids) { rownames(x) <- ids; pmf(x, matrix(0.3, 20, 4), p = 2, n_starts = 1, max_iter = 20) }
  xy <- data.frame(record_id = c("a", "unused", paste0("r", 3:20)), x_m = 1:20 * 1000, y_m = 0)
  expect_error(pmf_map(mk(c("a", "a", paste0("r", 3:20))), xy), "unique")
  expect_error(pmf_map(mk(c("", "b", paste0("r", 3:20))), xy), "non-empty")
  expect_error(pmf_map(mk(c(NA, "b", paste0("r", 3:20))), xy), "non-missing")
  good <- mk(c("a", "b", paste0("r", 3:20)))
  expect_error(pmf_map(good, xy), "no matching record_id")
  dup <- xy; dup$record_id[2] <- "a"
  expect_error(pmf_map(good, dup), "coords record_id")
  ok <- xy; ok$record_id[2] <- "b"
  m <- pmf_map(good, ok, cell_size = NULL)
  expect_equal(m$data$x_m[1:2], c(1000, 2000))
})

test_that("F7: a boundary sets one study population for every method", {
  skip_if_not_installed("sf")
  co <- data.frame(record_id = paste0("x", 1:12), medium = "soil",
    x_m = c(seq(0, 11000, length.out = 6), seq(50000, 61000, length.out = 6)),
    y_m = rep(c(0, 1000), 6),
    detected_val = c(0.08, 0.09, 0.1, 0.11, 0.12, 0.13, 8, 9, 10, 11, 12, 13),
    left_cen = FALSE, left_limit = NA_real_, right_cen = FALSE, right_limit = NA_real_)
  b <- sf::st_as_sfc(sf::st_bbox(c(xmin = -1000, ymin = -2000, xmax = 15000, ymax = 3000)))
  expect_warning(d <- declustering_method_sensitivity(co, cell_sizes = 10000, boundary = b),
                 "6 record\\(s\\) outside the boundary")
  expect_setequal(d$outside_boundary, paste0("x", 7:12))
  expect_setequal(d$weights$record_id, paste0("x", 1:6))
  expect_true(all(d$results$records == 6))
  gm <- d$results$geomean
  expect_true(all(gm < 0.2))                 # V10: grid 1.04 vs tiles 0.108
  expect_equal(d$matched$geomean_tiles_over_grid, 1, tolerance = 0.2)
})

test_that("F8: the documented no-input workflow call works unchanged", {
  local <- testthat::test_path("..", "..", "inst", "examples", "pmf_basemetal_workflow.R")
  script <- if (file.exists(local)) local else
    system.file("examples", "pmf_basemetal_workflow.R", package = "geoCensor")
  e <- new.env(); sys.source(script, e)
  out <- file.path(tempfile("pmfwf-default-"), "result"); dir.create(dirname(out))
  r <- suppressWarnings(e$run_pmf_basemetal_workflow(out))
  expect_equal(r$fit$p, 3L)
  expect_true(file.exists(file.path(out, "workflow_objects.rds")))
  obj <- readRDS(file.path(out, "workflow_objects.rds"))
  expect_identical(obj$record_id, rownames(r$inputs$x))
  expect_equal(obj$fit$percent_of_element, r$fit$percent_of_element)   # unrounded
  expect_identical(obj$settings$p_rule, "default for the simulated example")
  expect_error(e$run_pmf_basemetal_workflow(file.path(dirname(out), "big"), p = 40), "choose a smaller p")
})

test_that("F9: residual cells use the back-transformed median of log residuals", {
  set.seed(731)
  x <- matrix(exp(stats::rnorm(120 * 5)), ncol = 5, dimnames = list(NULL, c("Ag", "Cd", "Fe", "Ti", "K")))
  f <- pca_coda(x, method = "classical")
  xy2 <- data.frame(x_m = rep(seq(0, 590000, by = 10000), each = 2), y_m = 0)
  a <- pca_coda_map(f, xy2, value = "residual", element = "Ag", n_components = 1)
  b <- pca_coda_map(f, xy2, value = "residual", element = "Ag", n_components = 1,
                    cell_size = 10000, min_records = 1)
  key <- floor(a$data$x_m / 10000)
  geo <- tapply(a$data$log_residual, key, function(v) exp(mean(v)))   # two records: mean of the logs
  expect_equal(as.vector(b$data$value), as.vector(geo[as.character(b$data$xmin / 10000)]), tolerance = 1e-12)
  ord <- tapply(a$data$value, key, stats::median)
  expect_gt(max(abs(ord[as.character(b$data$xmin / 10000)] - b$data$value)), 0.1)  # conventions differ
})

test_that("F10: the interval fit is described as a penalty, not a Tobit likelihood", {
  txt <- help_text("pmf")
  skip_if(!nzchar(txt), "installed help not available")
  expect_match(txt, "not a Tobit")
  # zero penalty everywhere inside the interval, unlike a censored-normal likelihood
  q <- data.frame(model = c(0.2, 0.8, 0.99), limit = 1, s = 0.25)
  lims <- list(lower = matrix(0, 3, 1), upper = matrix(1, 3, 1))
  r <- geoCensor:::.pmf_resid(matrix(0.5, 3, 1), matrix(q$model, 3, 1), geoCensor:::.pmf_lim_prep(lims))
  expect_equal(as.vector(r), c(0, 0, 0))
  expect_true(length(unique(round(-2 * stats::pnorm((q$limit - q$model) / q$s, log.p = TRUE), 6))) == 3)
})

test_that("Hardening: nonconverged bootstrap replicates are flagged and can be left out", {
  set.seed(700)
  n <- 100; m <- 6; p <- 2
  G <- matrix(exp(stats::rnorm(n * p)), n, p); F <- matrix(exp(stats::rnorm(p * m)), p, m)
  x <- G %*% F * exp(matrix(stats::rnorm(n * m, sd = 0.15), n, m))
  dimnames(x) <- list(sprintf("b%03d", 1:n), paste0("E", 1:m))
  s <- 0.1 * x + 0.01
  fit <- pmf(x, s, p = 2, n_starts = 2, max_iter = 1000)
  coords <- data.frame(record_id = rownames(x), x_m = seq(0, 99000, length.out = n), y_m = 0)
  expect_warning(bs <- pmf_bootstrap(list(x = x, s = s), fit, coords, cell_size = 5000, n_boot = 6, max_iter = 1),
                 "did not converge")
  expect_identical(bs$used, bs$complete)                  # default keeps the documented definition
  expect_false(any(bs$replicates$converged))
  expect_warning(bg <- pmf_bootstrap(list(x = x, s = s), fit, coords, cell_size = 5000, n_boot = 6, max_iter = 1,
                                     require_converged = TRUE), "left out")
  expect_false(any(bg$used))
  expect_true(all(is.na(bg$summary$lower)))
  expect_true(all(bg$summary$replicates_used == 0))
  expect_output(print(bs), "did not converge")
})

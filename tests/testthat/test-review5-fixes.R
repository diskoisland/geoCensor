# Regression cases for the round-5 review (30 November 2026) of 1.3.1.9001.

r5_fit_data <- function() {
  set.seed(3)
  F <- rbind(c(0.1, 30000, 3000, 20, 15), c(5, 2000, 50, 400, 600))
  colnames(F) <- c("Ag", "Fe", "Ti", "Cu", "Pb")
  G <- cbind(stats::rlnorm(300, 0, 0.4), stats::rlnorm(300, -2, 1))
  x <- G %*% F; s <- 0.1 * x + 0.01
  x <- x * exp(stats::rnorm(length(x), 0, 0.05))
  rownames(x) <- sprintf("s%03d", seq_len(nrow(x)))
  list(x = x, s = s)
}

test_that("R5-1: print() names the score that actually selected the start", {
  d <- r5_fit_data()
  fr <- pmf(d$x, d$s, p = 2, n_starts = 2)
  out <- capture.output(print(fr))
  expect_identical(fr$selection, "Q_robust")
  expect_match(out[2], "Q robust \\(selects starts\\)")
  expect_false(any(grepl("Huber \\(minimised, selects starts\\)", out)))
  fh <- pmf(d$x, d$s, p = 2, n_starts = 2, select = "Q_huber")
  oh <- capture.output(print(fh))
  expect_match(oh[3], "Q Huber \\(minimised, selects starts\\)")
  expect_false(grepl("selects starts", oh[2]))
})

test_that("R5-2: the EPA label is given only at EPA's cutoff of 4", {
  d <- r5_fit_data()
  f4 <- pmf(d$x, d$s, p = 2, n_starts = 1)
  f8 <- pmf(d$x, d$s, p = 2, n_starts = 1, alpha = 8)
  expect_match(paste(capture.output(print(f4)), collapse = "\n"), "EPA's Q\\(robust\\) convention")
  expect_match(paste(capture.output(print(f8)), collapse = "\n"), "not EPA's: EPA excludes \\|r\\| > 4")
  # Q_epa uses alpha as its cutoff, as documented
  r <- f8$scaled_residuals
  expect_equal(f8$Q_epa, sum(r[abs(r) <= 8]^2), tolerance = 1e-6)
})

test_that("R5-3: named weights must match the record IDs in order", {
  d <- r5_fit_data()
  w <- stats::setNames(c(rep(1, 150), rep(20, 150)), rownames(d$x))
  expect_silent(pmf(d$x, d$s, p = 2, n_starts = 1, weights = w))
  expect_error(pmf(d$x, d$s, p = 2, n_starts = 1, weights = rev(w)), "do not match the row names")
  expect_error(pmf(d$x, d$s, p = 2, n_starts = 1, weights = stats::setNames(w, paste0("z", 1:300))),
               "do not match the row names")
  # unnamed weights behave as before, and named ones give the same fit as unnamed
  a <- pmf(d$x, d$s, p = 2, n_starts = 1, weights = unname(w)); b <- pmf(d$x, d$s, p = 2, n_starts = 1, weights = w)
  expect_equal(a$percent_of_element, b$percent_of_element)
  expect_null(names(b$weights))
  xy <- data.frame(record_id = rownames(d$x), x_m = stats::runif(300, 0, 4e5), y_m = stats::runif(300, 0, 4e5))
  expect_error(pmf_cv(d, xy, p = 1, weights = rev(w), folds = 2, element_folds = 2, element_repeats = 1,
                      cell_size = 50000, max_iter = 50), "do not match the row names")
})

test_that("R5-4: a geographic boundary is rejected instead of being read as metres", {
  skip_if_not_installed("sf")
  co <- data.frame(record_id = paste0("x", 1:12), medium = "soil",
    x_m = c(seq(0, 11000, length.out = 6), seq(50000, 61000, length.out = 6)), y_m = rep(c(0, 1000), 6),
    detected_val = c(0.08, 0.09, 0.1, 0.11, 0.12, 0.13, 8, 9, 10, 11, 12, 13),
    left_cen = FALSE, left_limit = NA_real_, right_cen = FALSE, right_limit = NA_real_)
  b <- sf::st_as_sfc(sf::st_bbox(c(xmin = -1000, ymin = -2000, xmax = 15000, ymax = 3000), crs = sf::st_crs(5070)))
  bll <- sf::st_transform(b, 4326)
  expect_error(declustering_method_sensitivity(co, cell_sizes = 10000, boundary = bll), "geographic")
  expect_error(voronoi_weights(co, boundary = bll), "geographic")
  far <- sf::st_as_sfc(sf::st_bbox(c(xmin = 1e6, ymin = 1e6, xmax = 1.1e6, ymax = 1.1e6), crs = sf::st_crs(5070)))
  expect_error(declustering_method_sensitivity(co, cell_sizes = 10000, boundary = far), "CRS of x_m and y_m")
  expect_warning(declustering_method_sensitivity(co, cell_sizes = 10000, boundary = b), "outside the boundary")
})

test_that("R5-5: bootstrap mapping counts every replicate; the help says so", {
  txt <- help_text("pmf_bootstrap")
  skip_if(!nzchar(txt), "installed help not available")
  expect_match(gsub("\\s+", " ", txt), "including any left out of the intervals")
})

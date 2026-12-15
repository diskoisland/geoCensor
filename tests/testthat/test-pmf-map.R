map_setup <- function(n = 300) {
  set.seed(3)
  F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
             ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
  xy <- data.frame(record_id = sprintf("r%03d", seq_len(n)), x_m = stats::runif(n, 0, 3e5), y_m = stats::runif(n, 0, 3e5))
  G <- cbind(stats::rlnorm(n, 0, 0.3), stats::rlnorm(n, -3 + 3 * xy$x_m / 3e5, 0.5))
  x <- G %*% F * exp(stats::rnorm(n * 5, 0, 0.05)); rownames(x) <- xy$record_id
  list(fit = pmf(x, 0.1 * x, p = 2, n_starts = 2), xy = xy)
}

test_that("contribution maps carry one panel per factor and cell medians", {
  z <- map_setup()
  m <- pmf_map(z$fit, z$xy, cell_size = 50000)
  expect_s3_class(m$plot, "ggplot")
  expect_setequal(unique(m$data$factor), rownames(z$fit$profiles))
  k <- "F1"; v <- z$fit$contributions[, k] / stats::median(z$fit$contributions[, k])
  key <- paste(floor(z$xy$x_m / 5e4), floor(z$xy$y_m / 5e4))
  ref <- tapply(v, key, stats::median)
  d <- m$data[m$data$factor == k, ]
  got <- stats::setNames(d$value, paste(d$xmin / 5e4, d$ymin / 5e4))
  expect_equal(unname(got[names(ref)]), as.vector(ref))
  expect_equal(sum(d$n_records), 300)
  expect_match(levels(m$data$panel)[1], "^F1: [A-Za-z]+ [0-9]+%")
  expect_silent(ggplot2::ggplot_build(m$plot))
  # points and shuffled coordinates (matched by record_id)
  pt <- pmf_map(z$fit, z$xy[sample(300), ], cell_size = NULL)
  expect_equal(nrow(pt$data), 600)
  expect_equal(pt$data$x_m[1:300], z$xy$x_m)
})

test_that("element maps show the element each factor carries", {
  z <- map_setup()
  ore <- rownames(z$fit$profiles)[which.max(z$fit$percent_of_element[, "Ag"])]
  m <- pmf_map(z$fit, z$xy, value = "element", element = "Ag", cell_size = NULL)
  expect_true(ore %in% m$data$factor)
  d <- m$data[m$data$factor == ore, ]
  expect_equal(d$value, unname(z$fit$contributions[, ore] * z$fit$profiles[ore, "Ag"]))
  expect_match(as.character(d$panel[1]), sprintf("%% of Ag"))
  one <- pmf_map(z$fit, z$xy, value = "element", element = "Ag", factors = ore)
  expect_equal(unique(one$data$factor), ore)
})

test_that("pmf_map refuses bad input", {
  z <- map_setup(n = 120)
  expect_error(pmf_map(list(), z$xy), "pmf\\(\\) result")
  expect_error(pmf_map(z$fit, z$xy, value = "element"), "element must be")
  expect_error(pmf_map(z$fit, z$xy, value = "element", element = "Hg"), "element must be")
  expect_error(pmf_map(z$fit, z$xy, factors = "F9"), "factor names")
  expect_error(pmf_map(z$fit, z$xy, value = "element", element = "Ti", min_share = 101), "No factor")
  expect_error(pmf_map(z$fit, z$xy[-1, ]), "no matching record_id")
  expect_error(pmf_map(z$fit, z$xy, cell_size = -1), "cell_size")
  expect_error(pmf_map(z$fit, z$xy, borders = NA), "borders")
})

test_that("state borders and codes can be added", {
  skip_if_not_installed("sf")
  skip_if_not_installed("maps")
  z <- map_setup(n = 150)
  xy <- z$xy; xy$x_m <- xy$x_m - 1.6e6; xy$y_m <- xy$y_m + 2e6
  m <- pmf_map(z$fit, xy, borders = TRUE)
  expect_true(any(vapply(m$plot$layers, function(l) inherits(l$geom, "GeomSf"), logical(1))))
  expect_silent(ggplot2::ggplot_build(m$plot))
})

test_that("element maps use a colour range that spans every panel", {
  z <- map_setup()
  m <- pmf_map(z$fit, z$xy, value = "element", element = "Ag", factors = rownames(z$fit$profiles), cell_size = 50000)
  lim <- m$plot$scales$get_scales("fill")$get_limits()
  d <- m$data[m$data$n_records >= 3, ]
  hi <- tapply(d$value, d$factor, stats::quantile, 0.98); lo <- tapply(d$value, d$factor, stats::quantile, 0.02)
  expect_equal(10^lim, c(min(lo), max(hi)), tolerance = 1e-8)
})

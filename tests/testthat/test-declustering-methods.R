skip_if_not_installed("sf")

dm_cohort <- function() {
  set.seed(2)
  n <- 400; hot <- seq_len(n) <= 250
  x <- ifelse(hot, stats::runif(n, 0, 20000), stats::runif(n, 0, 200000))
  y <- ifelse(hot, stats::runif(n, 0, 20000), stats::runif(n, 0, 200000))
  v <- stats::rlnorm(n, log(ifelse(hot, 0.3, 0.1)), 0.5)
  lc <- v < 0.06
  data.frame(record_id = seq_len(n), medium = rep(c("soil", "sediment"), length.out = n),
             x_m = x, y_m = y, detected_val = ifelse(lc, NA, v), left_cen = lc,
             left_limit = ifelse(lc, 0.06, NA), right_cen = FALSE, right_limit = NA_real_)
}

test_that("both methods remove the bias of a densely sampled high patch and agree at matched scale", {
  d <- declustering_method_sensitivity(dm_cohort(), cell_sizes = c(20, 40) * 1000)
  expect_s3_class(d, "geocensor_declustering_methods")
  r <- d$results
  expect_equal(nrow(r), 2 * 5)
  expect_setequal(unique(r$method), c("none", "grid", "tiles"))
  for (m in c("soil", "sediment")) {
    raw <- r$geomean[r$medium == m & r$method == "none"]
    expect_true(all(r$geomean[r$medium == m & r$method != "none"] < 0.75 * raw))
  }
  expect_true(all(abs(log(d$matched$geomean_tiles_over_grid)) < log(1.15)))
  expect_true(all(d$matched$weight_spearman > 0.5))
  expect_equal(d$matched$radius_km, c(20, 40, 20, 40) / sqrt(pi), tolerance = 1e-9)
  expect_true(all(r$P50_lower <= r$P50_upper))
  expect_true(all(d$spread$highest_over_lowest >= 1))
  expect_equal(nrow(d$weights), 400L)
  expect_equal(as.vector(tapply(d$weights$tiles_20, d$weights$medium, sum)), c(1, 1))
  expect_output(print(d), "Tiles / grid at matched scale")
  expect_s3_class(plot(d), "ggplot")
  expect_s3_class(plot(d, statistics = "P90"), "ggplot")
  expect_error(plot(d, statistics = "P42"), "Unknown statistics")
})

test_that("declustering_method_sensitivity validates its inputs", {
  co <- dm_cohort()
  expect_error(declustering_method_sensitivity(co[, 1:4]), "censoring columns")
  expect_error(declustering_method_sensitivity(co, cell_sizes = 0), "cell_sizes")
  expect_error(declustering_method_sensitivity(co, cell_sizes = 1:2 * 1e4, radii = 1), "radii")
  expect_error(declustering_method_sensitivity(co, probs = 2), "probs")
})

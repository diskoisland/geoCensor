skip_if_not_installed("sf")

test_that("Voronoi weights follow tile area and share duplicate locations", {
  y <- data.frame(record_id = 1:5, medium = c("a", "a", "a", "b", "a"),
                  x_m = c(0, 0, 1000, 0, 50000), y_m = 0)
  w <- voronoi_weights(y, max_radius = 10000, tiles = TRUE)
  expect_s3_class(w, "geocensor_voronoi_weights")
  expect_equal(as.vector(tapply(w$weights$weight, w$weights$medium, sum)), c(1, 1))
  expect_equal(w$weights$weight[1], w$weights$weight[2])                 # same location, shared
  expect_equal(w$weights$weight[3], 2 * w$weights$weight[1])             # same area, one record
  expect_equal(w$weights$n_at_location, c(2L, 2L, 1L, 1L, 1L))
  expect_equal(w$weights$area_km2[5], pi * 100, tolerance = 0.01)        # isolated: a full disk
  expect_true(all(w$weights$trimmed))
  expect_s3_class(w$tiles, "sf"); expect_equal(nrow(w$tiles), 4L)
  expect_output(print(w), "max radius 10 km")
})

test_that("a regular lattice clipped to its own footprint gives equal weights", {
  g <- expand.grid(x_m = seq(0, 9e4, 1e4), y_m = seq(0, 9e4, 1e4))
  g$record_id <- seq_len(nrow(g)); g$medium <- "s"
  b <- sf::st_as_sfc(sf::st_bbox(c(xmin = -5e3, ymin = -5e3, xmax = 9.5e4, ymax = 9.5e4)))
  w <- voronoi_weights(g, max_radius = Inf, boundary = b)$weights$weight
  expect_equal(w, rep(1 / 100, 100), tolerance = 1e-9)
})

test_that("clustered records are down-weighted and the result is shift-invariant", {
  set.seed(1)
  x <- data.frame(record_id = 1:60, medium = "soil",
    x_m = c(stats::runif(50, 0, 10000), stats::runif(10, 0, 1e5)),
    y_m = c(stats::runif(50, 0, 10000), stats::runif(10, 0, 1e5)))
  a <- voronoi_weights(x)$weights$weight
  expect_gt(sum(a[51:60]), sum(a[1:50]))
  x2 <- x; x2$x_m <- x2$x_m + 5e5; x2$y_m <- x2$y_m - 3e5
  expect_equal(voronoi_weights(x2)$weights$weight, a, tolerance = 1e-8)
})

test_that("records outside the boundary get zero weight with a warning", {
  x <- data.frame(record_id = 1:3, medium = "m", x_m = c(0, 1000, 50000), y_m = 0)
  b <- sf::st_as_sfc(sf::st_bbox(c(xmin = -5000, ymin = -5000, xmax = 5000, ymax = 5000)))
  expect_warning(w <- voronoi_weights(x, 20000, boundary = b), "outside the boundary")
  expect_equal(w$weights$weight[3], 0)
  expect_equal(sum(w$weights$weight), 1)
})

test_that("voronoi_weights validates its inputs", {
  x <- data.frame(record_id = 1:2, medium = "m", x_m = c(0, 1), y_m = 0)
  expect_error(voronoi_weights(x[0, ]), "at least one record")
  expect_error(voronoi_weights(transform(x, record_id = 1)), "unique")
  expect_error(voronoi_weights(transform(x, x_m = c(0, NA))), "finite")
  expect_error(voronoi_weights(x, max_radius = 0), "max_radius")
  expect_error(voronoi_weights(x, max_radius = Inf), "needs a boundary")
  expect_error(voronoi_weights(x, boundary = "x"), "sf or sfc")
})

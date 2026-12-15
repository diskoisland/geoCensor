make_fit <- function(n = 300, seed = 1, ids = TRUE) {
  set.seed(seed)
  xy <- data.frame(record_id = sprintf("r%03d", seq_len(n)),
                   x_m = runif(n, 0, 2e5), y_m = runif(n, 0, 1e5))
  east <- xy$x_m / 2e5
  x <- cbind(Ag = exp(rnorm(n, 0, 0.3) + 2 * east), Cd = exp(rnorm(n, 0, 0.3) + 2 * east),
             Fe = exp(rnorm(n, 0, 0.3)), Ti = exp(rnorm(n, 0, 0.3)), K = exp(rnorm(n, 0, 0.3)))
  if (ids) rownames(x) <- xy$record_id
  list(fit = pca_coda(x, method = "classical"), xy = xy, x = x)
}

test_that("point maps carry one row per sample with the requested value", {
  s <- make_fit()
  r <- pca_coda_map(s$fit, s$xy)
  expect_s3_class(r$plot, "ggplot")
  expect_equal(nrow(r$data), 300)
  expect_equal(r$data$value, unname(s$fit$scores[, 1]))
  # the east-west gradient drives PC1 here
  expect_gt(abs(stats::cor(r$data$value, s$xy$x_m)), 0.8)
  expect_match(r$plot$labels$caption, "PC1 \\(\\d+%\\); high: .*; low: ")
  d <- pca_coda_map(s$fit, s$xy, value = "distance")$data
  expect_equal(d$value, unname(s$fit$distance))
  o <- pca_coda_map(s$fit, s$xy, value = "outlier")
  expect_equal(o$data$value, as.numeric(s$fit$outlier))
  expect_silent(ggplot2::ggplot_build(o$plot))
  expect_silent(ggplot2::ggplot_build(r$plot))
})

test_that("samples are matched by record_id when available", {
  s <- make_fit()
  shuffled <- s$xy[sample(nrow(s$xy)), ]
  r <- pca_coda_map(s$fit, shuffled, component = 2)
  expect_equal(r$data$x_m, s$xy$x_m)
  expect_equal(r$data$value, unname(s$fit$scores[, 2]))
  expect_error(pca_coda_map(s$fit, s$xy[-1, ]), "no matching record_id")
  # without row names, rows must line up
  u <- make_fit(ids = FALSE)
  expect_equal(nrow(pca_coda_map(u$fit, u$xy[, c("x_m", "y_m")])$data), 300)
  expect_error(pca_coda_map(u$fit, u$xy[-1, c("x_m", "y_m")]), "300 samples")
})

test_that("cell maps use per-cell medians and grey out sparse cells", {
  s <- make_fit()
  r <- pca_coda_map(s$fit, s$xy, cell_size = 50000, min_records = 3)
  key <- paste(floor(s$xy$x_m / 5e4), floor(s$xy$y_m / 5e4))
  ref <- tapply(s$fit$scores[, 1], key, stats::median)
  got <- r$data$value
  names(got) <- paste(r$data$xmin / 5e4, r$data$ymin / 5e4)
  expect_equal(got[names(ref)], ref[names(ref)], ignore_attr = TRUE)
  expect_equal(sum(r$data$n_records), 300)
  expect_true(all(r$data$xmax - r$data$xmin == 5e4))
  sparse <- pca_coda_map(s$fit, s$xy, cell_size = 50000, min_records = 1000)
  expect_silent(b <- ggplot2::ggplot_build(sparse$plot))
  expect_true(all(is.na(b$plot$data$value)))
  o <- pca_coda_map(s$fit, s$xy, value = "outlier", cell_size = 50000)
  expect_true(all(o$data$value >= 0 & o$data$value <= 1))
})

test_that("a named list of fits gives one panel per fit", {
  a <- make_fit(seed = 1); b <- make_fit(n = 200, seed = 2)
  r <- pca_coda_map(list(soil = a$fit, sediment = b$fit), list(a$xy, b$xy), value = "distance")
  expect_equal(levels(r$data$panel), c("soil", "sediment"))
  expect_equal(as.vector(table(r$data$panel)), c(300, 200))
  expect_match(r$plot$labels$caption, "soil: 300 samples")
  expect_error(pca_coda_map(list(a$fit, b$fit), list(a$xy, b$xy)), "unique, non-empty names")
  expect_error(pca_coda_map(list(soil = a$fit, sediment = b$fit), a$xy), "list of data frames")
})

test_that("bad input is refused with a clear message", {
  s <- make_fit()
  expect_error(pca_coda_map(list(x = 1), s$xy), "pca_coda\\(\\) result")
  expect_error(pca_coda_map(s$fit, s$xy, component = 5), "from 1 to 4")
  expect_error(pca_coda_map(s$fit, s$xy, component = 1.5), "whole number")
  expect_error(pca_coda_map(s$fit, s$xy, cell_size = -1), "positive number")
  expect_error(pca_coda_map(s$fit, s$xy[, c("record_id", "x_m")]), "x_m and y_m")
  bad <- s$xy; bad$x_m[3] <- NA
  expect_error(pca_coda_map(s$fit, bad), "finite")
})

test_that("score colour limits are symmetric and user limits are respected", {
  s <- make_fit()
  r <- pca_coda_map(s$fit, s$xy)
  lim <- r$plot$scales$get_scales("colour")$get_limits()
  expect_equal(lim[1], -lim[2])
  r2 <- pca_coda_map(s$fit, s$xy, limits = c(-1, 1))
  expect_equal(r2$plot$scales$get_scales("colour")$get_limits(), c(-1, 1))
})

test_that("state borders can be added", {
  skip_if_not_installed("sf")
  skip_if_not_installed("maps")
  s <- make_fit()
  xy <- s$xy; xy$x_m <- xy$x_m - 1.6e6; xy$y_m <- xy$y_m + 2e6   # move into the western US
  r <- pca_coda_map(s$fit, xy, borders = TRUE)
  expect_true(any(vapply(r$plot$layers, function(l) inherits(l$geom, "GeomSf"), logical(1))))
  expect_silent(ggplot2::ggplot_build(r$plot))
})

test_that("record ID matching refuses ambiguous or missing keys", {
  s <- make_fit()
  duplicate <- rbind(transform(s$xy[1, ], x_m = -999999), s$xy)
  expect_error(pca_coda_map(s$fit, duplicate), "coords record_id.*unique")
  for (id in c(NA_character_, "", " ")) {
    bad <- s$xy; bad$record_id[1] <- id
    expect_error(pca_coda_map(s$fit, bad), "coords record_id.*non-missing, non-empty")
  }
  for (id in c(NA_character_, "", " ", rownames(s$x)[2])) {
    x <- s$x; rownames(x)[1] <- id
    fit <- pca_coda(x, method = "classical")
    expect_error(pca_coda_map(fit, s$xy), "fit row names.*non-missing, non-empty and unique")
  }
})

test_that("only unused coordinate rows may lack locations", {
  s <- make_fit()
  extra <- rbind(s$xy, data.frame(record_id = "unused", x_m = NA_real_, y_m = NA_real_))
  expect_equal(pca_coda_map(s$fit, extra)$data, pca_coda_map(s$fit, s$xy)$data)
  bad <- s$xy; bad$x_m[1] <- NA_real_
  expect_error(pca_coda_map(s$fit, bad), "finite numeric")
  bad <- s$xy; bad$x_m <- as.character(bad$x_m)
  expect_error(pca_coda_map(s$fit, bad), "finite numeric")
})

test_that("component captions keep the positive and negative ends separate", {
  set.seed(74)
  z <- rnorm(200, sd = 3)
  x <- cbind(E1 = exp(z), matrix(exp(rnorm(800, sd = 0.1)), 200, 4))
  colnames(x) <- paste0("E", 1:5)
  fit <- pca_coda(x, method = "classical")
  expect_gt(fit$loadings["E1", 1], 0)
  expect_true(all(fit$loadings[-1, 1] < 0))
  xy <- data.frame(x_m = seq_len(200), y_m = 0)
  caption <- pca_coda_map(fit, xy)$plot$labels$caption
  expect_match(caption, "high: E1; low: E2, E5, E4, E3$")
  caption1 <- pca_coda_map(fit, xy, n_labels = 1)$plot$labels$caption
  expect_match(caption1, "high: E1; low: E2$")
  expect_false(grepl("high:", pca_coda_map(fit, xy, n_labels = 0)$plot$labels$caption))
  expect_error(pca_coda_map(fit, xy, n_labels = 1.5), "whole number")
  expect_error(pca_coda_map(fit, xy, n_labels = Inf), "whole number")
})

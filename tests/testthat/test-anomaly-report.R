skip_if_not_installed("robustbase")
skip_if_not_installed("sf")

ar_setup <- function() {
  set.seed(5)
  n <- 3000
  xy <- data.frame(record_id = sprintf("r%04d", 1:n), x_m = stats::runif(n, 0, 2e5), y_m = stats::runif(n, 0, 2e5))
  xy$job <- sample(paste0("J", (seq_len(n) - 1) %/% 30))                # 100 batches of 30, scattered in space
  east <- xy$x_m / 2e5
  x <- cbind(W = exp(stats::rnorm(n, 0, 0.3) + east), Fe = exp(stats::rnorm(n, 0, 0.3) + east),
             Ti = exp(stats::rnorm(n)), K = exp(stats::rnorm(n)), Na = exp(stats::rnorm(n)))
  ore <- which((xy$x_m - 5e4)^2 + (xy$y_m - 5e4)^2 < 1.5e4^2)           # a real cluster: many batches
  x[ore, "W"] <- x[ore, "W"] * 12
  lone <- which.max(-((xy$x_m - 1.6e5)^2 + (xy$y_m - 1.6e5)^2))         # one isolated spike
  x[lone, "W"] <- x[lone, "W"] * 40                                     # one isolated spike
  hot <- which(xy$job == "J7" & !seq_len(n) %in% ore)
  x[hot, "W"] <- x[hot, "W"] * 6                                         # a batch running high
  rownames(x) <- xy$record_id
  sites <- data.frame(x_m = c(5e4, 1.5e5), y_m = c(5e4, 1.8e5), commodity = c("Tungsten", "Gold"), name = c("W mine", "Au mine"))
  geol <- sf::st_sf(unit = c("west", "east"), geometry = sf::st_sfc(
    sf::st_polygon(list(rbind(c(0, 0), c(1e5, 0), c(1e5, 2e5), c(0, 2e5), c(0, 0)))),
    sf::st_polygon(list(rbind(c(1e5, 0), c(2e5, 0), c(2e5, 2e5), c(1e5, 2e5), c(1e5, 0))))), crs = "EPSG:5070")
  list(fit = pca_coda(x), xy = xy, ore = ore, lone = lone, hot = hot, sites = sites, geol = geol, x = x)
}

test_that("anomaly_report separates a real cluster, an isolated spike and a hot batch", {
  z <- ar_setup()
  r <- anomaly_report(z$fit, z$xy, element = "W", n_components = 1, batch = "job", neighbour_radius = 6000,
                      batch_cell = 50000, site_distances = c(5000, 20000),
                      sites = z$sites, site_patterns = c(W = "Tungsten"), geology = z$geol, geology_col = "unit",
                      concentration = z$x, crs = "EPSG:5070", n_perm = 20)
  expect_s3_class(r, "geocensor_anomaly_report")
  a <- r$anomalies
  ore_ids <- rownames(z$x)[z$ore]; lone_id <- rownames(z$x)[z$lone]; hot_ids <- rownames(z$x)[z$hot]
  expect_gt(mean(a$status[a$record_id %in% ore_ids] == "supported"), 0.8)
  expect_true(a$status[a$record_id == lone_id] %in% c("isolated", "unverifiable"))
  hot_rows <- a[a$record_id %in% hot_ids, ]
  expect_gt(nrow(hot_rows), 0)
  expect_gt(mean(hot_rows$status == "possible batch artefact"), 0.5)
  expect_true(all(hot_rows$batch_offset_ratio > 2, na.rm = TRUE))
  e <- r$elements
  expect_gt(e$enrichment_20km, 3)
  expect_true(all(c("auc_residual", "auc_raw", "matching_sites") %in% names(e)))
  expect_equal(e$matching_sites, 1L)
  expect_equal(min(a$km_to_matching_site[a$record_id %in% ore_ids]), min(a$km_to_matching_site), tolerance = 1e-6)
  expect_true(r$batch_test$excess > 0)
  g <- r$geology
  expect_identical(g$unit[1], "west")                                    # the cluster is in the west unit
  expect_output(print(r), "Anomaly report")
  d <- file.path(tempdir(), "ar_test"); f <- write_anomaly_report(r, d, borders = FALSE)
  expect_true(all(file.exists(file.path(d, c("anomalies.csv", "element_summary.csv", "batch_test.csv",
                                              "geology_summary.csv", "map_W.png", "report.html")))))
  expect_match(paste(readLines(file.path(d, "report.html")), collapse = ""), "Summary by element")
})

test_that("anomaly_report works without batches, sites or geology", {
  z <- ar_setup()
  r <- anomaly_report(z$fit, z$xy, element = "W", n_components = 1, crs = "EPSG:5070")
  expect_null(r$batch_test); expect_null(r$geology)
  expect_false(any(r$anomalies$status == "possible batch artefact"))
  expect_error(anomaly_report(z$fit, z$xy, element = "W", batch = "lab"), "batch must name")
  expect_error(anomaly_report(z$fit, z$xy, element = "W", sites = data.frame(x = 1)), "sites needs")
  expect_error(anomaly_report(z$fit, z$xy, element = "W", geology = z$geol), "geology must")
})

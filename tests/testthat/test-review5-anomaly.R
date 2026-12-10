# Regression cases for the round-5 review of anomaly_report().
skip_if_not_installed("robustbase")
skip_if_not_installed("sf")

r5_blocks <- function(seed = 12, n = 3000, na_ore = FALSE) {
  set.seed(seed)
  xy <- data.frame(record_id = sprintf("r%04d", 1:n), x_m = stats::runif(n, 0, 2e5), y_m = stats::runif(n, 0, 2e5))
  xy$job <- paste0("J", floor(xy$x_m / 2e4), "_", floor(xy$y_m / 2e4))   # one batch per 20 km block
  east <- xy$x_m / 2e5
  X <- cbind(W = exp(stats::rnorm(n, 0, 0.3) + east), Fe = exp(stats::rnorm(n, 0, 0.3) + east),
             Ti = exp(stats::rnorm(n)), K = exp(stats::rnorm(n)), Na = exp(stats::rnorm(n)))
  ore <- which((xy$x_m - 5e4)^2 + (xy$y_m - 5e4)^2 < 8000^2)            # a real deposit inside one block
  X[ore, "W"] <- X[ore, "W"] * 15; rownames(X) <- xy$record_id
  list(xy = xy, X = X, ore = ore, fit = pca_coda(X))
}

test_that("R5-A1: a real cluster sampled by one batch is not called a batch artefact without a comparison", {
  z <- r5_blocks()
  r <- anomaly_report(z$fit, z$xy, element = "W", n_components = 1, batch = "job", crs = "EPSG:5070", n_perm = 5)
  a <- r$anomalies[r$anomalies$record_id %in% z$xy$record_id[z$ore], ]
  expect_gt(nrow(a), 0)
  art <- a$status == "possible batch artefact"
  # every artefact label now rests on a comparison: an offset against other batches,
  # or at least one other-batch sample nearby that does not agree
  expect_true(all(!is.na(a$batch_offset_ratio[art]) | a$n_other_batch_neighbours[art] > 0))
  expect_true(all(a$status[a$n_other_batch_neighbours == 0 & is.na(a$batch_offset_ratio)] == "unverifiable"))
})

test_that("R5-A2: missing batch IDs never form a pseudo-batch or count as independent support", {
  z <- r5_blocks()
  xy <- z$xy; set.seed(2); xy$job[c(z$ore, sample(setdiff(seq_len(nrow(xy)), z$ore), 200))] <- NA
  r <- anomaly_report(z$fit, xy, element = "W", n_components = 1, batch = "job", crs = "EPSG:5070", n_perm = 5)
  a <- r$anomalies
  expect_false(any(a$batch == "unknown", na.rm = TRUE))
  unk <- is.na(xy$job[match(a$record_id, xy$record_id)])
  expect_true(all(a$batch_anomalies[unk] == 1L))   # each unknown is its own batch of one
  expect_false(any(a$status[unk] == "possible batch artefact"))
})

test_that("R5-A3: the permutation p-value is never 0", {
  z <- r5_blocks()
  r <- anomaly_report(z$fit, z$xy, element = "W", n_components = 1, batch = "job", batch_cell = 40000,
                      crs = "EPSG:5070", n_perm = 9)
  expect_gte(r$batch_test$p_value, 1 / 10)
  expect_equal(r$batch_test$p_value * 10, round(r$batch_test$p_value * 10))
})

test_that("R5-A4: the default commodity pattern is the whole symbol, and a miss is reported", {
  z <- r5_blocks()
  X <- z$X; colnames(X)[1] <- "Co"
  sites <- data.frame(x_m = c(5e4, 1e5, 1.5e5, 1.9e5), y_m = c(5e4, 1e5, 1.5e5, 1.9e5),
                      commodity = c("Copper", "Coal", "Stone, Crushed/Broken", "Co, Ni"))
  r <- anomaly_report(pca_coda(X), z$xy, element = "Co", n_components = 1, sites = sites, crs = "EPSG:5070")
  expect_equal(r$elements$matching_sites, 1L)
  expect_identical(unname(r$settings$site_patterns), "\\bCo\\b")
  expect_warning(anomaly_report(pca_coda(X), z$xy, element = "Co", n_components = 1, crs = "EPSG:5070",
                                sites = sites[1:3, ]), "no site's commodity matches")
  r2 <- anomaly_report(pca_coda(X), z$xy, element = "Co", n_components = 1, crs = "EPSG:5070",
                       sites = sites, site_patterns = c(Co = "Cobalt|Co,"))
  expect_equal(r2$elements$matching_sites, 1L)
})

test_that("R5-A5: residuals are aligned to records by ID", {
  z <- r5_blocks(n = 1500)
  shuffled <- z$xy[sample(nrow(z$xy)), ]
  a1 <- anomaly_report(z$fit, z$xy, element = "W", n_components = 1, crs = "EPSG:5070")$anomalies
  a2 <- anomaly_report(z$fit, shuffled, element = "W", n_components = 1, crs = "EPSG:5070")$anomalies
  expect_identical(a1$record_id, a2$record_id)
  m <- pca_coda_map(z$fit, z$xy, value = "residual", element = "W", n_components = 1)$data
  expect_equal(a1$ratio, signif(m$value[match(a1$record_id, m$record_id)], 4))
})

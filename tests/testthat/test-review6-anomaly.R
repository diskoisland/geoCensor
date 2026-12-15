# Regressions from the external review of 1.3.1.9002 (30 November 2026), A1-A4,
# rebuilt from the reviewer's reproductions (evidence/anomaly_review/).

skip_if_not_installed("sf")

r6_quiet <- function(n = 80L, seed = 715) {
  set.seed(seed)
  X <- matrix(exp(stats::rnorm(n * 5, sd = 0.05)), n, 5,
              dimnames = list(sprintf("r%03d", 1:n), c("Ag", "Cd", "As", "Cu", "Fe")))
  list(X = X, fit = pca_coda(X, method = "classical"),
       coords = data.frame(record_id = rownames(X), x_m = seq_len(n) * 20000, y_m = 0))
}

test_that("A1: a quiet element returns zero-row tables instead of stopping", {
  d <- r6_quiet()
  res <- pca_coda_map(d$fit, d$coords, value = "residual", element = "Ag", n_components = 1)$data
  expect_lt(max(res$value), 4)
  a <- anomaly_report(d$fit, d$coords, "Ag", n_components = 1, crs = 5070)
  expect_equal(nrow(a$anomalies), 0L)
  expect_identical(a$elements$anomalies, 0L)
  expect_identical(a$elements$supported, 0L)
  expect_true(all(c("record_id", "ratio", "status", "batch") %in% names(a$anomalies)))
  # with batch, sites and geology, through the writer
  co <- d$coords; co$job <- rep(c("J1", "J2"), length.out = nrow(co))
  sites <- data.frame(x_m = c(10000, 500000), y_m = 0, commodity = c("Silver", "Gold"), name = c("s1", "s2"))
  sq <- sf::st_sf(unit = c("A", "B"), geometry = sf::st_sfc(
    sf::st_polygon(list(rbind(c(-1, -1), c(8e5, -1), c(8e5, 1), c(-1, 1), c(-1, -1)))) ,
    sf::st_polygon(list(rbind(c(8e5, -1), c(2e6, -1), c(2e6, 1), c(8e5, 1), c(8e5, -1)))), crs = 5070))
  a2 <- suppressWarnings(anomaly_report(d$fit, co, c("Ag", "Cd"), n_components = 1, crs = 5070, batch = "job", n_perm = 5,
                       sites = sites, site_patterns = c(Ag = "Silver", Cd = "Cadmium"),
                       geology = sq, geology_col = "unit", min_unit_samples = 1))
  expect_equal(nrow(a2$anomalies), 0L)
  expect_equal(a2$elements$anomalies, c(0L, 0L))
  expect_equal(a2$elements$pct_anomalies_within_2km, c(NA_real_, NA_real_))
  expect_equal(nrow(a2$batch_test), 2L)
  out <- file.path(tempfile("a1-"), "rep")
  files <- write_anomaly_report(a2, out, borders = FALSE)
  expect_true(file.exists(file.path(out, "report.html")))
  expect_true(all(file.exists(file.path(out, c("map_Ag.png", "map_Cd.png")))))
  # quiet + non-quiet together
  X <- d$X; X[1:3, "Cd"] <- X[1:3, "Cd"] * 50
  f <- pca_coda(X, method = "classical")
  a3 <- anomaly_report(f, co, c("Ag", "Cd"), n_components = 0, crs = 5070, batch = "job", n_perm = 5)
  expect_equal(a3$elements$element, c("Ag", "Cd"))
  expect_true(all(a3$anomalies$element == "Cd"))
  expect_gt(nrow(a3$anomalies), 0L)
  # empty site table does not stop the report
  a4 <- suppressWarnings(anomaly_report(f, co, "Cd", n_components = 0, crs = 5070,
                                        sites = data.frame(x_m = numeric(), y_m = numeric(), commodity = character())))
  expect_true(all(is.na(a4$anomalies$km_to_any_site)))
  expect_identical(a4$elements$matching_sites, 0L)
})

test_that("A2: batch offsets compare within cells, so the mix of cells sampled cannot create an offset", {
  set.seed(730)
  g <- data.frame(cell = c("low", rep("low", 100), rep("high", 100), "high"),
                  batch = c("A", rep("B", 100), rep("A", 100), "B"))
  n <- nrow(g)
  logAg <- ifelse(g$cell == "high", 5, 0) + ifelse(g$batch == "B", 0.1, 0)   # B higher in BOTH cells
  X <- cbind(Ag = exp(logAg), matrix(exp(stats::rnorm(n * 4, sd = 0.005)), n, 4))
  colnames(X) <- c("Ag", "Cd", "As", "Cu", "Fe"); rownames(X) <- sprintf("r%03d", 1:n)
  xy <- data.frame(record_id = rownames(X), job = g$batch, x_m = ifelse(g$cell == "low", 1000, 21000), y_m = 1000)
  xy$x_m[n] <- 39000; xy$y_m[n] <- 19000
  fit <- pca_coda(X, method = "classical")
  a <- anomaly_report(fit, xy, "Ag", n_components = 0, batch = "job", batch_cell = 20000,
                      neighbour_radius = 5000, n_perm = 5, crs = 5070)
  r <- a$residuals$log_residual[match(rownames(X), a$residuals$record_id)]
  within <- sapply(c("low", "high"), function(cl)
    exp(stats::median(r[g$cell == cl & g$batch == "A"]) - stats::median(r[g$cell == cl & g$batch == "B"])))
  expect_true(all(within < 1))                                   # A below B in both cells
  # 1.3.1.9002 returned 50.4 here from pooled medians. Each cell has a single
  # sample of the minority batch, so no within-cell comparison is adequate:
  # the offset is not assessed (NA) and nothing is flagged.
  offA <- unique(a$anomalies$batch_offset_ratio[a$anomalies$batch == "A"])
  expect_length(offA, 1L); expect_true(is.na(offA))
  expect_true(all(a$anomalies$batch_offset_cells[a$anomalies$batch == "A"] == 0L))
  expect_false(any(a$anomalies$status == "possible batch artefact"))
  expect_false(any(a$anomalies$batch_flag))
  # With adequate overlap (10 minority samples per cell) the within-cell
  # contrast is recovered: A is below B, so its offset ratio is below 1.
  g2 <- g; g2$batch[2:11] <- "A"; g2$batch[102:111] <- "B"
  logAg2 <- ifelse(g2$cell == "high", 5, 0) + ifelse(g2$batch == "B", 0.1, 0)
  X2 <- X; X2[, "Ag"] <- exp(logAg2)
  xy3 <- xy; xy3$job <- g2$batch
  fit2 <- pca_coda(X2, method = "classical")
  a2 <- anomaly_report(fit2, xy3, "Ag", n_components = 0, batch = "job", batch_cell = 20000,
                       neighbour_radius = 5000, n_perm = 5, crs = 5070)
  offA2 <- unique(a2$anomalies$batch_offset_ratio[a2$anomalies$batch == "A"])
  expect_length(offA2, 1L); expect_lt(offA2, 1)
  expect_true(all(a2$anomalies$batch_offset_cells[a2$anomalies$batch == "A"] == 2L))
  offB2 <- unique(a2$anomalies$batch_offset_ratio[a2$anomalies$batch == "B"])
  expect_equal(offB2, 1 / offA2, tolerance = 0.05)
  expect_false(any(a2$anomalies$status == "possible batch artefact"))
  # a batch sharing no cell with another known batch is not assessed
  xy2 <- xy; xy2$job[g$cell == "low"] <- "C"; xy2$job[g$cell == "high"] <- "D"
  b <- anomaly_report(fit, xy2, "Ag", n_components = 0, batch = "job", batch_cell = 20000,
                      neighbour_radius = 5000, n_perm = 5, crs = 5070)
  expect_true(all(is.na(b$anomalies$batch_offset_ratio)))
  expect_true(all(b$anomalies$batch_offset_cells == 0L))
  expect_false(b$batch_test$assessed)                             # no cell holds two known batches
  expect_true(is.na(b$batch_test$p_value))
  expect_match(a$settings$batch_offset_rule, "within-cell|cells with")
})

test_that("A3: unknown or blank batch IDs are missing and give no other-batch support either way", {
  set.seed(716)
  n <- 100L
  X <- matrix(exp(stats::rnorm(n * 5, sd = 0.05)), n, 5,
              dimnames = list(sprintf("r%03d", 1:n), c("Ag", "Cd", "As", "Cu", "Fe")))
  X[1:2, "Ag"] <- X[1:2, "Ag"] * 100
  f <- pca_coda(X, method = "classical")
  co <- data.frame(record_id = rownames(X), x_m = c(0, 100, seq(1e6, length.out = n - 2, by = 2e4)),
                   y_m = 0, job = rep("B", n))
  for (bad in list(NA_character_, "", "  ")) {
    co$job[1] <- bad
    a <- anomaly_report(f, co, "Ag", n_components = 0, batch = "job", crs = 5070, n_perm = 5)
    a <- a[["anomalies"]][order(a[["anomalies"]]$record_id), ]
    expect_equal(a$record_id, c("r001", "r002"))
    expect_true(is.na(a$batch[1]) || grepl("^<unknown>", a$batch[1]))
    expect_equal(a$n_other_batch_neighbours, c(0L, 0L))        # neither side can claim an other-batch neighbour
    expect_equal(a$status, c("unverifiable", "unverifiable"))
    expect_equal(a$n_neighbours, c(1L, 1L))                     # spatial proximity is still reported
    expect_equal(a$neighbours_anomalous, c(1L, 1L))
  }
  co$job[1] <- "A"                                              # two known, different batches: supported
  a <- anomaly_report(f, co, "Ag", n_components = 0, batch = "job", crs = 5070, n_perm = 5)
  expect_equal(sort(a$anomalies$status), c("supported", "supported"))
  co$job[1] <- "B"                                              # same batch: no other-batch neighbour
  a <- anomaly_report(f, co, "Ag", n_components = 0, batch = "job", crs = 5070, n_perm = 5)
  expect_equal(unique(a$anomalies$n_other_batch_neighbours), 0L)
})

test_that("A4: the rendered report describes clr-relative reconstruction and the batch/location caveat", {
  d <- r6_quiet()
  X <- d$X; X[1:3, "Ag"] <- X[1:3, "Ag"] * 50
  f <- pca_coda(X, method = "classical")
  co <- d$coords; co$job <- rep(c("J1", "J2"), length.out = nrow(co))
  a <- anomaly_report(f, co, "Ag", n_components = 1, crs = 5070, batch = "job", n_perm = 7, seed = 3)
  out <- file.path(tempfile("a4-"), "rep")
  write_anomaly_report(a, out, borders = FALSE)
  html <- paste(readLines(file.path(out, "report.html")), collapse = " ")
  expect_false(grepl("other elements predict", html, fixed = TRUE))
  expect_match(html, "relative to the sample's own composition")
  expect_match(html, "batch <i>or</i> location within the cell")
  expect_match(html, "7 permutations, seed 3")
  expect_output(print(a), "clr-relative")
  expect_output(print(a), "batch or location")
  # provenance
  s <- a$settings
  expect_identical(s$n_perm, 7); expect_identical(s$seed, 3)
  expect_identical(s$min_unit_samples, 30L)
  expect_true(is.character(s$geoCensor_version))
  expect_identical(s$n_sites, 0L)
  expect_error(anomaly_report(f, co, "Ag", n_components = 1, crs = 5070, n_perm = 0), "n_perm")
  # AUC eligibility is reported and shared between residual and raw
  sites <- data.frame(x_m = c(20000, 40000), y_m = 0, commodity = "Silver")
  conc <- X; conc[5, "Ag"] <- NA
  b <- anomaly_report(f, co, "Ag", n_components = 1, crs = 5070, sites = sites, site_patterns = c(Ag = "Silver"),
                      concentration = conc)
  expect_identical(b$elements$auc_records, nrow(X) - 1L)
})

test_that("Hardening: lowered fractions keep a floor; named weights need row names", {
  set.seed(5)
  n <- 60; x <- outer(stats::runif(n, 5, 10), c(1, 1.5, 2, 2.5))   # exact rank one: perfect fit possible
  dimnames(x) <- list(sprintf("r%02d", 1:n), paste0("E", 1:4))
  inp <- structure(list(x = x, s = 0.1 * x, status = matrix("exact", n, 4, dimnames = dimnames(x)),
                        mdl = stats::setNames(rep(1e-6, 4), colnames(x)),
                        error_fraction = stats::setNames(rep(0.1, 4), colnames(x))), class = "geocensor_pmf_inputs")
  tu <- pmf_tune_uncertainty(inp, p = 1, n_iter = 2, inflate_only = FALSE, n_starts = 1, robust = FALSE, max_iter = 500)
  expect_true(all(tu$inputs$error_fraction >= 0.01))
  expect_no_error(pmf_tune_uncertainty(tu$inputs, p = 1, n_iter = 1, inflate_only = FALSE, n_starts = 1, robust = FALSE, max_iter = 50))
  expect_error(pmf_tune_uncertainty(inp, p = 1, inflate_only = FALSE, min_error_fraction = 0), "min_error_fraction")
  w <- stats::setNames(rep(1, n), rownames(x))
  expect_error(pmf(unname(x), 0.1 * unname(x), p = 1, n_starts = 1, max_iter = 20, weights = w), "no row names")
})

# Many detections in one exploration cluster, plus widely spaced nondetects.
# A weighted fit remains finite, but its raw record count conceals information loss.
review_cluster_sample <- function() {
  tibble::tibble(lab_id = as.character(seq_len(150)),
    x = c(rep(0, 50), seq(100, 10000, by = 100)), y = 0,
    detected_val = c(seq(0.5, 1.5, length.out = 50), rep(NA_real_, 100)),
    left_cen = c(rep(FALSE, 50), rep(TRUE, 100)),
    left_limit = c(rep(NA_real_, 50), rep(0.5, 100)),
    right_cen = FALSE, right_limit = NA_real_,
    project = c(rep("exploration", 50), rep("regional", 100)))
}

test_that("a finite clustered fit retains multiple independent review reasons", {
  x <- review_cluster_sample()
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 2, project_col = "project")
  expect_true(all(is.finite(out$geomean)))
  expect_true(all(out$review_low_weighted_exact))
  expect_true(all(out$review_exact_weight_loss))
  expect_true(all(out$review_clustered_exact))
  expect_true(all(out$review_project_concentration))
  expect_true(all(out$review_reporting_limits))
  expect_true(all(out$review_unweighted_shift))
  expect_false(any(out$review_grid_sensitivity))
  expect_equal(out$weighted_exact_retention, rep((1 / 101) / (1 / 3), 2))
  expect_equal(out$dominant_exact_project, rep("exploration", 2))
  expect_equal(out$dominant_project_dense_exact_fraction_mean, rep(1, 2))
  expect_equal(out$declustering_review_status, rep("review_declustering", 2))
  for (reason in c("review_clustered_exact", "review_exact_weight_loss", "review_reporting_limits")) {
    expect_true(all(grepl(reason, out$declustering_review_reasons, fixed = TRUE)))
  }
  expect_true(all(is.na(out$ci_low) & is.na(out$ci_high)))
  expect_equal(nrow(x), 150)
  # Added checks do not alter the weighted estimator or its observations.
  x$w <- cell_declustering_weights(x, "x", "y", 20, 2)
  expect_equal(out$geomean[1], fit_cen_lognorm(x, weight_col = "w")$geomean)
})

test_that("missing projects and a single width are explicitly unassessed", {
  x <- review_cluster_sample()
  out <- declustering_sensitivity(x, 20, "x", "y", 1)
  expect_true(is.na(out$review_project_concentration))
  expect_true(is.na(out$review_grid_sensitivity))
  expect_match(out$declustering_review_reasons, "review_project_concentration:not_assessed", fixed = TRUE)
  expect_match(out$declustering_review_reasons, "review_grid_sensitivity:not_assessed", fixed = TRUE)
  absent <- declustering_sensitivity(x, 20, "x", "y", 1, project_col = "absent")
  expect_equal(absent$project_context_status, "column_absent")
  x$project[] <- NA_character_
  missing <- declustering_sensitivity(x, 20, "x", "y", 1, project_col = "project")
  expect_true(is.na(missing$review_project_concentration))
  expect_true(is.na(missing$dominant_exact_project))
  expect_equal(missing$n_exact_project_missing, 50)
})

test_that("partial project labels retain positive evidence without inventing a project", {
  x <- review_cluster_sample()
  x$project[1:5] <- NA_character_
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project")
  expect_true(all(out$review_project_concentration))
  expect_equal(out$dominant_project_exact_fraction, rep(.9, 2))
  x$project[6:30] <- ""
  partial <- declustering_sensitivity(x, 20, "x", "y", 1, project_col = "project")
  expect_true(is.na(partial$review_project_concentration))
  expect_match(partial$declustering_review_reasons, "review_project_concentration:not_assessed", fixed = TRUE)
})

test_that("uniform density with complete context can clear every check", {
  x <- review_cluster_sample()[1:20, ]
  x$x <- seq(0, 1900, by = 100)
  x$detected_val <- seq(1, 3, length.out = 20)
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 2, project_col = "project")
  expect_equal(out$declustering_review_status, rep("no_configured_flags", 2))
  expect_equal(out$declustering_review_reasons, rep("", 2))
  expect_equal(out$dense_exact_enrichment, rep(1, 2))
  expect_false(any(out$review_clustered_exact | out$review_project_concentration))
  expect_equal(out$left_weight_above_geomean, rep(0, 2))
  expect_true(all(is.na(out$weighted_median_left_limit)))
  one <- declustering_sensitivity(x, 20, "x", "y", 1, project_col = "project")
  expect_equal(one$declustering_review_status, "review_incomplete")
  expect_equal(one$declustering_review_reasons, "review_grid_sensitivity:not_assessed")
})

test_that("unavailable fits and missing coordinates remain distinct from finite review", {
  x <- review_cluster_sample()
  x$left_cen[] <- TRUE; x$left_limit[] <- 2
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project")
  expect_true(all(is.na(out$geomean)))
  expect_equal(out$declustering_review_status, rep("estimate_unavailable", 2))
  expect_true(all(is.na(out$dense_exact_fraction_mean)))
  expect_match(out$declustering_review_reasons[1], "review_reporting_limits:not_assessed", fixed = TRUE)
  x$x[] <- NA_real_
  empty <- declustering_sensitivity(x, 20, "x", "y", 1, project_col = "project")
  expect_equal(empty$n_coordinate_pairs, 0)
  expect_equal(empty$n_total, 0)
  expect_equal(empty$n_excluded, 150)
  expect_true(is.na(empty$weighted_exact_retention))
  expect_equal(empty$declustering_review_status, "estimate_unavailable")
})

test_that("right censoring is not reported as reliance on nondetection limits", {
  x <- review_cluster_sample()
  x$left_cen[] <- FALSE
  x$right_cen[51:150] <- TRUE; x$right_limit[51:150] <- 2
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project")
  expect_true(all(is.finite(out$geomean)))
  expect_equal(out$weighted_left_fraction, rep(0, 2))
  expect_equal(out$left_weight_above_geomean, rep(0, 2))
  expect_equal(out$left_weight_far_above_geomean, rep(0, 2))
  expect_false(any(out$review_reporting_limits))
})

test_that("high censoring alone does not imply deep reporting-limit extrapolation", {
  x <- review_cluster_sample()
  # These limits are above the tightly grouped detects, unlike the lower limits
  # in the cluster fixture. The finite centre is not an order of magnitude below them.
  x$left_limit[x$left_cen] <- 2
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project")
  expect_true(all(out$weighted_left_fraction > .99))
  expect_true(all(out$left_weight_above_geomean > .99))
  expect_equal(out$left_weight_far_above_geomean, rep(0, 2))
  expect_false(any(out$review_reporting_limits))
  expect_true(all(out$review_exact_weight_loss))
  expect_true(all(out$review_clustered_exact))
})

test_that("scale spread and baseline shift are separate and order independent", {
  x <- review_cluster_sample()
  a <- declustering_sensitivity(x, c(20, 40, 20000), "x", "y", 1, project_col = "project")
  b <- declustering_sensitivity(x, c(20000, 20, 40, 20), "x", "y", 1, project_col = "project")
  expect_true(all(a$review_grid_sensitivity))
  expect_true(a$review_unweighted_shift[1])
  expect_false(a$review_unweighted_shift[3])
  expect_equal(a$geomean[3], a$unweighted_geomean[3])
  expect_lt(a$weighted_to_unweighted_geomean[1], 1)
  expect_equal(a$grid_geomean_ratio, b$grid_geomean_ratio[1:3])
  expect_equal(a$n_finite_cell_sizes, rep(3L, 3))
  expect_equal(a$unweighted_weighted_geomean_ratio, b$unweighted_weighted_geomean_ratio[c(2, 3, 1)])
  shifted <- x; shifted$x <- shifted$x + 1e5; shifted$y <- shifted$y - 300
  c <- declustering_sensitivity(shifted, c(20, 40, 20000), "x", "y", 1, project_col = "project")
  expect_equal(a, c)
})

test_that("batch review joins only requested project context and keeps legacy statuses", {
  x <- review_cluster_sample()
  chem <- tibble::tibble(lab_id = x$lab_id, species = "Ag", unit = "ppm",
    qvalue = ifelse(x$left_cen, "-0.5", as.character(x$detected_val)))
  md <- x[c("lab_id", "x", "y", "project")]
  a <- analyze_elements(chem, main_df = md, cell_sizes = c(20, 40), x_col = "x", y_col = "y", n_offsets = 1)
  b <- analyze_elements(chem, main_df = md, cell_sizes = c(20, 40), x_col = "x", y_col = "y", n_offsets = 1,
    declustering_project_col = "project")
  expect_equal(a$estimates, b$estimates)
  expect_equal(a$declustering$geomean, b$declustering$geomean)
  expect_true(all(is.na(a$declustering$review_project_concentration)))
  expect_true(all(b$declustering$review_project_concentration))
  expect_equal(b$estimates$review_status, "counts_above_review_thresholds")
  expect_equal(b$declustering$declustering_review_status, rep("review_declustering", 2))
  relaxed <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project",
    review_thresholds = list(min_weighted_exact_fraction = 0, min_exact_weight_retention = 0))
  expect_equal(relaxed$geomean, declustering_sensitivity(x, c(20, 40), "x", "y", 1)$geomean)
  expect_false(any(relaxed$review_low_weighted_exact | relaxed$review_exact_weight_loss))
  expect_error(analyze_elements(chem, declustering_review_thresholds = list(unknown = .2)), "known")
  expect_error(declustering_sensitivity(x, 20, "x", "y", review_thresholds = list(dense_cell_fraction = 0)), "range")
  expect_error(declustering_sensitivity(x, 20, "x", "y", review_thresholds = list(max_grid_geomean_ratio = .5)), "range")
})

test_that("tied dense cells share diagnostic membership without selecting both fully", {
  x <- review_cluster_sample()[c(1:40, 51:60), ]
  x$x <- c(rep(0, 20), rep(1000, 20), seq(2000, 11000, by = 1000))
  # One of twelve cells is selected at 5%. The two equally dense cells each
  # receive half-membership; their uncensored records must not count twice.
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project")
  expect_equal(out$n_occupied_cells_mean, c(12, 12))
  expect_equal(out$dense_record_fraction_mean, c(.4, .4))
  expect_equal(out$dense_exact_fraction_mean, c(.5, .5))
  expect_equal(out$dominant_project_dense_exact_fraction_mean, c(.5, .5))
  expect_false(any(out$review_clustered_exact | out$review_project_concentration))
  reversed <- declustering_sensitivity(x[nrow(x):1, ], c(20, 40),
    "x", "y", 1, project_col = "project")
  columns <- c("dense_record_fraction_mean", "dense_exact_fraction_mean",
    "dense_exact_enrichment", "dominant_project_dense_exact_fraction_mean",
    "review_clustered_exact", "review_project_concentration")
  expect_equal(out[columns], reversed[columns])
})

test_that("an absent optional metadata project column remains explicitly unassessed", {
  x <- review_cluster_sample()
  chem <- tibble::tibble(lab_id = x$lab_id, species = "Ag", unit = "ppm",
    qvalue = ifelse(x$left_cen, "-0.5", as.character(x$detected_val)))
  metadata <- x[c("lab_id", "x", "y")]
  out <- analyze_elements(chem, main_df = metadata, cell_sizes = c(20, 40),
    x_col = "x", y_col = "y", n_offsets = 1, declustering_project_col = "project")
  expect_equal(out$declustering$project_context_status, rep("column_absent", 2))
  expect_true(all(is.na(out$declustering$review_project_concentration)))
  expect_true(all(grepl("review_project_concentration:not_assessed",
    out$declustering$declustering_review_reasons, fixed = TRUE)))
})

test_that("an unattainable enrichment threshold does not clear extreme clustering", {
  x <- data.frame(lab_id = as.character(seq_len(1000)),
    x = c(seq(0, 1000, length.out = 900), seq_len(100) * 100000), y = 0,
    detected_val = c(seq(.5, 1.5, length.out = 900), rep(NA_real_, 100)),
    left_cen = c(rep(FALSE, 900), rep(TRUE, 100)),
    left_limit = c(rep(NA_real_, 900), rep(.5, 100)),
    right_cen = FALSE, right_limit = NA_real_,
    project = c(rep("EXPLOR", 900), rep("NURE", 100)))
  out <- declustering_sensitivity(x, c(5000, 10000, 20000), "x", "y", 1,
    project_col = "project")
  expect_true(all(is.finite(out$geomean)))
  expect_true(all(out$dense_record_fraction_mean > .9))
  expect_equal(out$dense_exact_fraction_mean, rep(1, 3))
  expect_true(all(out$dense_exact_enrichment_max < 1.25))
  expect_true(all(is.na(out$review_clustered_exact)))
  expect_true(all(is.na(out$review_project_concentration)))
  expect_true(all(grepl("review_clustered_exact:not_assessed:enrichment_unattainable",
    out$declustering_review_reasons, fixed = TRUE)))
  expect_true(all(grepl("review_project_concentration:not_assessed:enrichment_unattainable",
    out$declustering_review_reasons, fixed = TRUE)))
  expect_true(all(out$review_exact_weight_loss))
  attainable <- declustering_sensitivity(x, c(5000, 10000, 20000), "x", "y", 1,
    project_col = "project", review_thresholds = list(min_dense_exact_enrichment = 1))
  expect_true(all(attainable$review_clustered_exact))
  expect_true(all(attainable$review_project_concentration))
  expect_equal(out$geomean, attainable$geomean)
})

test_that("single-project dominance is explicit and tied representatives do not decide a flag", {
  x <- review_cluster_sample()
  x$project[1:25] <- "P1"; x$project[26:50] <- "P2"
  x$x[26:50] <- 1000
  out <- declustering_sensitivity(x, c(20, 40), "x", "y", 1, project_col = "project")
  expect_true(all(out$dominant_project_tied))
  expect_equal(out$dominant_project_exact_fraction, c(.5, .5))
  expect_false(any(out$review_project_concentration))
  expect_true(all(out$review_clustered_exact))
  low_threshold <- declustering_sensitivity(x, c(20, 40), "x", "y", 1,
    project_col = "project", review_thresholds = list(min_project_exact_fraction = .4))
  expect_true(all(is.na(low_threshold$review_project_concentration)))
  expect_true(all(grepl("review_project_concentration:not_assessed:tied_dominant_projects",
    low_threshold$declustering_review_reasons, fixed = TRUE)))
  x$project[x$project == "P1"] <- "Z"; x$project[x$project == "P2"] <- "A"
  renamed <- declustering_sensitivity(x, c(20, 40), "x", "y", 1,
    project_col = "project", review_thresholds = list(min_project_exact_fraction = .4))
  expect_equal(low_threshold$review_project_concentration, renamed$review_project_concentration)
})

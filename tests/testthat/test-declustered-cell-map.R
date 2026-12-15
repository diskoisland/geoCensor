test_that("declustered_cell_map draws exactly the occupied cells of one origin", {
  set.seed(7)
  n <- 400
  cohort <- data.frame(record_id = sprintf("r%03d", seq_len(n)),
                       medium = rep(c("soil", "sediment"), each = n / 2),
                       x_m = c(runif(n / 2, 0, 1e5), runif(n / 2, 5e4, 2e5)),
                       y_m = c(runif(n / 2, 0, 1e5), runif(n / 2, 0, 1.5e5)),
                       target_status = sample(c("exact", "left"), n, TRUE, c(0.8, 0.2)))
  cohort$target <- ifelse(cohort$target_status == "exact", exp(rnorm(n, log(0.1), 0.5)), 0.02)
  m <- declustered_cell_map(cohort, cell_size = 20000, origin = 1L)
  expect_s3_class(m$plot, "ggplot")
  expect_identical(names(m$cells), c("medium", "cell_key", "xmin", "xmax", "ymin",
                                     "ymax", "n_records", "n_exact", "n_censored", "n_other", "weight",
                                     "exact_fraction", "geomean", "median"))
  expect_equal(m$cells$n_exact + m$cells$n_censored, m$cells$n_records)
  # every record is counted once and weights sum to one per medium
  expect_equal(sum(m$cells$n_records), n)
  expect_equal(as.vector(tapply(m$cells$weight, m$cells$medium, sum)), c(1, 1))
  # drawn cells match the origin audit of spatial_cell_weights()
  audit <- spatial_cell_weights(cohort, cell_size = 20000)$origin_audit
  drawn <- table(m$cells$medium)
  expect_identical(as.integer(drawn[c("sediment", "soil")]),
                   audit$occupied_parent_cells[audit$origin_id == 1L][order(audit$medium[audit$origin_id == 1L])])
  # cells are squares of the requested size anchored to the origin
  expect_equal(unique(m$cells$xmax - m$cells$xmin), 20000)
  expect_equal(unique(m$cells$ymax - m$cells$ymin), 20000)
  expect_true(all(m$cells$xmin %% 20000 == 0))
  # a shifted origin moves the cell edges by the offset
  origins <- data.frame(dx = c(0, 5000), dy = c(0, 0))
  m2 <- declustered_cell_map(cohort, cell_size = 20000, origin = 2L, grid_origins = origins)
  expect_true(all(m2$cells$xmin %% 20000 == 5000))
  expect_identical(m2$origin$dx, 5000)
  # exact fraction lies in [0, 1] and errors without target_status
  m3 <- declustered_cell_map(cohort, fill = "exact_fraction")
  expect_true(all(m3$cells$exact_fraction >= 0 & m3$cells$exact_fraction <= 1))
  expect_error(declustered_cell_map(cohort[setdiff(names(cohort), "target_status")],
                                    fill = "exact_fraction"), "target_status")
  # supplied weights are used as given
  w <- data.frame(record_id = cohort$record_id, weight = rep(1 / n, n))
  m4 <- declustered_cell_map(cohort, weights = w)
  expect_equal(m4$cells$weight, m4$cells$n_records / n)
  expect_error(declustered_cell_map(cohort, weights = w[-1, ]), "weight")
  expect_error(declustered_cell_map(cohort, origin = 101L), "origin")
  expect_error(declustered_cell_map(cohort, media = "water"), "media")

  # combined media: one panel, records summed, weights rescaled to one
  mc <- declustered_cell_map(cohort, combine_media = TRUE)
  expect_identical(unique(mc$cells$medium), "all media")
  expect_true(mc$combined)
  expect_equal(sum(mc$cells$n_records), n)
  expect_equal(sum(mc$cells$weight), 1)
  expect_identical(sort(unique(mc$cells$cell_key)), sort(unique(m$cells$cell_key)))
  # borders need sf and maps
  skip_if_not_installed("sf"); skip_if_not_installed("maps")
  mb <- declustered_cell_map(cohort, borders = TRUE)
  expect_s3_class(mb$plot, "ggplot")
  expect_true(any(vapply(mb$plot$layers, function(l) inherits(l$geom, "GeomSf"), logical(1))))

  # concentration fills: censored values excluded, equal weights give plain summaries
  w1 <- data.frame(record_id = cohort$record_id, weight = 1)
  mg <- declustered_cell_map(cohort, fill = "geomean", weights = w1, min_records = 1L)
  one <- mg$cells[which.max(mg$cells$n_exact), ]
  inside <- cohort$target_status == "exact" & cohort$medium == one$medium &
    cohort$x_m >= one$xmin & cohort$x_m < one$xmax & cohort$y_m >= one$ymin & cohort$y_m < one$ymax
  expect_equal(one$geomean, exp(mean(log(cohort$target[inside]))))
  expect_equal(one$median, stats::quantile(cohort$target[inside], 0.5, type = 1, names = FALSE))
  expect_true(all(is.na(mg$cells$geomean[mg$cells$n_exact == 0])))
  expect_error(declustered_cell_map(cohort, fill = "geomean", value_col = "nope"), "value_col")
  bad <- cohort; bad$target[1] <- -1
  expect_error(declustered_cell_map(bad, fill = "median"), "positive")
})

cell_map_cohort <- function() {
  data.frame(record_id = letters[1:6], medium = rep(c("soil", "sediment"), each = 3),
             x_m = c(0, 1000, 30000, 0, 1000, 30000), y_m = 0,
             target_status = "exact", target = c(1, 3, 9, 16, 64, 256))
}

test_that("cohort validation applies with computed and supplied weights", {
  cohort <- cell_map_cohort()
  w <- data.frame(record_id = cohort$record_id, weight = 1)
  for (weights in list(NULL, w)) {
    bad <- cohort; bad$x_m[1] <- NA_real_
    expect_error(declustered_cell_map(bad, weights = weights), "finite numeric")
    bad <- cohort; bad$y_m[1] <- Inf
    expect_error(declustered_cell_map(bad, weights = weights), "finite numeric")
    bad <- cohort; bad$x_m <- as.character(bad$x_m)
    expect_error(declustered_cell_map(bad, weights = weights), "finite numeric")
    for (id in c(NA_character_, "", " ", "b")) {
      bad <- cohort; bad$record_id[1] <- id
      expect_error(declustered_cell_map(bad, weights = weights), "cohort record_id.*unique")
    }
    bad <- cohort; bad$medium[1] <- NA_character_
    expect_error(declustered_cell_map(bad, weights = weights), "explicit medium")
  }
  expect_error(declustered_cell_map(cohort, weights = w, cell_size = 0), "positive number")
})

test_that("supplied weights require valid keys and aligned nonnegative values", {
  cohort <- cell_map_cohort()
  w <- data.frame(record_id = cohort$record_id, weight = 1)
  expected <- declustered_cell_map(cohort, weights = w)$cells
  expect_equal(declustered_cell_map(cohort, weights = w[6:1, ])$cells, expected)
  extra <- rbind(w, data.frame(record_id = "unused", weight = 7))
  expect_equal(declustered_cell_map(cohort, weights = extra)$cells, expected)
  expect_error(declustered_cell_map(cohort, weights = rbind(w[1, ], w)), "weights record_id.*unique")
  for (id in c(NA_character_, "", " ")) {
    bad <- w; bad$record_id[1] <- id
    expect_error(declustered_cell_map(cohort, weights = bad), "weights record_id.*unique")
  }
  expect_error(declustered_cell_map(cohort, weights = w[-1, ]), "Every cohort record")
  for (weight in c(-1, Inf, NA_real_, NaN)) {
    bad <- w; bad$weight[1] <- weight
    expect_error(declustered_cell_map(cohort, weights = bad), "finite nonnegative numeric")
  }
  bad <- w; bad$weight <- as.character(bad$weight)
  expect_error(declustered_cell_map(cohort, weights = bad), "finite nonnegative numeric")
  bad <- w; bad$weight <- matrix(1, nrow(w), 2)
  expect_error(declustered_cell_map(cohort, weights = bad), "one finite nonnegative numeric weight per row")
})

test_that("combined and selected media preserve the scale of supplied weights", {
  cohort <- cell_map_cohort()
  origin <- data.frame(dx = 0, dy = 0)
  w <- data.frame(record_id = cohort$record_id, weight = rep(1 / 6, 6))
  combined <- declustered_cell_map(cohort, weights = w, combine_media = TRUE, grid_origins = origin)
  expect_equal(sum(combined$cells$weight), 0.5)
  expect_equal(sum(combined$cells$n_records), 6)
  soil <- declustered_cell_map(cohort, weights = w, media = "soil", grid_origins = origin)
  expect_equal(sum(soil$cells$weight), 0.5)
  default <- declustered_cell_map(cohort, combine_media = TRUE, grid_origins = origin)
  expect_equal(sum(default$cells$weight), 1)
})

test_that("censored records and unavailable statuses have separate counts", {
  cohort <- cell_map_cohort()[rep(1, 8), ]
  cohort$record_id <- letters[1:8]
  cohort$target_status <- c("exact", "left", "right", "missing", "ambiguous",
                            "unresolved", NA_character_, "unknown")
  m <- declustered_cell_map(cohort, fill = "geomean", min_records = 1)
  expect_equal(m$cells$n_records, 8)
  expect_equal(m$cells$n_exact, 1)
  expect_equal(m$cells$n_censored, 2)
  expect_equal(m$cells$n_other, 5)
  expect_equal(m$cells$exact_fraction, 1 / 8)
  expect_equal(m$cells$geomean, cohort$target[1])
  expect_equal(m$cells$n_exact + m$cells$n_censored + m$cells$n_other, m$cells$n_records)
  cohort$target_status <- NULL
  no_status <- declustered_cell_map(cohort)$cells
  expect_true(all(is.na(no_status[c("n_exact", "n_censored", "n_other", "exact_fraction")])))
})

test_that("a cell with zero exact weight has an unavailable concentration summary", {
  cohort <- cell_map_cohort()[rep(1, 3), ]
  cohort$record_id <- letters[1:3]
  cohort$target <- 1:3
  w <- data.frame(record_id = cohort$record_id, weight = 0)
  m <- declustered_cell_map(cohort, weights = w, fill = "geomean")
  expect_equal(m$cells$n_exact, 3)
  expect_identical(m$cells$geomean, NA_real_)
  expect_identical(m$cells$median, NA_real_)
  expect_match(m$plot$labels$caption, "no positive exact weight")
  expect_silent(ggplot2::ggplot_build(m$plot))
})

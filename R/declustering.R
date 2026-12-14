#' Cell-declustering weights for one sampling domain
#'
#' Gives every occupied grid cell the same total weight and shares that weight
#' equally among the records inside it, so densely sampled areas count no more
#' than sparsely sampled ones. The weights are averaged over a regular lattice
#' of grid origins so they don't depend on where the grid happens to start.
#'
#' @param df Data frame of records from one spatial domain.
#' @param x_col,y_col Names of the projected coordinate columns. Longitude and
#'   latitude in degrees must be projected first.
#' @param cell_size Cell width, in the same units as the coordinates.
#' @param n_offsets Number of grid origins along each axis, evenly spaced across
#'   one cell width. The default of 10 gives 100 origins. No random numbers are
#'   used, so the weights are exactly reproducible.
#' @return Numeric weights in the same order as the rows of `df`, summing to
#'   one. Records with missing or non-finite coordinates get zero weight; if no
#'   record has usable coordinates, every weight is zero.
#' @details
#' Run this separately for each sampling medium and each scientifically
#' meaningful domain.
#'
#' The function can't tell what coordinate system the numbers are in, so make
#' sure they come from a suitable projection (for example equal-area, in
#' metres).
#'
#' The grid starts at the smallest x and y in the data, so shifting every
#' coordinate by the same amount leaves the weights unchanged.
#' [spatial_cell_weights()] uses a fixed grid instead.
#'
#' Records at the same location share that location's influence. Nothing is
#' averaged together or removed.
#'
#' The weights describe the cells that contain samples. They say nothing about
#' unsampled ground.
#'
#' Choose the cell size from the sampling spacing and the geology, not to
#' minimise (or maximise) the resulting concentration estimate.
#' [declustering_sensitivity()] shows how results change across cell sizes.
#' The cell-weighting method follows Deutsch (1989). Diggle et al. (2010)
#' discuss preferential sampling, where locations depend on the process
#' being measured; these geometric weights do not fit that sampling model.
#' @references
#' Deutsch, C. V. DECLUS: A FORTRAN 77 Program for Determining Optimum Spatial
#' Declustering Weights. *Computers & Geosciences* 1989, 15 (3), 325-332.
#' \doi{10.1016/0098-3004(89)90043-5}
#'
#' Diggle, P. J.; Menezes, R.; Su, T.-L. Geostatistical Inference under
#' Preferential Sampling. *Journal of the Royal Statistical Society: Series C*
#' 2010, 59 (2), 191-232. \doi{10.1111/j.1467-9876.2009.00701.x}
#'
#' Deutsch, C. V. (2015). Cell Declustering Parameter Selection.
#' \url{https://geostatisticslessons.com/lessons/celldeclustering}
#' @examples
#' # Synthetic projected coordinates in metres, including a sampling cluster.
#' samples <- data.frame(x_m = c(0, 0, 5000, 20000, 40000),
#'                       y_m = c(0, 0, 5000, 0, 10000))
#' w <- cell_declustering_weights(samples, "x_m", "y_m",
#'                                cell_size = 10000, n_offsets = 2)
#' data.frame(samples, weight = w)
#' sum(w)
#' @export
cell_declustering_weights <- function(df, x_col, y_col, cell_size, n_offsets = 10) {
  .cell_declustering_grid(df, x_col, y_col, cell_size, n_offsets)$weights
}

# Shared by cell_declustering_weights() and the review diagnostics, so both use
# exactly the same cells. Passing `exact` also returns the dense-cell summaries,
# computed in the same pass over the grid.
.cell_declustering_grid <- function(df, x_col, y_col, cell_size, n_offsets,
                                    exact = NULL, dense_cell_fraction = 0.05,
                                    project_exact = NULL) {
  if (!all(c(x_col, y_col) %in% names(df))) stop("Missing projected coordinate columns")
  x <- df[[x_col]]
  y <- df[[y_col]]
  if (!is.numeric(x) || !is.numeric(y)) stop("Projected coordinates must be numeric")
  if (!is.numeric(cell_size) || length(cell_size) != 1L ||
      !is.finite(cell_size) || cell_size <= 0) stop("cell_size must be one positive number")
  if (!is.numeric(n_offsets) || length(n_offsets) != 1L ||
      !is.finite(n_offsets) || n_offsets < 1 || n_offsets != floor(n_offsets)) {
    stop("n_offsets must be one positive whole number")
  }
  valid <- is.finite(x) & is.finite(y)
  weights <- numeric(nrow(df))
  empty <- list(weights = weights, n_occupied_cells_mean = 0,
    dense_record_fraction_mean = NA_real_, dense_exact_fraction_mean = NA_real_,
    dense_exact_fraction_min = NA_real_, dense_exact_fraction_max = NA_real_,
    dense_exact_enrichment = NA_real_, dominant_project_dense_exact_fraction_mean = NA_real_)
  if (!any(valid)) return(empty)
  if (!is.null(exact)) exact <- exact[valid]
  if (!is.null(project_exact)) project_exact <- project_exact[valid]
  # Start the grid at the smallest x and y, so shifting every coordinate by the
  # same amount leaves the weights unchanged.
  x <- (x[valid] - min(x[valid])) / cell_size
  y <- (y[valid] - min(y[valid])) / cell_size
  if (any(!is.finite(x)) || any(!is.finite(y)) || any(x > 2^52) || any(y > 2^52)) {
    stop("cell_size is too small relative to the coordinate extent")
  }
  averaged <- numeric(length(x))
  offsets <- (seq_len(n_offsets) - 1) / n_offsets
  occupied <- dense_records <- dense_exact <- dense_project <- numeric()
  for (dx in offsets) {
    for (dy in offsets) {
      ix <- floor(x + dx)
      iy <- floor(y + dy)
      width <- max(ix) + 1
      # Combine the x and y cell indices into one number per cell, which is much
      # faster than building text keys for national-scale data. If that number
      # would be too large to store exactly, use text keys instead, with each
      # index written out in full so two different cells can never share a key.
      cells <- if (width * (max(iy) + 1) <= 2^52) ix + width * iy else
        paste(sprintf("%.0f", ix), sprintf("%.0f", iy), sep = ":")
      index <- match(cells, unique(cells))
      counts <- tabulate(index)
      averaged <- averaged + 1 / (length(counts) * counts[index])
      if (!is.null(exact)) {
        # Rank cells by record count only; concentrations, censoring and project
        # labels play no part. When several cells tie at the cutoff, they share
        # the remaining dense-cell places equally. That avoids picking among them
        # arbitrarily, and avoids calling every cell dense when most are tied.
        k <- ceiling(dense_cell_fraction * length(counts))
        cutoff <- sort(counts, decreasing = TRUE)[k]
        tie_share <- (k - sum(counts > cutoff)) / sum(counts == cutoff)
        dense <- as.numeric(counts[index] > cutoff) + tie_share * (counts[index] == cutoff)
        occupied <- c(occupied, length(counts))
        dense_records <- c(dense_records, mean(dense))
        dense_exact <- c(dense_exact, if (any(exact)) mean(dense[exact]) else NA_real_)
        dense_project <- c(dense_project, if (!is.null(project_exact) && any(project_exact))
          mean(dense[project_exact]) else NA_real_)
      }
    }
  }
  weights[valid] <- averaged / sum(averaged)
  if (is.null(exact)) return(list(weights = weights))
  has_exact <- any(exact)
  list(weights = weights, n_occupied_cells_mean = mean(occupied),
    dense_record_fraction_mean = mean(dense_records),
    dense_exact_fraction_mean = if (has_exact) mean(dense_exact) else NA_real_,
    dense_exact_fraction_min = if (has_exact) min(dense_exact) else NA_real_,
    dense_exact_fraction_max = if (has_exact) max(dense_exact) else NA_real_,
    dense_exact_enrichment = if (has_exact) mean(dense_exact) / mean(dense_records) else NA_real_,
    dominant_project_dense_exact_fraction_mean = if (any(!is.na(dense_project))) mean(dense_project) else NA_real_)
}

#' Check how cell declustering changes a censored lognormal estimate
#'
#' Fits the censored lognormal of [fit_cen_lognorm()] once without weights and
#' once with cell-declustering weights for each requested cell size, then
#' reports how far the estimate moves. A set of review checks flags results
#' that deserve a closer look before the weighted estimate is used. Every fit
#' uses the same records: those with usable chemistry and finite projected
#' coordinates.
#'
#' @param df Data frame with the standard censoring columns used by
#'   [fit_cen_lognorm()] and projected coordinates.
#' @param cell_sizes Cell widths to try, in coordinate units.
#' @param x_col,y_col Names of the projected coordinate columns.
#' @param n_offsets Grid origins per axis, passed to
#'   [cell_declustering_weights()].
#' @param review_thresholds Named list overriding any of the review thresholds.
#'   These are screening conventions, not calibrated statistical tests.
#'   Defaults:
#'   * `min_weighted_exact_fraction = 0.05`
#'   * `min_exact_weight_retention = 0.25`
#'   * `dense_cell_fraction = 0.05`
#'   * `min_dense_exact_fraction = 0.8`
#'   * `min_dense_exact_enrichment = 1.25`
#'   * `min_left_weight_far_above_geomean = 0.9`
#'   * `min_limit_geomean_ratio = 10`
#'   * `min_project_exact_fraction = 0.8`
#'   * `max_unweighted_geomean_ratio = 2`
#'   * `max_grid_geomean_ratio = 2`
#' @param project_col Optional name of the column holding source-project
#'   labels. The name is case-sensitive. If `NULL`, or if the column isn't
#'   present, the project check is reported as not assessed. Labels are trimmed
#'   of surrounding spaces but otherwise used as given: spellings are not
#'   reconciled and missing labels are not filled in.
#' @return A tibble with one row per cell size. The main groups of columns are:
#'   * Row counts: rows supplied and rows usable for the fit.
#'   * `unweighted_geomean` (the same baseline on every row) and the weighted
#'     fit for that cell size.
#'   * Shares by censoring type: `exact_fraction`, `weighted_exact_fraction`,
#'     `weighted_left_fraction` and `weighted_right_fraction`.
#'   * The Kish effective sample size of the weights. It measures how uneven
#'     the weights are, not how many spatially independent samples there are.
#'   * Counts of coordinate pairs and occupied cells, plus the dense-cell,
#'     reporting-limit and cell-size diagnostics described in Details.
#'   * One column per review check, plus `declustering_review_status`,
#'     `declustering_review_reasons`, `declustering_unassessed_checks` and
#'     `declustering_review_thresholds`.
#'
#'   Confidence limits are left missing for the weighted fits, because no
#'   spatial uncertainty method has been applied to them.
#' @details
#' This is a sensitivity analysis. It shows how much an estimate depends on
#' declustering. It does not fully correct for preferential sampling, and it
#' does not estimate concentrations where there are no samples. Run it
#' separately for each sampling medium and each meaningful spatial or
#' geological domain.
#'
#' Throughout, "exact" means a record coded as uncensored; it says nothing about
#' measurement precision. Coordinate pairs are counted exactly as given and are
#' not assumed to be distinct sampling sites. Right-censored records are never
#' counted as nondetects.
#'
#' Analytical-method review counts use the same rows as the fit; the input
#' counts include every row supplied (see [flag_analytical_methods()]).
#'
#' @section Shares of records and of weight:
#' `exact_fraction` is the share of usable rows that are exact. The weighted
#' fractions are the shares of total declustering weight on exact,
#' left-censored and right-censored records, over the same rows. They sum to
#' one when there is data and are missing when no rows are usable.
#'
#' These shares describe the data. They are not effective sample sizes or
#' reliability thresholds, and nothing is excluded because of them. They matter
#' because when little of the weight sits on exact values, the fitted location
#' and spread can be sensitive even with many records.
#'
#' `weighted_exact_retention` is the weighted exact fraction divided by the raw
#' exact fraction: how much of their original influence the exact values keep
#' once the weights are applied.
#'
#' @section Dense cells:
#' At each grid origin, the dense cells are the top
#' `ceiling(dense_cell_fraction * occupied cells)` cells by record count. Cells
#' that tie at the cutoff share the remaining places equally. Dense-cell
#' membership is used only for these diagnostics; it doesn't change the weights
#' or remove records.
#'
#' Averaged over origins, the output reports the share of all records in dense
#' cells (`dense_record_fraction_mean`), the share of exact records in dense
#' cells (mean, minimum and maximum), and the ratio of the two means
#' (`dense_exact_enrichment`). Enrichment can be at most
#' `1 / dense_record_fraction_mean`, reported as `dense_exact_enrichment_max`;
#' ties can make the true maximum lower. The minimum and maximum across origins
#' show how much grid placement matters; they are not confidence intervals.
#'
#' @section Reporting-limit diagnostics:
#' For a finite fit:
#' * `left_weight_above_geomean` is the total weight on left-censored records
#'   whose limits are above the fitted geometric mean.
#' * `left_weight_far_above_geomean` is the total weight on left-censored
#'   records whose limits are at least `min_limit_geomean_ratio` times the
#'   fitted geometric mean.
#' * `weighted_median_left_limit` is the weighted median of the left-censored
#'   limits, and `geomean_to_left_limit` is the fitted geometric mean divided by
#'   that median.
#'
#' These show how far the fit extrapolates below the reporting limits. They do
#' not establish the direction of any bias, whether the lognormal model fits,
#' or bounds on the population.
#'
#' @section Comparing geometric means:
#' * `unweighted_weighted_geomean_ratio` compares each weighted fit with the
#'   unweighted baseline as the larger of weighted/unweighted and
#'   unweighted/weighted. `weighted_to_unweighted_geomean` keeps the direction
#'   of the change.
#' * `grid_geomean_ratio` is the largest over the smallest geometric mean
#'   across the distinct cell sizes with finite positive fits, repeated on
#'   every row. It depends on which cell sizes are supplied, not on their order
#'   or on repeats. `n_finite_cell_sizes` records how many sizes contributed.
#'
#' Neither ratio is a bound.
#'
#' @section Review checks:
#' Each check has its own column: `TRUE` means flagged, `FALSE` means checked
#' and not flagged, and `NA` means not assessed.
#' * `review_low_weighted_exact`: the weighted exact fraction is below
#'   `min_weighted_exact_fraction`.
#' * `review_exact_weight_loss`: the weighted exact retention is below
#'   `min_exact_weight_retention`.
#' * `review_clustered_exact`: exact records are concentrated in dense cells.
#'   Flags when at least `min_dense_exact_fraction` of exact records are in
#'   dense cells, the enrichment is at least `min_dense_exact_enrichment`, and
#'   not every occupied cell counts as dense.
#' * `review_project_concentration`: one source project dominates the exact
#'   records. Flags when one project holds at least
#'   `min_project_exact_fraction` of the exact records, at least
#'   `min_dense_exact_fraction` of that project's exact records are in dense
#'   cells, and the overall enrichment is at least
#'   `min_dense_exact_enrichment`. It looks for a single dominant project, not
#'   the combined share of several.
#' * `review_reporting_limits`: at least `min_left_weight_far_above_geomean`
#'   of the total weight is on left-censored records with limits at least
#'   `min_limit_geomean_ratio` times the fit (by default, 90% of the weight on
#'   limits ten times or more above the fit). Heavy censoring alone does not
#'   trigger this check; deep extrapolation below the limits does.
#' * `review_unweighted_shift`: the weighted and unweighted geometric means
#'   differ by more than `max_unweighted_geomean_ratio`. This doesn't need
#'   more than one cell size.
#' * `review_grid_sensitivity`: the geometric mean changes by more than
#'   `max_grid_geomean_ratio` across cell sizes.
#'
#' @section When a check is not assessed:
#' A check is reported as `NA` rather than `FALSE` whenever the data can't rule
#' the problem out:
#' * The two clustering checks are `NA` when there are no exact records.
#' * If the capture condition is met but the enrichment threshold is out of
#'   reach because dense cells already hold most of the records, the clustering
#'   checks are `NA` with the detail `enrichment_unattainable`, instead of a
#'   misleading `FALSE`.
#' * Missing project labels are treated as unknown, not as one extra project.
#'   They can't cancel a flag a known project has already earned. A `FALSE`
#'   needs either complete labels, or proof that even giving every unlabelled
#'   record to the largest project couldn't reach
#'   `min_project_exact_fraction`.
#' * When two or more projects tie for the lead and could reach the threshold,
#'   the project check is `NA` with the detail `tied_dominant_projects`, so
#'   renaming a project can never decide the result. `dominant_project_tied`
#'   marks the tie; `dominant_exact_project` then shows only the first of the
#'   tied labels.
#' * The cell-size check is `NA` with fewer than two fitted cell sizes, or when
#'   a failed fit could be hiding a larger change and the fitted ones don't
#'   already trigger it.
#'
#' After choosing `project_col`, look at `project_context_status`: a misspelt
#' name shows up there as `column_absent`, and the project check stays not
#' assessed.
#'
#' @section Review status and reasons:
#' `declustering_review_status` summarises the checks:
#' * `estimate_unavailable`: the weighted fit is missing or not positive.
#' * `review_declustering`: at least one check flagged.
#' * `review_incomplete`: nothing flagged, but at least one check was not
#'   assessed.
#' * `no_configured_flags`: every check ran and none flagged.
#'
#' None of these certifies a valid regional reference value.
#'
#' `declustering_review_reasons` lists every flagged check, followed by each
#' unassessed check marked `:not_assessed` (sometimes with a detail such as
#' `:enrichment_unattainable`). An empty string therefore means every check
#' ran and none flagged, not that inputs were missing. The thresholds used are
#' stored as `name=value` text in `declustering_review_thresholds`, so they
#' survive an ordinary CSV export.
#'
#' The checks never remove records, change weights, hide a finite fit, choose
#' a cell size or substitute another estimate. Differences in source project,
#' method, horizon, depth or size fraction need their own review, with
#' [sampling_support_audit()] and method-stratified analyses. No check can
#' detect sample-support differences that weren't recorded, or anything about
#' unsampled ground.
#' @references
#' Deutsch, C. V. DECLUS: A FORTRAN 77 Program for Determining Optimum Spatial
#' Declustering Weights. *Computers & Geosciences* 1989, 15 (3), 325-332.
#' \doi{10.1016/0098-3004(89)90043-5}
#'
#' Diggle, P. J.; Menezes, R.; Su, T.-L. Geostatistical Inference under
#' Preferential Sampling. *Journal of the Royal Statistical Society: Series C*
#' 2010, 59 (2), 191-232. \doi{10.1111/j.1467-9876.2009.00701.x}
#'
#' Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#' @examples
#' # Synthetic concentrations and projected coordinates; one sampling medium.
#' z <- data.frame(
#'   detected_val = exp(seq(log(0.03), log(0.5), length.out = 24)),
#'   left_cen = FALSE, left_limit = NA_real_,
#'   right_cen = FALSE, right_limit = NA_real_,
#'   x_m = c(rep(0, 12), seq(20000, 240000, length.out = 12)),
#'   y_m = rep(c(0, 5000), 12), amethod = "MS_HF_UT"
#' )
#' z$detected_val[1:3] <- NA_real_
#' z$left_cen[1:3] <- TRUE
#' z$left_limit[1:3] <- 0.05
#' review <- declustering_sensitivity(
#'   z, cell_sizes = c(10000, 20000), x_col = "x_m", y_col = "y_m",
#'   n_offsets = 2
#' )
#' review[c("cell_size", "geomean", "weighted_exact_fraction",
#'          "declustering_review_status")]
#' # Weighted confidence limits remain unavailable.
#' @export
declustering_sensitivity <- function(df, cell_sizes, x_col, y_col, n_offsets = 10,
                                     review_thresholds = list(), project_col = NULL) {
  thresholds <- .declustering_review_thresholds(review_thresholds)
  if (!is.null(project_col) && (!is.character(project_col) || length(project_col) != 1L ||
      is.na(project_col) || !nzchar(project_col))) stop("project_col must be NULL or one nonblank column name")
  if (!is.numeric(cell_sizes) || !length(cell_sizes) ||
      any(!is.finite(cell_sizes)) || any(cell_sizes <= 0)) {
    stop("cell_sizes must contain positive finite numbers")
  }
  intervals <- .censored_intervals(
    df, "detected_val", "left_cen", "left_limit", "right_cen", "right_limit",
    "declustering_sensitivity"
  )
  # Called here so bad coordinate arguments are reported even when no rows are
  # usable.
  spatial_weights <- cell_declustering_weights(df, x_col, y_col, cell_sizes[1], n_offsets)
  usable <- intervals$ok & spatial_weights > 0
  subset <- df[usable, , drop = FALSE]
  exact <- intervals$lower[usable] == intervals$upper[usable]
  left <- intervals$lower[usable] == 0
  right <- is.infinite(intervals$upper[usable])
  baseline <- fit_cen_lognorm(subset)
  method_audit <- .summarize_analytical_methods(df, usable)
  project <- .declustering_project_context(subset, exact, project_col)
  pairs <- nrow(unique(subset[c(x_col, y_col)]))
  out <- dplyr::bind_rows(lapply(cell_sizes, function(size) {
    grid <- .cell_declustering_grid(subset, x_col, y_col, size, n_offsets,
      exact, thresholds$dense_cell_fraction, project$exact)
    weights <- grid$weights
    weighted_data <- subset
    weighted_data$.declustering_weight <- weights
    fit <- fit_cen_lognorm(weighted_data, weight_col = ".declustering_weight")
    # The fit sees only rows with usable coordinates, but the method-review
    # counts should still describe every row supplied.
    fit[names(method_audit$summary)] <- method_audit$summary
    fraction <- function(index) {
      if (length(weights) && sum(weights) > 0) sum(weights[index]) / sum(weights) else NA_real_
    }
    tibble::tibble(
      cell_size = size, n_origins = n_offsets^2,
      n_input = nrow(df), n_excluded = sum(!usable),
      unweighted_geomean = baseline$geomean,
      exact_fraction = if (length(exact)) mean(exact) else NA_real_,
      weighted_exact_fraction = fraction(exact),
      weighted_left_fraction = fraction(left),
      weighted_right_fraction = fraction(right),
      weight_effective_n = if (length(weights) && sum(weights) > 0) 1 / sum(weights^2) else 0
    ) %>% dplyr::bind_cols(fit, project$summary, tibble::as_tibble(grid[setdiff(names(grid), "weights")]),
      tibble::tibble(n_coordinate_pairs = pairs,
        weighted_median_left_limit = if (any(left)) .declustering_weighted_median(intervals$upper[usable][left], weights[left]) else NA_real_,
        left_weight_above_geomean = if (length(weights) && is.finite(fit$geomean) && fit$geomean > 0)
          fraction(left & intervals$upper[usable] > fit$geomean) else NA_real_,
        left_weight_far_above_geomean = if (length(weights) && is.finite(fit$geomean) && fit$geomean > 0)
          fraction(left & log(intervals$upper[usable]) - log(fit$geomean) >= log(thresholds$min_limit_geomean_ratio)) else NA_real_))
  }))
  .flag_declustering_review(out, thresholds)
}

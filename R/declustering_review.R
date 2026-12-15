# Default review thresholds and their allowed ranges. These are conventions for
# asking a person to look more closely. They are not validated cutoffs for
# declaring a reference concentration reliable or for rejecting any record.
.declustering_review_thresholds <- function(overrides) {
  defaults <- list(min_weighted_exact_fraction = 0.05,
    min_exact_weight_retention = 0.25, dense_cell_fraction = 0.05,
    min_dense_exact_fraction = 0.8, min_dense_exact_enrichment = 1.25,
    min_left_weight_far_above_geomean = 0.9, min_limit_geomean_ratio = 10,
    min_project_exact_fraction = 0.8,
    max_unweighted_geomean_ratio = 2, max_grid_geomean_ratio = 2)
  if (!is.list(overrides) || (length(overrides) &&
      (is.null(names(overrides)) || anyNA(names(overrides)) ||
       any(!nzchar(names(overrides))) || anyDuplicated(names(overrides)) ||
       !all(names(overrides) %in% names(defaults))))) {
    stop("review_thresholds must be a named list of known, unique thresholds")
  }
  defaults[names(overrides)] <- overrides
  for (name in names(defaults)) {
    value <- defaults[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
      stop("review_thresholds values must be finite numeric scalars")
    }
    ratio <- name %in% c("min_dense_exact_enrichment", "max_grid_geomean_ratio",
      "max_unweighted_geomean_ratio", "min_limit_geomean_ratio")
    if ((ratio && value < 1) || (!ratio && (value < 0 || value > 1)) ||
        (name == "dense_cell_fraction" && value == 0)) {
      stop("Invalid review_thresholds range for ", name)
    }
  }
  defaults
}

.declustering_weighted_median <- function(values, weights) {
  order <- order(values)
  values[order][which(cumsum(weights[order]) >= sum(weights) / 2)[1L]]
}

.declustering_project_context <- function(df, exact, project_col) {
  n_exact <- sum(exact)
  supplied <- !is.null(project_col) && project_col %in% names(df)
  values <- if (supplied) trimws(as.character(df[[project_col]])) else rep(NA_character_, nrow(df))
  values[!is.na(values) & !nzchar(values)] <- NA_character_
  counts <- sort(table(values[exact]), decreasing = TRUE)
  dominant <- if (length(counts)) names(counts)[1L] else NA_character_
  missing <- sum(exact & is.na(values))
  known_max <- if (length(counts)) as.numeric(counts[1L]) else 0
  tied <- if (length(counts)) sum(counts == known_max) > 1L else NA
  share <- if (n_exact > 0 && supplied) known_max / n_exact else NA_real_
  upper <- if (n_exact > 0 && supplied) (known_max + missing) / n_exact else NA_real_
  status <- if (is.null(project_col)) "not_requested" else if (!supplied) "column_absent" else
    if (!nrow(df)) "no_usable_records" else if (!n_exact) "no_uncensored_records" else
      if (missing > 0) "missing_uncensored_projects" else "recorded_uncensored_projects"
  mask <- exact & !is.na(values) & !is.na(dominant) & values == dominant
  mask[is.na(mask)] <- FALSE
  list(exact = mask, summary = tibble::tibble(project_context_status = status,
    n_exact_project_missing = missing, dominant_exact_project = dominant,
    dominant_project_tied = tied,
    dominant_project_exact_fraction = share, dominant_project_exact_fraction_upper = upper))
}

.flag_declustering_review <- function(out, thresholds) {
  out$weighted_exact_retention <- ifelse(out$exact_fraction > 0,
    out$weighted_exact_fraction / out$exact_fraction, NA_real_)
  out$geomean_to_left_limit <- out$geomean / out$weighted_median_left_limit
  finite <- is.finite(out$geomean) & out$geomean > 0
  baseline_finite <- is.finite(out$unweighted_geomean) & out$unweighted_geomean > 0
  out$weighted_to_unweighted_geomean <- ifelse(finite & baseline_finite,
    out$geomean / out$unweighted_geomean, NA_real_)
  out$unweighted_weighted_geomean_ratio <- ifelse(finite & baseline_finite,
    exp(abs(log(out$geomean) - log(out$unweighted_geomean))), NA_real_)
  sizes <- unique(out$cell_size)
  n_finite <- length(unique(out$cell_size[finite]))
  log_ratio <- if (n_finite >= 2L) diff(range(log(out$geomean[finite]))) else NA_real_
  out$n_finite_cell_sizes <- n_finite
  out$grid_geomean_ratio <- exp(log_ratio)
  grid_review <- if (!is.na(log_ratio) && log_ratio > log(thresholds$max_grid_geomean_ratio)) TRUE else
    if (n_finite == length(sizes) && n_finite >= 2L) FALSE else NA
  out$review_low_weighted_exact <- out$weighted_exact_fraction < thresholds$min_weighted_exact_fraction
  out$review_exact_weight_loss <- out$weighted_exact_retention < thresholds$min_exact_weight_retention
  out$dense_exact_enrichment_max <- ifelse(out$dense_record_fraction_mean > 0,
    1 / out$dense_record_fraction_mean, NA_real_)
  enrichment_unattainable <- !is.na(out$dense_exact_enrichment_max) &
    out$dense_exact_enrichment_max < thresholds$min_dense_exact_enrichment *
      (1 - 8 * .Machine$double.eps)
  clustered_unassessed <- enrichment_unattainable &
    !is.na(out$dense_exact_fraction_mean) &
    out$dense_exact_fraction_mean >= thresholds$min_dense_exact_fraction
  out$review_clustered_exact <- out$dense_exact_fraction_mean >= thresholds$min_dense_exact_fraction &
    out$dense_exact_enrichment >= thresholds$min_dense_exact_enrichment &
    out$dense_record_fraction_mean < 1
  out$review_clustered_exact[is.na(out$dense_exact_fraction_mean)] <- NA
  out$review_clustered_exact[clustered_unassessed] <- NA
  project_review <- out$dominant_project_exact_fraction >= thresholds$min_project_exact_fraction &
    out$dominant_project_dense_exact_fraction_mean >= thresholds$min_dense_exact_fraction &
    out$dense_exact_enrichment >= thresholds$min_dense_exact_enrichment
  # Missing labels are unknown. They can't cancel a flag that a known project
  # has already earned, but a FALSE needs either complete labels or proof that
  # the unlabelled records couldn't push any project over the threshold.
  project_complete <- out$project_context_status == "recorded_uncensored_projects"
  project_impossible <- !is.na(out$dominant_project_exact_fraction_upper) &
    out$dominant_project_exact_fraction_upper < thresholds$min_project_exact_fraction
  project_enrichment_unassessed <- enrichment_unattainable &
    !is.na(out$dominant_project_exact_fraction) &
    out$dominant_project_exact_fraction >= thresholds$min_project_exact_fraction &
    !is.na(out$dominant_project_dense_exact_fraction_mean) &
    out$dominant_project_dense_exact_fraction_mean >= thresholds$min_dense_exact_fraction
  project_tie_unassessed <- !is.na(out$dominant_project_tied) & out$dominant_project_tied &
    !is.na(out$dominant_project_exact_fraction_upper) &
    out$dominant_project_exact_fraction_upper >= thresholds$min_project_exact_fraction
  out$review_project_concentration <- ifelse(!is.na(project_review) & project_review, TRUE,
    ifelse(project_complete | project_impossible, FALSE, NA))
  out$review_project_concentration[project_enrichment_unassessed | project_tie_unassessed] <- NA
  out$review_reporting_limits <- out$left_weight_far_above_geomean > 0 &
    out$left_weight_far_above_geomean >= thresholds$min_left_weight_far_above_geomean
  out$review_grid_sensitivity <- grid_review
  out$review_unweighted_shift <- out$unweighted_weighted_geomean_ratio > thresholds$max_unweighted_geomean_ratio
  flags <- c("review_low_weighted_exact", "review_exact_weight_loss",
    "review_clustered_exact", "review_project_concentration", "review_reporting_limits",
    "review_unweighted_shift", "review_grid_sensitivity")
  reasons <- function(i, predicate) paste(flags[predicate(unlist(out[i, flags], use.names = FALSE))], collapse = ";")
  triggers <- vapply(seq_len(nrow(out)), reasons, character(1),
    predicate = function(x) !is.na(x) & x)
  out$declustering_unassessed_checks <- vapply(seq_len(nrow(out)), reasons, character(1), predicate = is.na)
  out$declustering_review_reasons <- vapply(seq_len(nrow(out)), function(i) {
    unassessed <- flags[is.na(unlist(out[i, flags], use.names = FALSE))]
    why <- if (length(unassessed)) paste0(unassessed, ":not_assessed") else character()
    if (clustered_unassessed[i]) why[unassessed == "review_clustered_exact"] <-
      "review_clustered_exact:not_assessed:enrichment_unattainable"
    if (project_enrichment_unassessed[i]) why[unassessed == "review_project_concentration"] <-
      "review_project_concentration:not_assessed:enrichment_unattainable"
    if (project_tie_unassessed[i]) why[unassessed == "review_project_concentration"] <-
      "review_project_concentration:not_assessed:tied_dominant_projects"
    paste(c(if (nzchar(triggers[i])) triggers[i],
      why), collapse = ";")
  }, character(1))
  out$declustering_review_status <- ifelse(!finite, "estimate_unavailable",
    ifelse(nzchar(triggers), "review_declustering",
      ifelse(nzchar(out$declustering_unassessed_checks), "review_incomplete", "no_configured_flags")))
  # Stored as a column, not an attribute, so the thresholds survive a CSV export.
  out$declustering_review_thresholds <- paste(paste0(names(thresholds), "=",
    vapply(thresholds, function(x) sprintf("%.17g", x), character(1))), collapse = ";")
  out
}

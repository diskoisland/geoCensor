#' Analyse several elements in one batch
#'
#' For each element, and for each analysis domain if you give `group_cols`,
#' this checks and converts the chemistry, fits the censored lognormal,
#' compares candidate distributions and, optionally, runs the declustering
#' sensitivity analysis. All concentrations are converted to ug/kg. Optional
#' extra tables look at analytical methods and source precision.
#'
#' @param chem_df Long chemistry table with `lab_id`, `species`, `qvalue` and
#'   `unit`.
#' @param elements Species to analyse. `NULL` uses every non-blank species in
#'   the data. Without grouping, a requested species with no rows is reported
#'   as `insufficient_data`.
#' @param main_df Optional sample metadata, with a unique non-blank `lab_id`.
#' @param group_cols Optional columns defining separate analysis domains, such
#'   as state or medium, from either table. Missing group values form their own
#'   group. An empty vector analyses each element over all the data.
#' @param cell_sizes Projected cell widths for the declustering sensitivity
#'   analysis. `NULL` (the default) skips it. Weights are computed separately
#'   for each element and group, from its usable rows.
#' @param x_col,y_col Projected coordinate columns; needed for declustering.
#' @param n_offsets Grid origins per axis, for declustering and the optional
#'   method-overlap audit. Default 10 (100 origins); note that
#'   [method_spatial_overlap()] on its own defaults to 2.
#' @param min_exact_review,min_exact_fraction_review Thresholds passed to
#'   [flag_estimate_information()]. The flags don't remove estimates or make
#'   them reliable.
#' @param stratify_methods If `TRUE`, add `method_estimates`: unweighted fits
#'   for each method code within each element and domain. Default `FALSE`.
#' @param audit_method_overlap If `TRUE`, add `method_overlap_support`,
#'   `method_coverage` and `method_overlap` from [method_spatial_overlap()].
#'   Needs `cell_sizes`, `x_col` and `y_col`. Default `FALSE`.
#' @param audit_source_precision If `TRUE`, add `source_precision` (the
#'   requested chemistry rows with [audit_summary_precision()] columns) and
#'   `source_precision_summary` (counts by element, domain and status). Default
#'   `FALSE`. Nothing found there replaces a model input.
#' @param declustering_review_thresholds Named list passed as
#'   `review_thresholds` to [declustering_sensitivity()].
#' @param declustering_project_col Optional project-label column (in either
#'   table), passed as `project_col` to [declustering_sensitivity()]. `NULL`
#'   leaves the project check not assessed.
#' @return A list of tibbles:
#'   * `estimates`: counts of input and excluded rows, the fit, and the
#'     method-review and information-review columns.
#'   * `distributions`: unweighted comparisons of candidate distributions.
#'   * `validation`: excluded rows counted by reason.
#'   * `declustering`: the sensitivity results, if requested.
#'   * `joins`: metadata-join audits, if `main_df` was given.
#'   * `methods`: per method code, input counts and the counts used by the
#'     unweighted fit.
#'
#'   The optional tables are added after these, so existing code that reads
#'   the first six is unaffected:
#'   * `method_estimates` (`stratify_methods`): `method_code`,
#'     `method_information`, `method_review_source`, `analysis_scope`, counts,
#'     the fit and the information-review columns.
#'   * `method_overlap_support`, `method_coverage`, `method_overlap`
#'     (`audit_method_overlap`): data availability, coverage by method and
#'     scale, and overlap between named methods, using the sorted unique cell
#'     sizes and the same `n_offsets` as declustering.
#'   * `source_precision`, `source_precision_summary`
#'     (`audit_source_precision`): see Details.
#' @details
#' **Inputs.** A missing sample ID, or the same sample appearing twice for one
#' element, is an error; pick one result per sample and element first.
#' Unsupported units and invalid values are excluded and counted, without
#' stopping the other elements. A species with no usable records still gets a
#' row in `estimates`. Elements are never selected by significance or fitted
#' concentration. Group column names must not clash with result column names;
#' rename the grouping column if they do.
#'
#' **Pooling.** Analyse one medium and domain at a time, or use `group_cols`, so
#' unlike populations aren't pooled. Before pooling domains, check projects and
#' sample support with [sampling_support_audit()]. Record counts and coordinate
#' pairs are not counts of independent sites.
#'
#' **Declustering.** Each declustering row carries the review flags and reasons
#' of [declustering_sensitivity()]. These are screening conventions, not
#' reliability criteria or population bounds. A missing fit is reported
#' differently from a finite fit that needs review, and with a single cell size
#' the cross-scale check is reported as not assessed. Weighted fits have no
#' confidence limits.
#'
#' **Method counts.** In `estimates` they cover rows with valid chemistry; the
#' `methods` table also includes excluded rows; in `declustering` they cover
#' rows with valid chemistry and coordinates. "Exact" counts describe how
#' values were coded, not their precision, and a missing or unreviewed method
#' is not taken to be quantitative (see [flag_analytical_methods()]). To group
#' by method, use the raw `amethod` column.
#'
#' **Method stratification.** Codes are compared ignoring case and spaces; the
#' raw labels are unchanged. Blank or missing codes form their own unresolved
#' group, and `UNKNOWN` is kept as a separate group; neither implies a shared
#' procedure. Every recorded code appears, even without usable chemistry, and
#' species with no rows don't create empty method rows. These fits use all
#' rows with valid chemistry, with or without coordinates, and no spatial
#' weights. Their confidence limits assume independent samples. Differences
#' between methods are descriptive: methods can also differ in geology,
#' location, support, era and reporting, so they aren't estimates of analytical
#' bias. No method is chosen by its result, and no missing method, calibration
#' or reporting interval is inferred.
#'
#' **Method overlap.** Uses rows with valid chemistry and coordinates, while
#' still reporting the input, unlocated and excluded counts. Missing
#' comparisons stay `NA`. Shared cells don't make samples paired or results
#' comparable, and the spread across grid placements is not a confidence
#' interval.
#'
#' **Source precision.** Compares each reported value with the first summary
#' entry, before any upper-limit recovery or unit conversion, so values and
#' differences there are in each row's original units while the estimates
#' stay in ug/kg. `source_precision` keeps the requested rows in input order
#' with all original columns; grouping columns found only in the metadata are
#' joined on. `source_precision_summary` counts every requested row, including
#' rows excluded from the estimates. It doesn't change recovery, choose a
#' value, certify reliability or filter anything; missing summaries and
#' unresolved methods are shown as such. Species with no rows produce no audit
#' rows. Group names must not clash with the eight audit columns or with
#' `n_observations`.
#'
#' None of the optional tables changes the estimates, picks a method or alters
#' the declustering weights.
#' @examples
#' # Fictional soil chemistry in ppm; model outputs are converted to ug/kg.
#' metadata <- data.frame(lab_id = sprintf("s%02d", 1:12),
#'   x_m = rep(c(0, 10000, 20000, 30000), each = 3),
#'   y_m = rep(c(0, 5000, 10000), 4))
#' chemistry <- data.frame(
#'   lab_id = rep(metadata$lab_id, 2), species = rep(c("Ag", "Cu"), each = 12),
#'   unit = "ppm", amethod = "MS_HF_UT",
#'   qvalue = as.character(c(-0.03, -0.03, 0.04, 0.05, 0.07, 0.09,
#'     0.12, 0.15, 0.2, 0.3, 0.5, 0.7, seq(5, 60, by = 5)))
#' )
#' result <- analyze_elements(chemistry, main_df = metadata,
#'   cell_sizes = c(10000, 20000), x_col = "x_m", y_col = "y_m", n_offsets = 2)
#' result$estimates[c("element", "n_total", "n_left", "geomean")]
#' result$declustering[c("element", "cell_size", "geomean")]
#' @export
analyze_elements <- function(chem_df, elements = NULL, main_df = NULL,
                             group_cols = character(), cell_sizes = NULL,
                             x_col = NULL, y_col = NULL, n_offsets = 10,
                             min_exact_review = 10, min_exact_fraction_review = 0.05,
                             stratify_methods = FALSE, audit_method_overlap = FALSE,
                             audit_source_precision = FALSE,
                             declustering_review_thresholds = list(),
                             declustering_project_col = NULL) {
  .declustering_review_thresholds(declustering_review_thresholds)
  if (!is.null(declustering_project_col) && (!is.character(declustering_project_col) ||
      length(declustering_project_col) != 1L || is.na(declustering_project_col) ||
      !nzchar(declustering_project_col))) stop("declustering_project_col must be NULL or one nonblank column name")
  if (!is.logical(stratify_methods) || length(stratify_methods) != 1L || is.na(stratify_methods)) {
    stop("stratify_methods must be TRUE or FALSE")
  }
  if (!is.logical(audit_method_overlap) || length(audit_method_overlap) != 1L || is.na(audit_method_overlap)) {
    stop("audit_method_overlap must be TRUE or FALSE")
  }
  if (!is.logical(audit_source_precision) || length(audit_source_precision) != 1L || is.na(audit_source_precision)) {
    stop("audit_source_precision must be TRUE or FALSE")
  }
  if (audit_method_overlap && is.null(cell_sizes)) stop("audit_method_overlap requires cell_sizes and projected coordinates")
  required <- c("lab_id", "species", "qvalue", "unit")
  if (!all(required %in% names(chem_df))) {
    stop("Missing chemistry columns: ", paste(setdiff(required, names(chem_df)), collapse = ", "))
  }
  if (is.null(elements)) {
    elements <- sort(unique(as.character(chem_df$species)))
    elements <- elements[!is.na(elements) & nzchar(trimws(elements))]
  }
  if (!is.character(elements) || !length(elements) || anyNA(elements) ||
      any(!nzchar(trimws(elements))) || anyDuplicated(elements)) {
    stop("elements must contain unique nonblank species names")
  }
  if (!is.character(group_cols) || anyNA(group_cols) || anyDuplicated(group_cols) ||
      any(!nzchar(group_cols)) || any(group_cols %in% c("element", "species", "lab_id"))) {
    stop("group_cols must contain unique analysis-domain column names")
  }
  source_precision <- NULL
  if (audit_source_precision) {
    conflicts <- intersect(group_cols, c(.summary_precision_columns(), "n_observations"))
    if (length(conflicts)) stop("Grouping columns conflict with source-precision fields: ",
      paste(conflicts, collapse = ", "), ". Rename these grouping columns before analysis.", call. = FALSE)
    requested <- as.character(chem_df$species) %in% elements
    source_precision <- audit_summary_precision(chem_df[requested, , drop = FALSE])
  }
  flag_estimate_information(tibble::tibble(n_total = integer(), n_left = integer(),
    n_right = integer(), geomean = double()), min_exact_review, min_exact_fraction_review)
  spatial <- !is.null(cell_sizes)
  if (spatial && (is.null(x_col) || is.null(y_col))) {
    stop("x_col and y_col are required for declustering; use projected coordinates")
  }
  # Split the chemistry table once, rather than rescanning it for every analysis.
  pieces <- split(chem_df, factor(as.character(chem_df$species), levels = elements))
  results <- lapply(elements, function(element) {
    observations <- build_element(pieces[[element]], element)
    ids <- trimws(as.character(observations$lab_id))
    if (anyNA(ids) || any(ids == "")) stop(element, ": missing or blank lab_id")
    if (anyDuplicated(ids)) stop(element, ": duplicate lab_id; select one result per sample and element")
    observations$lab_id <- ids
    audit <- tibble::tibble()
    if (!is.null(main_df)) {
      extras <- setdiff(unique(c(group_cols, x_col, y_col, declustering_project_col)), names(observations))
      observations <- join_soil_main(observations, main_df, extra_cols = extras)
      audit <- dplyr::bind_cols(tibble::tibble(element = element), attr(observations, "join_audit"))
    }
    if (!all(group_cols %in% names(observations))) stop("Missing grouping columns")
    if (spatial) {
      # Check the spatial arguments up front; some groups may turn out empty.
      declustering_sensitivity(observations[FALSE, ], cell_sizes, x_col, y_col,
        n_offsets, declustering_review_thresholds, declustering_project_col)
      if (audit_method_overlap) method_spatial_overlap(observations[FALSE, ], cell_sizes, x_col, y_col, n_offsets)
    }
    groups <- if (length(group_cols)) {
      dplyr::group_split(dplyr::group_by(observations, dplyr::across(dplyr::all_of(group_cols))))
    } else list(observations)
    analyzed <- lapply(groups, function(x) {
      key <- tibble::tibble(element = element)
      if (length(group_cols)) key <- dplyr::bind_cols(key, x[1, group_cols, drop = FALSE])
      add_key <- function(tbl) {
        overlap <- intersect(names(key), names(tbl))
        if (length(overlap)) stop("Grouping columns conflict with result fields: ",
          paste(overlap, collapse = ", "), ". Rename these grouping columns before analysis.", call. = FALSE)
        dplyr::bind_cols(key[rep(1L, nrow(tbl)), , drop = FALSE], tbl)
      }
      fit <- flag_estimate_information(fit_cen_lognorm(x),
        min_exact_review, min_exact_fraction_review)
      method_audit <- .summarize_analytical_methods(x)
      # Put the batch review columns after the existing count-review columns.
      method_fields <- names(method_audit$summary)
      fit <- fit[c(setdiff(names(fit), method_fields), method_fields)]
      counts <- tibble::tibble(n_input = nrow(x), n_excluded = nrow(x) - fit$n_total,
                               value_unit = "ug/kg")
      result <- list(
        estimates = add_key(dplyr::bind_cols(counts, fit)),
        distributions = add_key(compare_censored_distributions(x)),
        validation = add_key(dplyr::count(x, .data$validation_status, name = "n_observations")),
        methods = add_key(method_audit$methods),
        declustering = if (spatial) add_key(declustering_sensitivity(x, cell_sizes,
          x_col, y_col, n_offsets, declustering_review_thresholds, declustering_project_col)) else tibble::tibble()
      )
      if (stratify_methods) result$method_estimates <- add_key(.method_stratified_estimates(
        x, method_fields, min_exact_review, min_exact_fraction_review))
      if (audit_method_overlap) {
        geographic <- method_spatial_overlap(x, cell_sizes, x_col, y_col, n_offsets)
        result$method_overlap_support <- add_key(geographic$support)
        result$method_coverage <- add_key(geographic$methods)
        result$method_overlap <- add_key(geographic$pairs)
      }
      result
    })
    components <- c("estimates", "distributions", "validation", "declustering", "methods",
      if (stratify_methods) "method_estimates",
      if (audit_method_overlap) c("method_overlap_support", "method_coverage", "method_overlap"))
    out <- lapply(components, function(name) {
      dplyr::bind_rows(lapply(analyzed, `[[`, name))
    })
    names(out) <- components
    out$joins <- audit
    out
  })
  names_out <- c("estimates", "distributions", "validation", "declustering", "joins", "methods",
    if (stratify_methods) "method_estimates",
    if (audit_method_overlap) c("method_overlap_support", "method_coverage", "method_overlap"))
  out <- stats::setNames(lapply(names_out, function(name) dplyr::bind_rows(lapply(results, `[[`, name))), names_out)
  if (audit_source_precision) {
    # Keys and joins were already checked above. Here we only attach the
    # metadata grouping fields, keeping the original source IDs and row order.
    metadata_groups <- setdiff(group_cols, names(source_precision))
    if (length(metadata_groups)) {
      matched <- match(trimws(as.character(source_precision$lab_id)),
        trimws(as.character(main_df$lab_id)))
      for (column in metadata_groups) source_precision[[column]] <- main_df[[column]][matched]
    }
    summary_input <- dplyr::bind_cols(
      tibble::tibble(element = as.character(source_precision$species)),
      source_precision[group_cols],
      tibble::tibble(summary_precision_status = source_precision$summary_precision_status))
    keys <- c("element", group_cols, "summary_precision_status")
    out$source_precision <- source_precision
    out$source_precision_summary <- dplyr::summarise(
      dplyr::group_by(summary_input, dplyr::across(dplyr::all_of(keys))),
      n_observations = dplyr::n(), .groups = "drop")
  }
  out
}

# Unweighted summaries of all input rows for each element and domain, not just
# the rows with usable coordinates that declustering uses. Unknown labels are
# kept as unknown.
.method_stratified_estimates <- function(df, method_fields, min_exact, min_exact_fraction) {
  one <- function(x, code) {
    information <- flag_analytical_methods(data.frame(amethod = code))
    fit <- flag_estimate_information(fit_cen_lognorm(x), min_exact, min_exact_fraction)
    fit <- fit[c(setdiff(names(fit), method_fields), method_fields)]
    dplyr::bind_cols(tibble::tibble(
      method_code = code, method_information = information$method_review_status,
      method_review_source = information$method_review_source,
      analysis_scope = "unweighted_method_stratum",
      n_input = nrow(x), n_excluded = nrow(x) - fit$n_total, value_unit = "ug/kg"), fit)
  }
  if (!nrow(df)) return(one(df, NA_character_)[FALSE, ])
  codes <- .analytical_method_codes(df)
  levels <- sort(unique(codes), na.last = TRUE)
  indices <- split(seq_len(nrow(df)), match(codes, levels))
  dplyr::bind_rows(lapply(seq_along(levels), function(i) one(df[indices[[as.character(i)]], , drop = FALSE], levels[i])))
}

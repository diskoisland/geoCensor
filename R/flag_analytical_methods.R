#' Flag analytical methods that need a closer look
#'
#' Labels each record by its USGS analytical-method code, so records measured
#' with semi-quantitative methods can be spotted. Values, censoring,
#' `validation_status` and row counts are not changed. This is a narrow check
#' of method codes, not a judgement of measurement precision.
#'
#' @param df Data frame of reported results.
#' @param method_col Column holding the method code. Default `"amethod"`. If the
#'   column isn't there, every method is reported as not supplied; it is never
#'   guessed from another field.
#' @return `df` as a tibble with three columns added (or recalculated if they
#'   already exist):
#'   * `method_review_status`: see Details.
#'   * `review_semiquantitative`: `TRUE` for a known semi-quantitative code,
#'     `NA` otherwise. `NA` doesn't mean the method is quantitative.
#'   * `method_review_source`: link to the USGS documentation for flagged
#'     codes, `NA` otherwise.
#'
#'   The original method labels are kept as they are.
#' @details
#' Codes are compared ignoring case and surrounding spaces.
#' `method_review_status` is one of:
#' * `review_semiquantitative`: `ES_SQ` or `ES_H2O_P`, the USGS
#'   semi-quantitative emission-spectrography methods.
#' * `method_not_supplied`: the code is missing or blank.
#' * `method_unspecified`: the code is literally `UNKNOWN`.
#' * `method_not_reviewed`: any other code. This means only that this check
#'   has no rule for it, not that anything is wrong with the method.
#'
#' A semi-quantitative method doesn't come with a single table of reporting
#' classes or record-level detection limits, so no numeric class bounds,
#' laboratory, reporting era or missing method is invented. Unqualified values
#' from these methods may not be exact continuous measurements; elsewhere in
#' the package, "exact" counts describe how values were coded, not how precise
#' they are.
#'
#' Nothing is filtered or changed. Passing the count-based checks of
#' [flag_estimate_information()] doesn't resolve a method concern.
#'
#' @references
#' USGS Data Series 759, analytical-method code definitions:
#' \url{https://pubs.usgs.gov/ds/759/contents/DS759_pamphlet.pdf}.
#' @examples
#' # Synthetic reports retain their recorded method labels.
#' reports <- data.frame(
#'   amethod = c("ES_SQ", "MS_HF_UT", "UNKNOWN", NA, " es_h2o_p "),
#'   qvalue = c("0.1", "0.2", "0.3", "0.4", "0.5")
#' )
#' review <- flag_analytical_methods(reports)
#' review[c("amethod", "method_review_status", "review_semiquantitative")]
#' # An unreviewed method is not certified quantitative by this check.
#' @export
flag_analytical_methods <- function(df, method_col = "amethod") {
  if (!is.data.frame(df)) stop("df must be a data frame")
  reserved <- c("method_review_status", "review_semiquantitative", "method_review_source")
  if (!is.character(method_col) || length(method_col) != 1L || is.na(method_col) ||
      !nzchar(trimws(method_col)) || method_col %in% reserved) {
    stop("method_col must name one method column, not a derived review column")
  }
  code <- .analytical_method_codes(df, method_col)
  missing <- is.na(code)
  unspecified <- !missing & code == "UNKNOWN"
  semi <- !missing & code %in% c("ES_SQ", "ES_H2O_P")
  out <- tibble::as_tibble(df)
  out$method_review_status <- rep("method_not_reviewed", nrow(out))
  out$method_review_status[missing] <- "method_not_supplied"
  out$method_review_status[unspecified] <- "method_unspecified"
  out$method_review_status[semi] <- "review_semiquantitative"
  out$review_semiquantitative <- rep(NA, nrow(out))
  out$review_semiquantitative[semi] <- TRUE
  out$method_review_source <- rep(NA_character_, nrow(out))
  out$method_review_source[semi] <- "https://pubs.usgs.gov/ds/759/contents/DS759_pamphlet.pdf"
  out
}

.analytical_method_codes <- function(df, method_col = "amethod") {
  if (!method_col %in% names(df)) return(rep(NA_character_, nrow(df)))
  values <- df[[method_col]]
  if (!is.atomic(values) || !is.null(dim(values))) stop("Method codes must be an atomic vector")
  code <- toupper(trimws(as.character(values)))
  code[!is.na(code) & !nzchar(code)] <- NA_character_
  code
}

# Method-review counts for a summary table. They count the same records the
# estimate used: the valid intervals, or a narrower subset the caller passes in
# when coordinates or weights restrict which records count.
.summarize_analytical_methods <- function(df, usable = NULL, intervals = NULL, include_methods = TRUE) {
  annotated <- flag_analytical_methods(df)
  # Use the caller's already-checked intervals when given, so custom column
  # names and weights are respected.
  if (is.null(intervals)) intervals <- .censored_intervals(df, "detected_val", "left_cen", "left_limit",
    "right_cen", "right_limit", "analytical method summary")
  coordinate_subset <- !is.null(usable)
  if (is.null(usable)) usable <- intervals$ok
  if (!is.logical(usable) || length(usable) != nrow(df) || anyNA(usable) ||
      any(usable & !intervals$ok)) stop("Invalid usable-observation mask for method summary")
  semi <- annotated$review_semiquantitative %in% TRUE
  used <- sum(usable)
  semi_used <- sum(semi & usable)
  summary <- tibble::tibble(
    n_semiquantitative_input = sum(semi), n_semiquantitative_used = semi_used,
    n_method_unspecified_used = sum(usable & annotated$method_review_status %in%
      c("method_not_supplied", "method_unspecified")),
    n_method_not_reviewed_used = sum(usable & annotated$method_review_status == "method_not_reviewed"),
    review_semiquantitative = if (semi_used > 0L) TRUE else NA,
    method_review_status = if (used == 0L) "no_usable_data" else if (semi_used > 0L)
      "review_semiquantitative" else "method_information_unresolved"
  )
  if (!include_methods) return(list(summary = summary))
  details <- tibble::tibble(
    method_code = .analytical_method_codes(df),
    method_review_status = annotated$method_review_status,
    review_semiquantitative = annotated$review_semiquantitative,
    method_review_source = annotated$method_review_source,
    usable = usable, uncensored = usable & intervals$lower == intervals$upper,
    left = usable & intervals$lower == 0,
    right = usable & is.infinite(intervals$upper)
  )
  table <- dplyr::summarise(dplyr::group_by(details, .data$method_code,
    .data$method_review_status, .data$review_semiquantitative, .data$method_review_source),
    n_input = dplyr::n(), n_usable = sum(.data$usable), n_uncensored = sum(.data$uncensored),
    n_left = sum(.data$left), n_right = sum(.data$right), .groups = "drop")
  table$analysis_scope <- rep(if (coordinate_subset) "chemistry_and_coordinates" else
    "unweighted_estimate", nrow(table))
  list(summary = summary, methods = table)
}

# Caption text so saved plots keep showing unresolved method concerns. Results
# saved by older versions have no method counts; say so rather than guessing.
.method_review_caption <- function(summary, n_total) {
  required <- c("n_semiquantitative_used", "n_method_unspecified_used", "n_method_not_reviewed_used")
  if (!all(required %in% names(summary))) {
    return("Analytical-method review unavailable in this saved result; measurement precision unresolved.")
  }
  paste(
    sprintf("Known semiquantitative codes: %d/%d usable records; measurement precision unresolved.",
      summary$n_semiquantitative_used, n_total),
    sprintf("Missing/unspecified methods: %d; other methods unreviewed: %d.",
      summary$n_method_unspecified_used, summary$n_method_not_reviewed_used),
    sep = "\n"
  )
}

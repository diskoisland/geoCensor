#' Censoring fields for one element from a chemistry table
#'
#' Picks out one element (silver by default) from a long chemistry table,
#' turns each reported value into censoring fields with [parse_usgs_q()],
#' converts units, and adds the analytical-method review from
#' [flag_analytical_methods()]. [build_element()] is the same function under a
#' general name.
#'
#' @param chem_df Chemistry table with at least `lab_id`, `species`, `qvalue`
#'   and `unit`. A `qualifier` column is optional; without one, every
#'   qualifier is treated as missing.
#' @param element Element symbol to keep, for example `"Ag"`.
#' @param to_ugkg If `TRUE` (the default), convert values and limits to ug/kg.
#'   Supported units are ppm, mg/kg, ppb, ug/kg (including the micro-sign
#'   spellings), pct, percent and %. Any other unit is marked
#'   `unsupported_unit`.
#'
#' @return The element's rows, all kept (including repeats and unusable rows),
#'   with `detected_val`, `left_cen`, `left_limit`, `right_cen`, `right_limit`,
#'   `value_unit` and `validation_status` added, plus:
#'   * `qvalue_raw`: the reported value exactly as given.
#'   * `censoring_source`: whether the censoring came from `qvalue` or was
#'     recovered from `summary` (see Details).
#'   * `summary_recovery_status`: the outcome of that recovery check.
#'   * The method-review columns from [flag_analytical_methods()]. These never
#'     change values, censoring or `validation_status`.
#'
#' @details
#' Some USGS best-value exports round `qvalue` to two decimal places, which can
#' wipe out the `.1111` code that marks an upper limit. The `summary` column
#' lists the original analyses, best-ranked first. When that first entry
#' carries the upper-limit code, the upper limit is recovered from it, but only
#' if all of these hold:
#' * its value rounds to the reported `qvalue`;
#' * the analytical method is known and matches;
#' * the two codings don't conflict.
#'
#' Otherwise `qvalue` and `qualifier` are used exactly as reported.
#' `summary_recovery_status` is one of:
#' * `recovered_summary_upper_limit`: the limit was recovered.
#' * `original_upper_limit_retained`: `qvalue` already carried it.
#' * `no_upper_limit_evidence`: the summary has no upper-limit code.
#' * `no_summary`: there is no summary to check.
#' * a `blocked_` reason (value or limit disagreement, censoring conflict,
#'   method mismatch or missing method, a coding that needs review, or a
#'   malformed summary).
#'
#' None of this certifies measurement quality. Semi-quantitative reporting
#' classes are not turned into bounds.
#' @examples
#' chemistry <- data.frame(
#'   lab_id = c("001", "002", "003"), species = "Ag",
#'   qvalue = c("0.12", "-0.05", "10.1111"), unit = "ppm",
#'   amethod = "MS_HF_UT"
#' )
#' silver <- build_ag_from_chem(chemistry)
#' # Raw text is retained beside values and limits converted to ug/kg.
#' silver[c("lab_id", "qvalue_raw", "detected_val", "left_limit",
#'          "right_limit", "value_unit")]
#' @export
build_ag_from_chem <- function(chem_df,
                               element = "Ag",
                               to_ugkg = TRUE) {
  required <- c("lab_id", "species", "qvalue", "unit")
  if (!all(required %in% names(chem_df))) {
    stop("Missing chemistry columns: ", paste(setdiff(required, names(chem_df)), collapse = ", "))
  }
  if (!is.character(element) || length(element) != 1L || is.na(element) || !nzchar(element)) {
    stop("element must be one nonempty element symbol")
  }
  if (!is.logical(to_ugkg) || length(to_ugkg) != 1L || is.na(to_ugkg)) {
    stop("to_ugkg must be TRUE or FALSE")
  }
  if (!"qualifier" %in% names(chem_df)) {
    chem_df <- dplyr::mutate(chem_df, qualifier = NA_character_)
  }

  df <- chem_df %>%
    dplyr::filter(.data$species == element) %>%
    dplyr::mutate(
      qvalue_raw = as.character(.data$qvalue),
      q_num      = suppressWarnings(as.numeric(.data$qvalue_raw)),
      unit_norm  = stringr::str_to_lower(stringr::str_trim(.data$unit))
    )
  
  effective <- .qvalue_for_censoring(df)
  cen <- parse_usgs_q(effective$value, df$qualifier)
  
  out <- dplyr::bind_cols(df, cen)
  out$censoring_source <- effective$source
  out$summary_recovery_status <- effective$status
  
  if (to_ugkg) {
    out <- out %>%
      dplyr::mutate(
        unit_factor  = .concentration_factor_ugkg(.data$unit),
        validation_status = dplyr::if_else(
          .data$validation_status == "usable" & !is.finite(.data$unit_factor),
          "unsupported_unit", .data$validation_status
        ),
        detected_val = .data$detected_val * .data$unit_factor,
        left_limit   = .data$left_limit * .data$unit_factor,
        right_limit  = .data$right_limit * .data$unit_factor,
        value_unit   = dplyr::if_else(is.finite(.data$unit_factor), "ug/kg", .data$unit)
      )
  } else {
    out <- out %>% dplyr::mutate(value_unit = .data$unit)
  }
  
  flag_analytical_methods(out)
}

.concentration_factor_ugkg <- function(unit) {
  normalized <- stringr::str_to_lower(stringr::str_trim(as.character(unit)))
  dplyr::case_when(
    normalized %in% c("ppm", "mg/kg") ~ 1000,
    normalized %in% c("ppb", "ug/kg", "\u00b5g/kg", "\u03bcg/kg") ~ 1,
    normalized %in% c("pct", "%", "percent") ~ 1e7,
    TRUE ~ NA_real_
  )
}

# Best-value exports can round qvalue to two decimals and lose the .1111
# upper-limit code. The first summary entry is the best-ranked original
# analysis (per the USGS data dictionary). Only rows whose first entry carries
# the code are checked, using the same rules as audit_summary_precision(), so
# routine parsing doesn't audit millions of ordinary rows. If the check blocks
# recovery, the reported coding is left as it is.
.qvalue_for_censoring <- function(df) {
  value <- as.character(df$qvalue)
  source <- rep("qvalue", nrow(df))
  status <- rep("no_summary", nrow(df))
  if ("summary" %in% names(df)) {
    summaries <- trimws(as.character(df$summary))
    supplied <- !is.na(summaries) & nzchar(summaries)
    status[supplied] <- "no_upper_limit_evidence"
    first <- trimws(sub(",.*$", "", sub(";.*$", "", summaries)))
    candidates <- which(supplied & grepl("\\.1{4,5}$", first))
    if (length(candidates)) {
      fields <- intersect(c("qvalue", "amethod", "summary", "qualifier"), names(df))
      checked <- audit_summary_precision(df[candidates, fields, drop = FALSE])
      labels <- c(
        summary_upper_limit_evidence = "recovered_summary_upper_limit",
        same_reported_value = "original_upper_limit_retained",
        different_reported_value = "blocked_value_disagreement",
        different_reported_limit = "blocked_limit_disagreement",
        censoring_encoding_difference = "blocked_censoring_conflict",
        method_mismatch = "blocked_method_mismatch",
        method_information_missing = "blocked_method_information_missing",
        reported_coding_needs_review = "blocked_reported_coding",
        summary_coding_needs_review = "blocked_summary_coding",
        unparsed_summary = "blocked_malformed_summary",
        not_available_summary = "no_summary")
      mapped <- unname(labels[checked$summary_precision_status])
      if (anyNA(mapped)) stop("Unrecognized summary-recovery review status")
      status[candidates] <- mapped
      recover <- checked$summary_precision_status == "summary_upper_limit_evidence"
      value[candidates[recover]] <- checked$summary_first_value_raw[recover]
      source[candidates[recover]] <- "summary_upper_limit"
    }
  }
  list(value = value, source = source, status = status)
}

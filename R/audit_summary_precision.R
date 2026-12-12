#' Compare reported values with the first entry of the USGS summary
#'
#' USGS exports give each result a reported value and, in a `summary` field,
#' the original analyses behind it, best-ranked first. This compares the
#' reported value with that first entry, so rounding, disagreements and lost
#' upper-limit codes show up. Nothing in the input is changed.
#'
#' @param df Data frame of reported chemistry.
#' @param value_col Reported-value column. Default `"qvalue"`. Must exist.
#' @param method_col Method-code column. Default `"amethod"`. Missing codes are
#'   reported, not filled in.
#' @param summary_col Summary column, entries separated by semicolons, each
#'   written as `value,method`. Default `"summary"`.
#' @param qualifier_col Qualifier column. Default `"qualifier"`. If absent,
#'   qualifiers are treated as missing by [parse_usgs_q()].
#' @return `df` as a tibble with eight columns added:
#'   * `summary_first_value_raw`, `summary_first_method_raw`: the first entry's
#'     value and method, as text.
#'   * `summary_method_matches`: whether the methods agree (`NA` if either is
#'     unknown).
#'   * `summary_reported_coding_status`, `summary_entry_coding_status`: the
#'     [parse_usgs_q()] status of the reported value and of the summary value.
#'   * `summary_qvalue_candidate`: the summary value, where a comparison was
#'     possible.
#'   * `summary_numeric_delta`: summary minus reported (see Details).
#'   * `summary_precision_status`: the outcome (see Details).
#'
#'   These column names must not already exist in `df`.
#' @details
#' Only the first summary entry is used, and it must hold exactly one value and
#' one method separated by a comma. Methods are compared ignoring case and
#' spaces. A missing, blank or `UNKNOWN` method never counts as a match, even
#' if both fields say the same thing.
#'
#' `summary_precision_status`, checked in this order:
#' * `not_available_summary`: no summary.
#' * `unparsed_summary`: the first entry isn't a single `value,method` pair.
#' * `method_information_missing`: either method is missing or `UNKNOWN`.
#' * `method_mismatch`: the methods differ.
#' * `reported_coding_needs_review`: the reported value isn't usable.
#' * `summary_coding_needs_review`: the summary value isn't usable.
#' * `summary_upper_limit_evidence`: the summary value carries the `.1111`
#'   upper-limit code and rounds (to two decimals) to the reported value, and
#'   the reported value is neither a nondetect nor already that same upper
#'   limit. This is the case
#'   [build_element()] uses to recover lost upper limits.
#' * `censoring_encoding_difference`: the two disagree about censoring in some
#'   other way.
#' * `same_reported_value`: the two match exactly.
#' * `different_reported_limit`, `different_reported_value`: both are censored
#'   the same way (or both exact) but the limit or value differs. Neither is
#'   chosen over the other.
#'
#' `summary_numeric_delta` is the summary concentration or limit minus the
#' reported one, in the input units. For upper-limit evidence on an unqualified
#' reported value, the reported number itself is the comparison.
#' `summary_qvalue_candidate` keeps the summary's coded number as written,
#' including a negative nondetect code or the upper-limit suffix.
#'
#' A candidate is something to review, not a corrected value. This audit says
#' nothing about accuracy, precision, sample or site identity, digestion
#' recovery, independence or confidence-interval coverage, and it doesn't
#' change how values are parsed or estimated elsewhere.
#' @examples
#' # Fictional source rows show rounding and a retained upper-limit code.
#' reports <- data.frame(
#'   qvalue = c("0.1", "10.11", "-0.2"), amethod = "MS_HF_UT",
#'   summary = c("0.103,MS_HF_UT", "10.1111,MS_HF_UT", "-0.2,MS_HF_UT")
#' )
#' audit <- audit_summary_precision(reports)
#' audit[c("qvalue", "summary_qvalue_candidate", "summary_precision_status")]
#' # Candidates are review evidence; the original qvalue column is unchanged.
#' @export
audit_summary_precision <- function(df, value_col = "qvalue", method_col = "amethod",
                                    summary_col = "summary", qualifier_col = "qualifier") {
  if (!is.data.frame(df)) stop("df must be a data frame")
  columns <- list(value_col, method_col, summary_col, qualifier_col)
  valid <- vapply(columns, function(x) is.character(x) && length(x) == 1L &&
    !is.na(x) && nzchar(trimws(x)), logical(1))
  if (!all(valid) || anyDuplicated(unlist(columns))) stop("Audit column names must be distinct nonempty strings")
  if (!value_col %in% names(df)) stop("Missing reported value column")
  reserved <- .summary_precision_columns()
  if (any(reserved %in% names(df))) stop("Derived summary audit columns already exist")
  for (column in intersect(unlist(columns), names(df))) {
    value <- df[[column]]
    if (!is.atomic(value) || !is.null(dim(value))) stop("Audit columns must be atomic vectors")
  }
  n <- nrow(df)
  get_text <- function(column) {
    if (!column %in% names(df)) return(rep(NA_character_, n))
    value <- trimws(as.character(df[[column]]))
    value[!is.na(value) & !nzchar(value)] <- NA_character_
    value
  }
  reported <- get_text(value_col)
  method <- toupper(get_text(method_col))
  summaries <- get_text(summary_col)
  qualifier <- get_text(qualifier_col)
  first_value <- first_method <- rep(NA_character_, n)
  entry_present <- !is.na(summaries)
  parsed_entry <- rep(FALSE, n)
  for (i in which(entry_present)) {
    entry <- trimws(sub(";.*$", "", summaries[i]))
    if (nchar(entry) - nchar(gsub(",", "", entry, fixed = TRUE)) != 1L) next
    tokens <- strsplit(entry, ",", fixed = TRUE)[[1L]]
    if (length(tokens) == 2L && all(nzchar(trimws(tokens)))) {
      first_value[i] <- trimws(tokens[1L])
      first_method[i] <- trimws(tokens[2L])
      parsed_entry[i] <- TRUE
    }
  }
  matches <- rep(NA, n)
  known_method <- !is.na(method) & method != "UNKNOWN" & !is.na(first_method) &
    toupper(first_method) != "UNKNOWN"
  matches[known_method] <- method[known_method] == toupper(first_method[known_method])
  raw <- parse_usgs_q(reported, qualifier)
  source <- parse_usgs_q(first_value)
  candidate <- delta <- rep(NA_real_, n)
  status <- rep("not_available_summary", n)
  status[entry_present] <- "unparsed_summary"
  status[parsed_entry] <- "method_information_missing"
  status[parsed_entry & !is.na(matches) & !matches] <- "method_mismatch"
  eligible <- parsed_entry & !is.na(matches) & matches
  status[eligible] <- "reported_coding_needs_review"
  raw_ok <- eligible & raw$validation_status == "usable"
  status[raw_ok] <- "summary_coding_needs_review"
  usable <- raw_ok & source$validation_status == "usable"
  raw_number <- suppressWarnings(as.numeric(reported))
  source_number <- suppressWarnings(as.numeric(first_value))
  for (i in which(usable)) {
    upper_evidence <- source$right_cen[i] && !raw$left_cen[i] &&
      grepl("\\.1{4,5}$", first_value[i]) &&
      abs(round(source_number[i], 2) - raw_number[i]) < 1e-8 &&
      (!raw$right_cen[i] || raw$right_limit[i] != source$right_limit[i])
    if (upper_evidence) {
      counterpart <- if (raw$right_cen[i]) raw$right_limit[i] else raw_number[i]
      candidate[i] <- source_number[i]
      delta[i] <- source$right_limit[i] - counterpart
      status[i] <- "summary_upper_limit_evidence"
    } else if (raw$left_cen[i] != source$left_cen[i] || raw$right_cen[i] != source$right_cen[i]) {
      status[i] <- "censoring_encoding_difference"
    } else {
      candidate[i] <- source_number[i]
      if (raw$left_cen[i]) {
        delta[i] <- source$left_limit[i] - raw$left_limit[i]
      } else if (raw$right_cen[i]) {
        delta[i] <- source$right_limit[i] - raw$right_limit[i]
      } else {
        delta[i] <- source$detected_val[i] - raw$detected_val[i]
      }
      status[i] <- if (delta[i] == 0) "same_reported_value" else if (raw$left_cen[i] || raw$right_cen[i])
        "different_reported_limit" else "different_reported_value"
    }
  }
  out <- tibble::as_tibble(df)
  out$summary_first_value_raw <- first_value
  out$summary_first_method_raw <- first_method
  out$summary_method_matches <- matches
  out$summary_reported_coding_status <- raw$validation_status
  out$summary_entry_coding_status <- ifelse(parsed_entry, source$validation_status, NA_character_)
  out$summary_qvalue_candidate <- candidate
  out$summary_numeric_delta <- delta
  out$summary_precision_status <- status
  out
}

.summary_precision_columns <- function() c(
  "summary_first_value_raw", "summary_first_method_raw", "summary_method_matches",
  "summary_reported_coding_status", "summary_entry_coding_status", "summary_qvalue_candidate",
  "summary_numeric_delta", "summary_precision_status")

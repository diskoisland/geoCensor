#' Turn NGDB reported values and qualifiers into censoring fields
#'
#' Reads the USGS NGDB conventions for nondetects and over-range values and
#' returns one row per input value, ready for the censored fits.
#'
#' @param qvalue Reported values, as numbers or text.
#' @param qualifier Optional qualifier codes, the same length as `qvalue`, for
#'   example `"<"`, `"L"`, `">"` or `"G"`. Case and surrounding spaces are
#'   ignored.
#'
#' @details
#' The rules:
#' * A negative value is a nondetect, with a reporting limit equal to its
#'   absolute value (`-0.5` means below 0.5).
#' * A value ending in `.1111` or `.11111` is above an upper limit; the limit
#'   is the number in front of the suffix (`2000.1111` means above 2000).
#' * Qualifier `<`, `L` or `N` marks a nondetect, with the limit taken from
#'   the value.
#' * Qualifier `>` or `G` marks an over-range value, with the limit taken from
#'   the value.
#' * Anything else with a positive value is an exact measurement.
#'
#' Only blank or missing, `L`, `N`, `<`, `G` and `>` qualifiers are accepted.
#'
#' @return A tibble with `detected_val`, `left_cen`, `left_limit`, `right_cen`,
#'   `right_limit` and `validation_status`. A record that can't be used gets no
#'   value or limits, and `validation_status` says why: `missing_value`,
#'   `invalid_value`, `unknown_qualifier`, `invalid_limit` (zero or negative),
#'   `nonpositive_detection`, or `conflicting_qualifiers` (coded as both below
#'   and above a limit). Usable records are `usable`.
#' @references
#' Archive context (record the version and encoding rules of the actual
#' source export separately):
#' Granitto, M.; Goldman, M. A.; Labay, K.; San Juan, C. A.; Azain, J. S.;
#' Rozinek, T. R. *Geochemical Data for Rock, Sediment, Soil, and Mineral
#' Samples, United States and Territories, 1962 to 2023*;
#' U.S. Geological Survey data release, 2026. \doi{10.5066/P1FXE9GK}
#' @examples
#' # Synthetic reported values: exact, left-censored and right-censored.
#' parsed <- parse_usgs_q(
#'   c("0.12", "-0.05", "10.1111", "2", "0.5", "bad"),
#'   qualifier = c(NA, NA, NA, "G", "L", NA)
#' )
#' parsed
#' @export
parse_usgs_q <- function(qvalue, qualifier = NULL) {
  q_chr <- stringr::str_trim(as.character(qvalue))
  
  # Values ending in .1111 or .11111 are coded upper limits.
  is_upper_suffix <- grepl("\\.1{4,5}$", q_chr)
  upper_num <- suppressWarnings(as.numeric(sub("\\.1{4,5}$", "", q_chr)))
  
  # The plain numeric value; negative means a nondetect.
  q_num <- suppressWarnings(as.numeric(q_chr))
  
  left_by_num <- is.finite(q_num) & q_num < 0
  lod_num     <- abs(q_num)
  
  if (is.null(qualifier)) {
    qualifier <- rep(NA_character_, length(qvalue))
  }
  if (length(qualifier) != length(qvalue)) {
    stop("parse_usgs_q: qualifier must be NULL or the same length as qvalue")
  }
  qualifier <- stringr::str_to_upper(stringr::str_trim(as.character(qualifier)))
  
  qual_left  <- qualifier %in% c("L", "N", "<")
  qual_right <- qualifier %in% c("G", ">")
  
  left_cen  <- left_by_num | qual_left
  right_cen <- is_upper_suffix | qual_right
  
  left_limit  <- ifelse(left_by_num, lod_num,
                        ifelse(qual_left & is.finite(q_num), abs(q_num), NA_real_))
  right_limit <- ifelse(is_upper_suffix, upper_num,
                        ifelse(qual_right & is.finite(q_num), q_num, NA_real_))
  
  both_cen <- left_cen & right_cen
  known_qualifier <- is.na(qualifier) | qualifier %in% c("", "L", "N", "<", "G", ">")
  status <- dplyr::case_when(
    both_cen ~ "conflicting_qualifiers",
    is.na(q_chr) | q_chr == "" ~ "missing_value",
    !is.finite(q_num) ~ "invalid_value",
    !known_qualifier ~ "unknown_qualifier",
    left_cen & (!is.finite(left_limit) | left_limit <= 0) ~ "invalid_limit",
    right_cen & (!is.finite(right_limit) | right_limit <= 0) ~ "invalid_limit",
    !left_cen & !right_cen & q_num <= 0 ~ "nonpositive_detection",
    TRUE ~ "usable"
  )
  invalid <- status != "usable"
  left_cen[invalid] <- FALSE
  right_cen[invalid] <- FALSE
  left_limit[invalid] <- NA_real_
  right_limit[invalid] <- NA_real_
  detected_val <- ifelse(left_cen | right_cen | invalid, NA_real_, q_num)

  tibble::tibble(
    detected_val = detected_val,
    left_cen     = left_cen,
    left_limit   = left_limit,
    right_cen    = right_cen,
    right_limit  = right_limit,
    validation_status = status
  )
}

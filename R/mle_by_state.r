#' Censored lognormal geometric mean for each state
#'
#' Runs [fit_cen_lognorm()] separately for each state, unweighted.
#'
#' @param ag_main Records with `state`, `country` and the censoring columns
#'   (`detected_val`, `left_cen`, `left_limit`, `right_cen`, `right_limit`).
#' @param country_codes Country values counted as the United States
#'   (compared in upper case). Records with no country are kept; records with
#'   no state are dropped.
#'
#' @return One row per state, sorted from highest to lowest geometric mean,
#'   with the columns returned by [fit_cen_lognorm()]: geometric mean,
#'   confidence limits, counts and the state's analytical-method review.
#' @examples
#' # Synthetic concentrations and bounds in ug/kg, not measured state values.
#' value <- c(NA, 40, 60, 85, 110, 150, 210, 330)
#' scale <- rep(c(1, 2), each = 8)
#' x <- data.frame(
#'   state = rep(c("NV", "UT"), each = 8), country = "US",
#'   detected_val = rep(value, 2) * scale,
#'   left_cen = rep(c(TRUE, rep(FALSE, 7)), 2),
#'   left_limit = rep(c(20, rep(NA_real_, 7)), 2) * scale,
#'   right_cen = FALSE, right_limit = NA_real_, amethod = "MS_HF_UT"
#' )
#' mle_by_state(x)[c("state", "n_total", "n_left", "method", "geomean")]
#' @export
mle_by_state <- function(ag_main,
                         country_codes = c("US", "USA", "UNITED STATES", "U.S.")) {
  ag_main %>%
    dplyr::filter(
      is.na(.data$country) | toupper(.data$country) %in% country_codes
    ) %>%
    dplyr::filter(!is.na(.data$state)) %>%
    dplyr::group_by(.data$state) %>%
    dplyr::group_modify(~ fit_cen_lognorm(.x)) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(dplyr::desc(.data$geomean))
}

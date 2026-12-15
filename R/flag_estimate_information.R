#' Flag estimates resting on few exact values
#'
#' Adds the number and share of exact (uncensored) values behind each estimate,
#' and flags estimates where either is low. Estimates and rows are left as they
#' are. The thresholds are review conventions, not requirements for a reliable
#' estimate.
#'
#' @param df Table of estimates with `n_total`, `n_left`, `n_right` and
#'   `geomean`, as returned by [fit_cen_lognorm()].
#' @param min_exact Flag estimates with fewer exact values than this. Default 10.
#' @param min_exact_fraction Flag estimates where the share of exact values is
#'   below this. Default 0.05.
#' @return `df` with these columns added (or recalculated if present):
#'   * `n_exact` and `exact_fraction`.
#'   * `review_few_exact` and `review_low_exact_fraction`.
#'   * `review_status`: `estimate_unavailable` when there is no positive
#'     geometric mean, `review_information` when either flag is set, otherwise
#'     `counts_above_review_thresholds`.
#' @details
#' Exact values are those that are neither left- nor right-censored. (Values
#' above an upper limit are censored but are not nondetects.) With no usable
#' records, `exact_fraction` is missing.
#'
#' These flags only count. They don't assess whether the lognormal model fits,
#' spatial independence, whether samples are comparable, preferential sampling
#' or bias, so clearing them doesn't make an estimate valid. `n_exact` counts
#' how values were coded, not how precise they are; for semi-quantitative
#' methods see [flag_analytical_methods()].
#' @examples
#' # Synthetic summary rows include a missing estimate rather than a zero.
#' estimates <- data.frame(
#'   example = c("many_exact", "few_exact", "no_estimate"),
#'   n_total = c(30, 30, 0), n_left = c(2, 29, 0), n_right = 0,
#'   geomean = c(0.12, 0.006, NA_real_)
#' )
#' review <- flag_estimate_information(estimates)
#' review[c("example", "n_exact", "exact_fraction", "review_status")]
#' @export
flag_estimate_information <- function(df, min_exact = 10, min_exact_fraction = 0.05) {
  required <- c("n_total", "n_left", "n_right", "geomean")
  if (!all(required %in% names(df))) stop("Missing estimate count or geometric mean columns")
  if (!is.numeric(min_exact) || length(min_exact) != 1L || !is.finite(min_exact) ||
      min_exact < 0 || min_exact != floor(min_exact)) stop("min_exact must be one nonnegative whole number")
  if (!is.numeric(min_exact_fraction) || length(min_exact_fraction) != 1L ||
      !is.finite(min_exact_fraction) || min_exact_fraction < 0 || min_exact_fraction > 1) {
    stop("min_exact_fraction must be in [0, 1]")
  }
  for (column in c("n_total", "n_left", "n_right")) {
    value <- df[[column]]
    if (!is.numeric(value) || any(!is.finite(value)) || any(value < 0) || any(value != floor(value))) {
      stop("Observation counts must be finite nonnegative whole numbers")
    }
  }
  if (any(df$n_left + df$n_right > df$n_total)) stop("Censored counts exceed n_total")
  if (!is.numeric(df$geomean)) stop("geomean must be numeric")
  out <- tibble::as_tibble(df)
  out$n_exact <- out$n_total - out$n_left - out$n_right
  out$exact_fraction <- ifelse(out$n_total > 0, out$n_exact / out$n_total, NA_real_)
  out$review_few_exact <- out$n_exact < min_exact
  out$review_low_exact_fraction <- out$exact_fraction < min_exact_fraction
  unavailable <- !is.finite(out$geomean) | out$geomean <= 0
  review <- out$review_few_exact | (!is.na(out$review_low_exact_fraction) & out$review_low_exact_fraction)
  out$review_status <- ifelse(unavailable, "estimate_unavailable",
    ifelse(review, "review_information", "counts_above_review_thresholds"))
  out
}

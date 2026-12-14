.empirical_bound_input <- function(df, weight_col, col_detected, col_left_flag,
    col_left_limit, col_right_flag, col_right_limit, caller) {
  if (!is.data.frame(df)) stop("df must be a data frame", call. = FALSE)
  intervals <- .censored_intervals(df, col_detected, col_left_flag,
    col_left_limit, col_right_flag, col_right_limit, caller)
  w <- rep(1, nrow(df))
  if (!is.null(weight_col)) {
    if (!is.character(weight_col) || length(weight_col) != 1L ||
        is.na(weight_col) || !weight_col %in% names(df))
      stop("Missing weight column", call. = FALSE)
    w <- df[[weight_col]]
    if (!is.numeric(w) || any(!is.finite(w)) || any(w < 0))
      stop("Weights must be numeric, finite, and nonnegative", call. = FALSE)
  }
  usable <- intervals$ok & w > 0
  lo <- intervals$lower[usable]; hi <- intervals$upper[usable]
  exact <- lo == hi; left <- lo == 0; right <- is.infinite(hi)
  n <- sum(usable)
  w <- w[usable]
  if (n) { w <- w / max(w); w <- w / sum(w) }
  method <- .summarize_analytical_methods(df, usable = usable,
    intervals = intervals, include_methods = FALSE)$summary
  support <- dplyr::bind_cols(tibble::tibble(n_input = nrow(df), n_total = n,
    n_excluded = sum(!usable), n_exact = sum(exact), n_left = sum(left),
    n_right = sum(right), weighted = !is.null(weight_col),
    exact_fraction = if (n) mean(exact) else NA_real_,
    weighted_exact_fraction = if (n) sum(w[exact]) else NA_real_,
    weighted_left_fraction = if (n) sum(w[left]) else NA_real_,
    weighted_right_fraction = if (n) sum(w[right]) else NA_real_,
    weight_effective_n = if (n) 1 / sum(w^2) else 0), method)
  list(lower = lo, upper = hi, exact = exact, left = left, right = right,
       weight = w, support = support)
}

#' Share of records in each concentration band, with nondetects as ranges
#'
#' Reports the smallest and largest possible share of records in each
#' concentration band. A nondetect counts towards the smallest share only if
#' its whole interval lies inside the band, and towards the largest share if
#' its interval overlaps the band at all. Nothing is fitted and no nondetect is
#' given a made-up value.
#' @param df Data frame with the standard censoring columns.
#' @param breaks Increasing, non-negative band boundaries. Only the last one may
#'   be `Inf`. Each band includes its lower boundary and excludes its upper one.
#' @param weight_col Optional column of non-negative weights. Records with zero
#'   weight, or that can't be used, are left out; the remaining weights are
#'   rescaled to sum to one.
#' @param col_detected Column of measured (exact) concentrations.
#' @param col_left_flag,col_left_limit Left-censoring flag and reporting limit
#'   (the upper end of the nondetect's interval).
#' @param col_right_flag,col_right_limit Right-censoring flag and the lower end
#'   of the over-range interval.
#' @return A list with two parts:
#'   * `bands`: one row per band with `band_lower`, `band_upper`, `n_lower`,
#'     `n_upper`, `fraction_lower`, `fraction_upper` and `censoring_gap`. Counts
#'     are of usable records with positive weight; fractions use the rescaled
#'     weights. With no usable records, counts are zero and fractions missing.
#'   * `support`: the analytical-method review, as in [censored_cdf_bounds()].
#' @details
#' A nondetect lies somewhere in (0, U) and an over-range value in (L, `Inf`).
#' For example, a report of <0.1 belongs wholly in the band \[0, 0.1) and cannot
#' belong in \[0.1, 0.2). Each record is counted once in each bound.
#'
#' The denominator is every usable record with positive weight, including
#' records outside the requested bands. The largest possible shares need not
#' add up to one, because one nondetect can overlap several bands.
#'
#' The bounds express what the reported intervals leave unresolved in these
#' records, given their weights. They are not confidence intervals, population
#' estimates or a correction for preferential sampling. If bands differ in
#' width, the fractions are still shares of records, not densities.
#'
#' Helsel (2012) supplies environmental-censoring background and Manski
#' (2005) the general partial-identification framework. The calculation
#' here directly bounds the supplied records; see [censored_cdf_bounds()]
#' for its scope and distinction from distribution fitting.
#' @references
#' Helsel, D. R. *Statistics for Censored Environmental Data Using Minitab
#' and R*, 2nd ed.; Wiley: Hoboken, NJ, 2012.
#' \doi{10.1002/9781118162729}
#'
#' Manski, C. F. Partial Identification with Missing Data: Concepts and
#' Findings. *International Journal of Approximate Reasoning* 2005,
#' 39 (2-3), 151-165. \doi{10.1016/j.ijar.2004.10.006}
#' @seealso [censored_quantile_bounds()], [censored_cdf_bounds()]
#' @examples
#' x <- data.frame(detected_val = c(0.1, 0.3, NA),
#'   left_cen = c(FALSE, FALSE, TRUE), left_limit = c(NA, NA, 0.1),
#'   right_cen = FALSE, right_limit = NA_real_)
#' censored_band_bounds(x, c(0, 0.1, 0.2, Inf))$bands
#' @export
censored_band_bounds <- function(df, breaks, weight_col = NULL,
    col_detected = "detected_val", col_left_flag = "left_cen",
    col_left_limit = "left_limit", col_right_flag = "right_cen",
    col_right_limit = "right_limit") {
  if (!is.numeric(breaks) || !is.null(dim(breaks)) || length(breaks) < 2L ||
      anyNA(breaks) || any(breaks < 0) || any(diff(breaks) <= 0) ||
      any(!is.finite(breaks[-length(breaks)])) ||
      (!is.finite(utils::tail(breaks, 1L)) && utils::tail(breaks, 1L) != Inf))
    stop("breaks must be strictly increasing nonnegative boundaries; only the last may be Inf", call. = FALSE)
  x <- .empirical_bound_input(df, weight_col, col_detected, col_left_flag,
    col_left_limit, col_right_flag, col_right_limit, "censored_band_bounds")
  bands <- lapply(seq_len(length(breaks) - 1L), function(i) {
    a <- breaks[i]; b <- breaks[i + 1L]
    numerical <- x$exact & x$lower >= a & x$lower < b
    definite <- numerical | (x$left & a == 0 & x$upper <= b) |
      (x$right & x$lower >= a & is.infinite(b))
    possible <- numerical | (x$left & x$upper > a & b > 0) |
      (x$right & x$lower < b)
    lower <- if (length(x$weight)) sum(x$weight[definite]) else NA_real_
    upper <- if (length(x$weight)) sum(x$weight[possible]) else NA_real_
    tibble::tibble(band_lower = a, band_upper = b,
      n_lower = sum(definite), n_upper = sum(possible),
      fraction_lower = lower, fraction_upper = upper, censoring_gap = upper - lower)
  })
  structure(list(bands = dplyr::bind_rows(bands), support = x$support),
            class = "geocensor_band_bounds")
}

#' Percentiles of the recorded concentrations, with nondetects as ranges
#'
#' Reports each requested percentile as a lower and an upper value, read
#' directly from the records. The two differ only where nondetects or
#' over-range values leave the answer unresolved. Nothing is fitted and no
#' nondetect is given a made-up value.
#' @param df Data frame with the standard censoring columns.
#' @param probs Probabilities between 0 and 1. Their order and any repeats are
#'   kept in the output.
#' @inheritParams censored_band_bounds
#' @return A list with two parts:
#'   * `quantiles`: one row per probability with `probability`, `lower`,
#'     `upper`, `identified` and `bound_status`. `bound_status` is
#'     `identified` when the two ends are equal and finite, `censoring_range`
#'     when they differ but are finite, `unbounded` when the upper end is
#'     infinite, and `no_usable_data` (with missing ends) when there are no
#'     usable records.
#'   * `support`: the analytical-method review and weight shares.
#' @details
#' The lower bound treats every nondetect as being at the bottom of its range
#' (zero) and every over-range value as at its limit. The upper bound treats
#' nondetects as at their reporting limit and over-range values as infinite.
#' Each bound is the first value whose cumulative weight reaches the requested
#' probability, with no interpolation.
#' Probability 0 gives the smallest value and probability 1 the largest.
#'
#' Adding up many weights can leave a tiny rounding error, so the cumulative
#' weight is compared with a tolerance of eight machine epsilons relative to
#' the probability. This stops rounding alone from moving a percentile to the
#' next record. Because the tolerance scales with the probability, small
#' probabilities are never treated as zero.
#'
#' The bounds need not be values that actually occur in the data. `identified`
#' only means the censoring doesn't affect that percentile of these records,
#' not that the population percentile is known exactly. These bounds are not
#' confidence intervals.
#'
#' Helsel (2012) supplies environmental-censoring background and Manski
#' (2005) the general partial-identification framework. The calculation
#' here directly bounds the supplied records; see [censored_cdf_bounds()]
#' for its scope and distinction from distribution fitting.
#' @references
#' Helsel, D. R. *Statistics for Censored Environmental Data Using Minitab
#' and R*, 2nd ed.; Wiley: Hoboken, NJ, 2012.
#' \doi{10.1002/9781118162729}
#'
#' Manski, C. F. Partial Identification with Missing Data: Concepts and
#' Findings. *International Journal of Approximate Reasoning* 2005,
#' 39 (2-3), 151-165. \doi{10.1016/j.ijar.2004.10.006}
#' @seealso [censored_band_bounds()], [censored_cdf_bounds()]
#' @examples
#' x <- data.frame(detected_val = c(1, 2, NA),
#'   left_cen = c(FALSE, FALSE, TRUE), left_limit = c(NA, NA, 0.5),
#'   right_cen = FALSE, right_limit = NA_real_)
#' censored_quantile_bounds(x, c(0, 0.1, 0.5, 1))$quantiles
#' @export
censored_quantile_bounds <- function(df, probs = c(0, .01, .05, .1, .25,
    .5, .75, .9, .95, .99, 1), weight_col = NULL,
    col_detected = "detected_val", col_left_flag = "left_cen",
    col_left_limit = "left_limit", col_right_flag = "right_cen",
    col_right_limit = "right_limit") {
  if (!is.numeric(probs) || !is.null(dim(probs)) || !length(probs) ||
      any(!is.finite(probs)) || any(probs < 0 | probs > 1))
    stop("probs must contain finite probabilities in [0, 1]", call. = FALSE)
  x <- .empirical_bound_input(df, weight_col, col_detected, col_left_flag,
    col_left_limit, col_right_flag, col_right_limit, "censored_quantile_bounds")
  endpoints <- function(v) {
    if (!length(v)) return(rep(NA_real_, length(probs)))
    o <- order(v); v <- v[o]; cs <- cumsum(x$weight[o]); cs[length(cs)] <- 1
    vapply(probs, function(p) {
      if (p == 0) return(v[1L])
      if (p == 1) return(v[length(v)])
      tolerance <- 8 * .Machine$double.eps * p
      v[which(cs >= p - tolerance)[1L]]
    }, numeric(1))
  }
  lower <- endpoints(x$lower); upper <- endpoints(x$upper)
  same <- !is.na(lower) & !is.na(upper) & is.finite(lower) & lower == upper
  status <- ifelse(is.na(lower) | is.na(upper), "no_usable_data",
    ifelse(!is.finite(upper), "unbounded", ifelse(same, "identified", "censoring_range")))
  identified <- ifelse(is.na(lower) | is.na(upper), NA, same)
  structure(list(quantiles = tibble::tibble(probability = probs, lower = lower,
    upper = upper, identified = identified, bound_status = status),
    support = x$support), class = "geocensor_quantile_bounds")
}

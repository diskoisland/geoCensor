#' Add simple substituted values for censored results
#'
#' Adds a single value per record for quick plots and tables: half the
#' reporting limit for a nondetect, the upper limit for an over-range value,
#' and the measured value otherwise. Use the censored fits, not these columns,
#' for estimates.
#'
#' @param df Data with `detected_val`, `left_cen`, `left_limit`, `right_cen`
#'   and `right_limit`, in ug/kg.
#'
#' @return `df` with `val_sub_ugkg` and `val_sub_mgkg` added.
#' @examples
#' # Synthetic values in ug/kg: exact, left-censored and right-censored.
#' x <- data.frame(
#'   detected_val = c(100, NA, NA),
#'   left_cen = c(FALSE, TRUE, FALSE), left_limit = c(NA, 50, NA),
#'   right_cen = c(FALSE, FALSE, TRUE), right_limit = c(NA, NA, 1000)
#' )
#' quick_plot_values <- add_substitution(x)
#' quick_plot_values[c("left_cen", "left_limit", "right_cen", "right_limit",
#'                     "val_sub_ugkg", "val_sub_mgkg")]
#' # The added values are substitutions; the original flags and bounds remain.
#' @export
add_substitution <- function(df) {
  df %>%
    dplyr::mutate(
      val_sub_ugkg = dplyr::case_when(
        .data$left_cen  & is.finite(.data$left_limit)  & .data$left_limit  > 0 ~ 0.5 * .data$left_limit, # half the reporting limit
        .data$right_cen & is.finite(.data$right_limit) & .data$right_limit > 0 ~ .data$right_limit,       # the upper limit
        TRUE ~ .data$detected_val
      ),
      val_sub_mgkg = .data$val_sub_ugkg / 1000
    )
}

#' Censored lognormal fit with fitted percentiles
#'
#' Fits the same censored lognormal as [fit_cen_lognorm()] and also reports the
#' fitted distribution's parameters and percentiles. Inputs are in ug/kg;
#' concentrations in the output are in mg/kg.
#'
#' @param df Data with `detected_val`, `left_cen`, `left_limit`, `right_cen`
#'   and `right_limit`, in ug/kg.
#' @param probs Percentiles to report, as unique probabilities from 0 to 1.
#'   Default `c(0.1, 0.5, 0.9, 0.95, 0.99)`. Probability 0.5 is the `median`
#'   column; the others are named `p10`, `p90` and so on.
#'
#' @details
#' Records are checked and the fit is guarded exactly as in
#' [fit_cen_lognorm()]. A fit needs at least six usable records, including two
#' exact values; nondetects are not required. Unusable limits are left out and
#' conflicting flags are errors. If the fit errors, warns or gives invalid
#' parameters, no fitted values are reported. The minimum counts keep the
#' arithmetic stable; they don't make the estimate reliable.
#'
#' Confidence limits assume independent samples from a lognormal distribution.
#' They don't account for spatial dependence or preferential sampling.
#'
#' @return A one-row tibble with:
#'   * `method`: `"MLE"` on success, `"insufficient_data"` or `"failed_fit"`.
#'   * Record counts.
#'   * `meanlog` (log of ug/kg) and `sdlog`.
#'   * `geomean`, `ci_low`, `ci_high`, `median` and the requested percentiles,
#'     in mg/kg. The median is always included. All are `NA` when the fit
#'     isn't available.
#'   * The analytical-method review columns, last; see [fit_cen_lognorm()] and
#'     [flag_analytical_methods()].
#' @examples
#' # Synthetic concentrations and reporting bounds, in ug/kg.
#' x <- data.frame(
#'   detected_val = c(NA, NA, 40, 60, 85, 110, 150, 210, 330, NA),
#'   left_cen = c(TRUE, TRUE, rep(FALSE, 8)),
#'   left_limit = c(20, 30, rep(NA_real_, 8)),
#'   right_cen = c(rep(FALSE, 9), TRUE),
#'   right_limit = c(rep(NA_real_, 9), 500),
#'   amethod = "MS_HF_UT"
#' )
#' fit <- fit_lognorm_with_quants(x, probs = c(0.1, 0.5, 0.9))
#' fit[c("method", "n_total", "geomean", "p10", "median", "p90")]
#' # These fitted concentrations are in mg/kg; input bounds were not substituted.
#' @export
fit_lognorm_with_quants <- function(df, probs = c(0.1, 0.5, 0.9, 0.95, 0.99)) {
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1) || anyDuplicated(probs)) {
    stop("probs must be unique finite numeric probabilities between zero and one")
  }
  quantile_names <- paste0("p", probs[probs != 0.5] * 100)
  if (anyDuplicated(quantile_names)) stop("probs must produce distinct quantile names")
  intervals <- .censored_intervals(df, "detected_val", "left_cen", "left_limit",
    "right_cen", "right_limit", "fit_lognorm_with_quants")
  enough <- intervals$n_total >= 6 && intervals$n_exact >= 2
  fit <- if (enough) .fit_validated_censored_lognormal(
    intervals$lower[intervals$ok], intervals$upper[intervals$ok],
    rep(1, intervals$n_total)
  ) else NULL
  method <- if (!enough) "insufficient_data" else if (is.null(fit)) "failed_fit" else "MLE"
  meanlog <- sdlog <- se_meanlog <- NA_real_
  if (!is.null(fit)) {
    meanlog <- unname(stats::coef(fit)[1L])
    sdlog <- fit$scale
    se_meanlog <- sqrt(stats::vcov(fit)[1L, 1L])
  }
  z <- stats::qnorm(0.975)
  out <- tibble::tibble(
    method = method, n_total = intervals$n_total,
    n_left = intervals$n_left, n_right = intervals$n_right,
    meanlog = meanlog, sdlog = sdlog, geomean = exp(meanlog) / 1000,
    ci_low = exp(meanlog - z * se_meanlog) / 1000,
    ci_high = exp(meanlog + z * se_meanlog) / 1000,
    median = exp(meanlog) / 1000
  )
  values <- if (is.null(fit)) rep(NA_real_, length(quantile_names)) else
    stats::qlnorm(probs[probs != 0.5], meanlog = meanlog, sdlog = sdlog) / 1000
  for (i in seq_along(quantile_names)) out[[quantile_names[i]]] <- values[i]
  # With the default percentiles, keep the column order users already rely on.
  if (identical(probs, c(0.1, 0.5, 0.9, 0.95, 0.99))) {
    out <- out[, c("method", "n_total", "n_left", "n_right", "meanlog", "sdlog",
      "geomean", "ci_low", "ci_high", "p10", "median", "p90", "p95", "p99")]
  }
  dplyr::bind_cols(out, .summarize_analytical_methods(df, intervals = intervals, include_methods = FALSE)$summary)
}

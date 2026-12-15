#' Fit a lognormal distribution to censored concentrations
#'
#' Estimates the geometric mean of concentrations that include nondetects
#' (left-censored) and over-range values (right-censored), by maximum
#' likelihood. Nondetects are kept as intervals, not replaced by a fraction of
#' the reporting limit.
#'
#' @param df Data frame with the censoring columns.
#' @param col_detected Column of measured (exact) values.
#' @param col_left_flag Logical column marking left-censored records.
#' @param col_left_limit Reporting limit for each left-censored record.
#' @param col_right_flag Logical column marking right-censored records.
#' @param col_right_limit Upper reporting limit for each right-censored record.
#' @param weight_col Optional column of non-negative weights, for example from
#'   [cell_declustering_weights()]. Rows with zero weight are left out. With
#'   weights, confidence limits are not reported, because the usual model
#'   intervals don't account for spatial dependence between samples.
#'
#' @details
#' A fit needs at least six usable records, including at least two exact
#' values. Data with no censoring, or with right censoring only, are fine.
#'
#' Records that can't be used are left out rather than guessed at: a censored
#' record with a missing, zero, negative or non-finite limit is excluded even
#' if it also has a numeric value. A record flagged as both left- and
#' right-censored is an error. A missing flag counts as `FALSE`.
#'
#' When a fit isn't possible the geometric mean and confidence limits are
#' missing, and `method` says why:
#' * `"insufficient_data"`: too few usable records.
#' * `"failed_fit"`: the fit raised an error or warning, or gave invalid
#'   parameters. This includes the case where every usable record is consistent
#'   with one single exact value. The likelihood then has no proper maximum
#'   (the fitted spread collapses to zero), so the result is reported as failed
#'   even if the solver claims success.
#'
#' Confidence limits from an unweighted fit assume independent samples and a
#' lognormal distribution. They don't account for spatial dependence or
#' preferential sampling. The minimum record counts are there to keep the
#' arithmetic stable; they are not a guarantee that the estimate is reliable.
#'
#' A nondetect is stored as the interval (0, limit). For the lognormal fit it is
#' passed to [survival::survreg()] with an open lower end, the coding that
#' every supported version of the survival package accepts.
#' @seealso [survival::Surv()]
#'
#' @return A tibble with `n_total`, `n_left`, `n_right`, `geomean`, `ci_low`,
#'   `ci_high` and `method`, followed by the analytical-method review counts and
#'   status from [flag_analytical_methods()]. These use the `amethod` column
#'   when present; otherwise the method is reported as unresolved. The counts
#'   describe the records that went into the fit (including insufficient or
#'   failed fits) and leave out zero-weight rows.
#'
#' @references
#' Helsel, D. R. *Statistics for Censored Environmental Data Using Minitab
#' and R*, 2nd ed.; Wiley: Hoboken, NJ, 2012.
#' \doi{10.1002/9781118162729}
#'
#' Helsel, D. R. (1990). Less than obvious: Statistical treatment of data below
#' the detection limit. *Environmental Science & Technology*, 24(12),
#' 1766-1774. \doi{10.1021/es00082a001}
#'
#' Therneau, T. M. A Package for Survival Analysis in R. R package
#' `survival`, used here for the interval-censored lognormal fit
#' ([survival::survreg()]). \url{https://CRAN.R-project.org/package=survival}
#'
#' Therneau, T. M. and Grambsch, P. M. (2000). *Modeling Survival Data:
#' Extending the Cox Model*. Springer, New York.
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
#' fit_cen_lognorm(x)[c("method", "n_total", "n_left", "n_right", "geomean")]
#' # All-nondetect data retain a missing estimate.
#' all_nd <- data.frame(detected_val = NA_real_, left_cen = TRUE,
#'   left_limit = rep(50, 6), right_cen = FALSE, right_limit = NA_real_,
#'   amethod = "MS_HF_UT")
#' fit_cen_lognorm(all_nd)[c("method", "n_total", "geomean")]
#' @export
fit_cen_lognorm <- function(
    df,
    col_detected    = "detected_val",
    col_left_flag   = "left_cen",
    col_left_limit  = "left_limit",
    col_right_flag  = "right_cen",
    col_right_limit = "right_limit",
    weight_col = NULL
) {
  intervals <- .censored_intervals(
    df, col_detected, col_left_flag, col_left_limit,
    col_right_flag, col_right_limit, "fit_cen_lognorm"
  )
  observation_weights <- rep(1, nrow(df))
  if (!is.null(weight_col)) {
    if (!is.character(weight_col) || length(weight_col) != 1L ||
        is.na(weight_col) || !weight_col %in% names(df)) stop("Missing weight column")
    observation_weights <- df[[weight_col]]
    if (!is.numeric(observation_weights) || any(!is.finite(observation_weights)) ||
        any(observation_weights < 0)) stop("Weights must be numeric, finite, and nonnegative")
    intervals$ok <- intervals$ok & observation_weights > 0
    intervals$n_total <- sum(intervals$ok)
    intervals$n_left <- sum(intervals$ok & intervals$lower == 0, na.rm = TRUE)
    intervals$n_right <- sum(intervals$ok & is.infinite(intervals$upper), na.rm = TRUE)
    intervals$n_exact <- intervals$n_total - intervals$n_left - intervals$n_right
  }
  n_ok <- intervals$n_total
  n_left <- intervals$n_left
  n_right <- intervals$n_right
  n_exact <- intervals$n_exact
  lower <- intervals$lower
  upper <- intervals$upper
  ok <- intervals$ok
  method_summary <- .summarize_analytical_methods(df, intervals = intervals, include_methods = FALSE)$summary
  finish <- function(out) dplyr::bind_cols(out, method_summary)

  if (n_ok < 6 || n_exact < 2) {
    return(finish(tibble::tibble(
      n_total = n_ok,
      n_left  = n_left,
      n_right = n_right,
      geomean = NA_real_,
      ci_low  = NA_real_,
      ci_high = NA_real_,
      method  = "insufficient_data"
    )))
  }
  
  # Rescale the weights to average one over the usable records. Only their
  # relative sizes affect the estimate, and equal weights then reproduce the
  # unweighted fit exactly.
  fit_weights <- observation_weights[ok] / max(observation_weights[ok])
  fit_weights <- fit_weights / sum(fit_weights) * n_ok
  fit <- .fit_validated_censored_lognormal(lower[ok], upper[ok], fit_weights)
  if (is.null(fit)) {
    return(finish(tibble::tibble(
      n_total = n_ok, n_left = n_left, n_right = n_right,
      geomean = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
      method = "failed_fit"
    )))
  }

  meanlog    <- unname(stats::coef(fit)[1])
  se_meanlog <- sqrt(stats::vcov(fit)[1, 1])
  z          <- stats::qnorm(0.975)
  
  finish(tibble::tibble(
    n_total = n_ok,
    n_left  = n_left,
    n_right = n_right,
    geomean = exp(meanlog),
    ci_low  = if (is.null(weight_col)) exp(meanlog - z * se_meanlog) else NA_real_,
    ci_high = if (is.null(weight_col)) exp(meanlog + z * se_meanlog) else NA_real_,
    method  = if (is.null(weight_col)) "survreg_lognormal_MLE_L+R" else "weighted_survreg_lognormal"
  ))
}


# Runs survreg and returns NULL instead of a fit that can't be trusted: one
# that errors, warns, or has non-finite or degenerate parameters. Callers have
# already checked the censoring intervals and the minimum record counts.
.fit_validated_censored_lognormal <- function(lower, upper, weights) {
  if (.censored_zero_scale_boundary(lower, upper)) return(NULL)
  tryCatch(
    withCallingHandlers({
      fit <- survival::survreg(
        .survreg_interval_response(lower, upper, "lognormal") ~ 1,
        dist = "lognormal", weights = weights
      )
      valid <- all(is.finite(stats::coef(fit))) &&
        is.finite(fit$scale) && fit$scale > 0 &&
        all(is.finite(stats::vcov(fit))) && stats::vcov(fit)[1, 1] > 0
      if (valid) fit else NULL
    }, warning = function(w) stop(conditionMessage(w), call. = FALSE)),
    error = function(e) NULL
  )
}

# TRUE when every record is consistent with one single value: at least one
# exact record, and all the intervals overlap at that one point. The likelihood
# then keeps increasing as the fitted spread shrinks towards zero, so there is
# no proper estimate. Only exact equality counts; no rounding tolerance is
# assumed.
.censored_zero_scale_boundary <- function(lower, upper) {
  length(lower) > 0L && any(lower == upper) && max(lower) == min(upper)
}

#' Share of records at or below each concentration, with nondetects as ranges
#'
#' For each threshold concentration, reports the smallest and largest possible
#' share of records at or below it (the empirical cumulative distribution).
#' Nondetects and over-range values keep their limits instead of being given
#' made-up values, and no distribution is fitted. Optional weights, such as
#' declustering weights, can be applied.
#'
#' @param df Data frame with the standard censoring columns.
#' @param thresholds Positive concentrations, in the same units as `df`.
#'   Results are given for the sorted, unique thresholds.
#' @param weight_col Optional column of non-negative weights. Rows with zero
#'   weight are left out, and the rest are rescaled to sum to one.
#' @param col_detected Column of exact values.
#' @param col_left_flag,col_left_limit Left-censoring flag and reporting limit.
#' @param col_right_flag,col_right_limit Right-censoring flag and lower limit.
#' @return An object of class `geocensor_cdf_bounds`, a list with:
#'   * `cdf`: `threshold`, `cdf_lower`, `cdf_upper` and `censoring_gap` (the
#'     difference). All missing if no records are usable.
#'   * `support`: usable and excluded counts, shares of records and of weight
#'     by censoring type, the Kish effective sample size of the weights, and the
#'     analytical-method review from [flag_analytical_methods()]. Counts are of
#'     records, not of weight, and leave out unusable and zero-weight rows.
#' @details
#' At a threshold t:
#' * An exact value at or below t counts in both bounds.
#' * A nondetect counts in the lower bound when its limit is at or below t,
#'   and in the upper bound at any positive t (it could be close to zero).
#' * An over-range value never counts in the lower bound, and counts in the
#'   upper bound only when its limit is strictly below t.
#'
#' The bounds describe these records, given their reported limits and weights.
#' They are not confidence intervals, bounds on the population distribution, a
#' goodness-of-fit test, or a correction for preferential sampling. Even where
#' the two bounds coincide, sampling and spatial uncertainty remain, and the
#' weights don't supply concentrations for unsampled cells. Use one sampling
#' medium and domain at a time.
#'
#' Censored records with unusable limits are left out by the same rules as
#' [fit_cen_lognorm()]. "Exact" means coded as uncensored, not verified as
#' precise, so method concerns stay visible in `support` even when the bounds
#' coincide. Semi-quantitative reporting classes are not turned into ranges.
#'
#' Helsel (2012) provides background on environmental censoring. Manski
#' (2005) describes partial identification when information leaves a range
#' of possible values. Here the bounds are calculated directly from the
#' supplied intervals and weights; neither a population distribution nor
#' a nonparametric maximum-likelihood distribution is fitted.
#' @seealso [plot_censored_cdf_bounds()], [declustering_sensitivity()]
#' @references
#' Helsel, D. R. *Statistics for Censored Environmental Data Using Minitab
#' and R*, 2nd ed.; Wiley: Hoboken, NJ, 2012.
#' \doi{10.1002/9781118162729}
#'
#' Manski, C. F. Partial Identification with Missing Data: Concepts and
#' Findings. *International Journal of Approximate Reasoning* 2005,
#' 39 (2-3), 151-165. \doi{10.1016/j.ijar.2004.10.006}
#'
#' Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#' @examples
#' # Synthetic exact values, one nondetect and one over-range result, in ug/kg.
#' x <- data.frame(
#'   detected_val = c(40, 80, 120, NA, NA),
#'   left_cen = c(FALSE, FALSE, FALSE, TRUE, FALSE),
#'   left_limit = c(NA, NA, NA, 100, NA),
#'   right_cen = c(FALSE, FALSE, FALSE, FALSE, TRUE),
#'   right_limit = c(NA, NA, NA, NA, 500),
#'   amethod = "MS_HF_UT"
#' )
#' x$weight <- c(1, 1, 2, 1, 1)
#' bounds <- censored_cdf_bounds(x, thresholds = c(25, 50, 100, 200, 1000),
#'                               weight_col = "weight")
#' bounds$cdf
#' bounds$support[c("n_total", "n_exact", "n_left", "n_right", "weighted")]
#' @export
censored_cdf_bounds <- function(df, thresholds, weight_col = NULL,
    col_detected = "detected_val", col_left_flag = "left_cen",
    col_left_limit = "left_limit", col_right_flag = "right_cen",
    col_right_limit = "right_limit") {
  if (!is.numeric(thresholds) || !length(thresholds) ||
      any(!is.finite(thresholds)) || any(thresholds <= 0)) {
    stop("thresholds must contain positive finite concentrations")
  }
  thresholds <- sort(unique(thresholds))
  intervals <- .censored_intervals(df, col_detected, col_left_flag,
    col_left_limit, col_right_flag, col_right_limit, "censored_cdf_bounds")
  weights <- rep(1, nrow(df))
  if (!is.null(weight_col)) {
    if (!is.character(weight_col) || length(weight_col) != 1L ||
        is.na(weight_col) || !weight_col %in% names(df)) stop("Missing weight column")
    weights <- df[[weight_col]]
    if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0))
      stop("Weights must be numeric, finite, and nonnegative")
  }
  usable <- intervals$ok & weights > 0
  method_summary <- .summarize_analytical_methods(df, usable = usable,
    intervals = intervals, include_methods = FALSE)$summary
  lower <- intervals$lower[usable]; upper <- intervals$upper[usable]
  exact <- lower == upper; left <- lower == 0; right <- is.infinite(upper)
  n <- sum(usable)
  if (n) {
    weights <- weights[usable] / max(weights[usable])
    weights <- weights / sum(weights)
    # Cumulative weight at each threshold, read off sorted values. This avoids
    # building a records-by-thresholds matrix.
    mass_at <- function(values, mass, strict = FALSE) {
      if (!length(values)) return(rep(0, length(thresholds)))
      order <- order(values)
      cumulative <- c(0, cumsum(mass[order]))
      cumulative[findInterval(thresholds, values[order], left.open = strict) + 1L]
    }
    exact_mass <- mass_at(lower[exact], weights[exact])
    minimum <- exact_mass + mass_at(upper[left], weights[left])
    maximum <- exact_mass + sum(weights[left]) +
      mass_at(lower[right], weights[right], strict = TRUE)
    minimum <- pmin(1, pmax(0, minimum))
    maximum <- pmin(1, pmax(minimum, maximum))
    fractions <- c(sum(weights[exact]), sum(weights[left]), sum(weights[right]))
  } else {
    minimum <- maximum <- rep(NA_real_, length(thresholds))
    fractions <- rep(NA_real_, 3L)
    weights <- numeric()
  }
  structure(list(
    cdf = tibble::tibble(threshold = thresholds, cdf_lower = minimum,
      cdf_upper = maximum, censoring_gap = maximum - minimum),
    support = dplyr::bind_cols(tibble::tibble(n_input = nrow(df), n_total = n,
      n_excluded = sum(!usable), n_exact = sum(exact), n_left = sum(left),
      n_right = sum(right), weighted = !is.null(weight_col),
      exact_fraction = if (n) mean(exact) else NA_real_,
      weighted_exact_fraction = fractions[1L], weighted_left_fraction = fractions[2L],
      weighted_right_fraction = fractions[3L],
      weight_effective_n = if (n) 1 / sum(weights^2) else 0), method_summary)),
    class = "geocensor_cdf_bounds")
}

#' Plot the cumulative-share bounds from censored data
#'
#' Draws the result of [censored_cdf_bounds()]: at each threshold, a vertical
#' range from the smallest to the largest possible share of records at or
#' below it. The range is the uncertainty left by censoring. Nothing is
#' imputed, fitted or interpolated between thresholds.
#'
#' @param bounds Result of [censored_cdf_bounds()].
#' @param unit_label Concentration unit for the axis label. Default `"ug/kg"`.
#' @param title Plot title; use it to name the medium and domain.
#' @return A ggplot object. No confidence band is drawn.
#' @details
#' The plot describes the records and weights supplied. A narrow range doesn't
#' mean the population value is known precisely.
#'
#' Thresholds are shown on a log10 axis. Choose enough thresholds to cover the
#' concentrations you care about; every usable record contributes at every
#' threshold.
#'
#' The caption reports the analytical-method review counts. Results saved by
#' older versions lack these counts; the caption then says the method
#' information is unavailable rather than guessing.
#' @examples
#' # Synthetic exact values, one nondetect and one over-range result, in ug/kg.
#' x <- data.frame(
#'   detected_val = c(40, 80, 120, NA, NA),
#'   left_cen = c(FALSE, FALSE, FALSE, TRUE, FALSE),
#'   left_limit = c(NA, NA, NA, 100, NA),
#'   right_cen = c(FALSE, FALSE, FALSE, FALSE, TRUE),
#'   right_limit = c(NA, NA, NA, NA, 500),
#'   amethod = "MS_HF_UT"
#' )
#' bounds <- censored_cdf_bounds(x, thresholds = c(25, 50, 100, 200, 1000))
#' plot_censored_cdf_bounds(bounds, unit_label = "ug/kg",
#'                          title = "Synthetic soil records")
#' @export
plot_censored_cdf_bounds <- function(bounds, unit_label = "ug/kg",
    title = "Empirical CDF censoring bounds") {
  if (!inherits(bounds, "geocensor_cdf_bounds") ||
      !all(c("cdf", "support") %in% names(bounds))) stop("Provide censored_cdf_bounds() output")
  support <- bounds$support
  if (support$n_total < 1L) stop("No usable observations to plot")
  subtitle <- sprintf("Usable = %d; exact = %d; left = %d; right = %d\nExact share of weight = %.2f%%",
    support$n_total, support$n_exact, support$n_left, support$n_right,
    100 * support$weighted_exact_fraction)
  ggplot2::ggplot(bounds$cdf, ggplot2::aes(x = .data$threshold)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$cdf_lower, ymax = .data$cdf_upper),
      color = "grey55", alpha = .45, linewidth = .55) +
    ggplot2::geom_point(ggplot2::aes(y = .data$cdf_lower, color = "Minimum"), size = 1) +
    ggplot2::geom_point(ggplot2::aes(y = .data$cdf_upper, color = "Maximum"), size = 1.3, shape = 1) +
    ggplot2::scale_color_manual(values = c(Minimum = "#2166ac", Maximum = "#b35806"),
      breaks = c("Minimum", "Maximum"), name = "Possible empirical CDF") +
    ggplot2::scale_x_log10(name = paste0("Concentration (", unit_label, ")")) +
    ggplot2::scale_y_continuous(name = "Cumulative fraction of observation weight",
      limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(title = title, subtitle = subtitle,
      caption = paste("Censoring bounds for the observed records;\nsampling and spatial uncertainty are additional.",
        .method_review_caption(support, support$n_total), sep = "\n")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

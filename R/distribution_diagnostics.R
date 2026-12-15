.censored_intervals <- function(df,
                                col_detected,
                                col_left_flag,
                                col_left_limit,
                                col_right_flag,
                                col_right_limit,
                                caller) {
  req <- c(col_detected, col_left_flag, col_left_limit,
           col_right_flag, col_right_limit)
  if (!all(req %in% names(df))) {
    stop(caller, ": Missing columns: ",
         paste(req[!req %in% names(df)], collapse = ", "))
  }

  detected_val <- df[[col_detected]]
  left_flag    <- df[[col_left_flag]]
  right_flag   <- df[[col_right_flag]]
  left_limit   <- df[[col_left_limit]]
  right_limit  <- df[[col_right_limit]]

  left_cen  <- as.logical(left_flag)
  right_cen <- as.logical(right_flag)
  left_cen[is.na(left_cen)] <- FALSE
  right_cen[is.na(right_cen)] <- FALSE

  if (any(left_cen & right_cen)) {
    stop(caller, ": rows cannot be both left- and right-censored")
  }

  is_left  <- left_cen & is.finite(left_limit) & left_limit > 0
  is_right <- right_cen & is.finite(right_limit) & right_limit > 0
  is_exact <- is.finite(detected_val) & detected_val > 0 & !left_cen & !right_cen

  n <- nrow(df)
  lower <- upper <- rep(NA_real_, n)

  lower[is_left]  <- 0
  upper[is_left]  <- left_limit[is_left]

  lower[is_right] <- right_limit[is_right]
  upper[is_right] <- Inf

  lower[is_exact] <- detected_val[is_exact]
  upper[is_exact] <- detected_val[is_exact]

  ok <- is_left | is_right | is_exact

  list(
    lower = lower,
    upper = upper,
    ok = ok,
    n_total = sum(ok),
    n_left = sum(is_left[ok]),
    n_right = sum(is_right[ok]),
    n_exact = sum(is_exact[ok])
  )
}

# Nondetects are stored as the interval (0, U). Distributions that only allow
# positive values (lognormal, Weibull and so on) must get an open lower end (NA)
# instead of 0, because older versions of survival reject log(0). Distributions
# on the whole real line keep the recorded 0, so their likelihood is unchanged.
.survreg_interval_response <- function(lower, upper, distribution) {
  positive <- c("weibull", "exponential", "rayleigh", "loggaussian",
                "lognormal", "loglogistic")
  if (distribution %in% positive) lower[lower == 0] <- NA_real_
  survival::Surv(lower, upper, type = "interval2")
}

#' Compare how well different distributions fit censored data
#'
#' Fits several distributions (lognormal, Weibull and log-logistic by default)
#' to the same censored concentrations with [survival::survreg()] and ranks
#' them by AIC. Use it to check whether the lognormal assumption holds up
#' against reasonable alternatives.
#'
#' @param df Data frame with the censoring columns.
#' @param distributions `survreg` distribution names to compare. Default
#'   `c("lognormal", "weibull", "loglogistic")`.
#' @param col_detected Column of exact values.
#' @param col_left_flag Logical column marking nondetects.
#' @param col_left_limit Reporting limit for each nondetect.
#' @param col_right_flag Logical column marking over-range values.
#' @param col_right_limit Upper limit for each over-range value.
#' @param min_total Minimum usable records needed to fit.
#' @param min_exact Minimum exact values needed to fit.
#'
#' @return A tibble with one row per distribution: record counts,
#'   log-likelihood, degrees of freedom, AIC, difference from the best AIC,
#'   Akaike weight, whether it is the best fit, whether it converged, and any
#'   warning or error message. The analytical-method review columns are added
#'   to every row, including failed fits; their counts are of usable records,
#'   not of successful fits.
#' @details
#' A fit that warns or gives non-finite parameters is marked as not converged
#' and left out of the AIC differences, weights and best-fit choice; its raw
#' AIC is still shown. Records are checked as in [fit_cen_lognorm()]: unusable
#' limits are left out and contradictory flags are errors.
#'
#' If every record is consistent with one single exact value, distributions
#' with a fitted spread have no proper estimate; they are left out with the
#' message `zero_scale_boundary`. The exponential and Rayleigh distributions,
#' whose spread is fixed, are fitted as usual. Values are never rounded or
#' dropped to avoid this.
#'
#' Distributions that only allow positive values are given nondetects as
#' intervals with an open lower end, so they put no probability below zero.
#' Distributions on the whole real line keep the recorded zero as the lower
#' end. The data themselves are unchanged.
#'
#' The lowest AIC is the best-supported of the candidates on these data, not
#' proof that it is the true distribution. Rankings depend on the reported
#' censoring codes, and a winning distribution doesn't settle method concerns,
#' measurement precision or independence. No reporting-class bounds are
#' inferred.
#' @examples
#' # Synthetic quantile grid, with low and high values retained as bounds.
#' value <- stats::qlnorm(stats::ppoints(40), meanlog = log(100), sdlog = 0.6)
#' left <- value < 50
#' right <- value > 250
#' x <- data.frame(
#'   detected_val = ifelse(left | right, NA_real_, value),
#'   left_cen = left, left_limit = ifelse(left, 50, NA_real_),
#'   right_cen = right, right_limit = ifelse(right, 250, NA_real_),
#'   amethod = "MS_HF_UT"
#' )
#' fits <- compare_censored_distributions(x)
#' fits[c("distribution", "n_total", "AIC", "delta_AIC", "converged")]
#' # An AIC ranking compares these candidates; it does not verify a population model.
#' @export
compare_censored_distributions <- function(
    df,
    distributions = c("lognormal", "weibull", "loglogistic"),
    col_detected    = "detected_val",
    col_left_flag   = "left_cen",
    col_left_limit  = "left_limit",
    col_right_flag  = "right_cen",
    col_right_limit = "right_limit",
    min_total = 6,
    min_exact = 2
) {
  if (!is.character(distributions) || !length(distributions) ||
      anyNA(distributions) || any(!nzchar(distributions)) ||
      anyDuplicated(distributions)) {
    stop("distributions must be a nonempty character vector of unique names")
  }
  for (value in list(min_total = min_total, min_exact = min_exact)) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        !is.finite(value) || value < 1 || value != floor(value)) {
      stop("min_total and min_exact must be positive whole numbers")
    }
  }

  intervals <- .censored_intervals(
    df = df,
    col_detected = col_detected,
    col_left_flag = col_left_flag,
    col_left_limit = col_left_limit,
    col_right_flag = col_right_flag,
    col_right_limit = col_right_limit,
    caller = "compare_censored_distributions"
  )

  insufficient <- intervals$n_total < min_total || intervals$n_exact < min_exact

  fit_one <- function(dist) {
    supported <- c(
      "extreme", "logistic", "gaussian", "weibull", "exponential",
      "rayleigh", "loggaussian", "lognormal", "loglogistic", "t"
    )
    if (!dist %in% supported) {
      return(tibble::tibble(
        distribution = dist,
        n_total = intervals$n_total,
        n_left = intervals$n_left,
        n_right = intervals$n_right,
        n_exact = intervals$n_exact,
        logLik = NA_real_,
        df = NA_real_,
        AIC = NA_real_,
        converged = FALSE,
        message = paste0("unsupported distribution: ", dist)
      ))
    }

    boundary <- !dist %in% c("exponential", "rayleigh") &&
      .censored_zero_scale_boundary(intervals$lower[intervals$ok], intervals$upper[intervals$ok])
    if (insufficient || boundary) {
      return(tibble::tibble(
        distribution = dist,
        n_total = intervals$n_total,
        n_left = intervals$n_left,
        n_right = intervals$n_right,
        n_exact = intervals$n_exact,
        logLik = NA_real_,
        df = NA_real_,
        AIC = NA_real_,
        converged = FALSE,
        message = if (insufficient) "insufficient_data" else "zero_scale_boundary"
      ))
    }

    warn <- character()
    fit <- tryCatch(
      withCallingHandlers(
        survival::survreg(
          .survreg_interval_response(intervals$lower[intervals$ok],
            intervals$upper[intervals$ok], dist) ~ 1,
          dist = dist
        ),
        warning = function(w) {
          warn <<- c(warn, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )

    if (inherits(fit, "error")) {
      return(tibble::tibble(
        distribution = dist,
        n_total = intervals$n_total,
        n_left = intervals$n_left,
        n_right = intervals$n_right,
        n_exact = intervals$n_exact,
        logLik = NA_real_,
        df = NA_real_,
        AIC = NA_real_,
        converged = FALSE,
        message = conditionMessage(fit)
      ))
    }

    ll <- stats::logLik(fit)
    converged <- !length(warn) &&
      all(is.finite(stats::coef(fit))) &&
      is.finite(fit$scale) && fit$scale > 0 &&
      is.finite(as.numeric(ll)) && all(is.finite(stats::vcov(fit)))


    tibble::tibble(
      distribution = dist,
      n_total = intervals$n_total,
      n_left = intervals$n_left,
      n_right = intervals$n_right,
      n_exact = intervals$n_exact,
      logLik = as.numeric(ll),
      df = as.numeric(attr(ll, "df")),
      AIC = stats::AIC(fit),
      converged = converged,
      message = if (length(warn)) paste(unique(warn), collapse = " | ") else NA_character_
    )
  }

  out <- dplyr::bind_rows(lapply(distributions, fit_one))

  finite_aic <- out$converged & is.finite(out$AIC)
  if (any(finite_aic)) {
    delta <- out$AIC - min(out$AIC[finite_aic])
    delta[!finite_aic] <- NA_real_
    weights <- exp(-0.5 * delta)
    weights[!finite_aic] <- NA_real_
    weights <- weights / sum(weights, na.rm = TRUE)

    out$delta_AIC <- delta
    out$akaike_weight <- weights
    out$best <- finite_aic & out$delta_AIC == 0
  } else {
    out$delta_AIC <- NA_real_
    out$akaike_weight <- NA_real_
    out$best <- FALSE
  }

  out <- dplyr::arrange(out, .data$AIC)
  method_summary <- .summarize_analytical_methods(df, intervals = intervals,
    include_methods = FALSE)$summary
  dplyr::bind_cols(out, method_summary[rep(1L, nrow(out)), , drop = FALSE])
}

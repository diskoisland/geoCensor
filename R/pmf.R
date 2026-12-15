#' Build PMF concentration and uncertainty matrices from an S3 cohort
#'
#' Turns the canonical S3 inputs (a `cohort` with the Ag target and a `pairs`
#' table of companion elements) into the two matrices that [pmf()] needs: one
#' of concentrations and one of their uncertainties, one row per sample and one
#' column per element. Censored and missing values follow the conventions of
#' the US EPA PMF 5.0 user guide (Norris et al. 2014).
#'
#' @param cohort Data frame with `record_id`, `medium`, `target` (Ag, mg/kg)
#'   and `target_status` (`"exact"`, `"left"` or `"right"`).
#' @param pairs Data frame with `record_id`, `element`, `value` and `status`,
#'   one row per sample and element.
#' @param medium Media to include, e.g. `"soil"`. `NULL` (default) uses all
#'   media in `cohort` together.
#' @param min_exact_fraction Companion elements are kept when at least this
#'   share of their results in the selected records are exact. Default 0.99.
#'   Fix it before looking at results.
#' @param elements Optional character vector of companion elements to use
#'   instead of the rule above.
#' @param target_name Column name for the target. Default `"Ag"`.
#' @param error_fraction Relative analytical uncertainty of exact values.
#'   A single number, or a named vector by element. Default 0.10.
#' @param mdl Optional named vector of detection limits by element (same units
#'   as the data). `NULL` (default) estimates them as described in Details.
#' @param missing `"drop"` (default) keeps only samples with a result for every
#'   selected element. `"median"` keeps them, filling a missing value with the
#'   element's median and giving it an uncertainty of four times that median,
#'   so it barely affects the fit.
#' @param censored How nondetects and over-range values enter the fit.
#'   `"substitute"` (default) follows EPA PMF 5.0 (see Details).
#'   `"interval"` keeps only what is known, that a nondetect lies between 0 and
#'   its reporting limit L and an over-range value at or above its limit U, and
#'   returns these intervals as `limits` for [pmf()], which then penalises the
#'   model only where it falls outside the interval. With `missing = "median"`
#'   missing values become the interval `[0, Inf)` and do not affect the fit.
#'
#' @return A list of class `geocensor_pmf_inputs` with `x` and `s`
#'   (concentration and uncertainty matrices, row names = `record_id`), `mdl`
#'   (the detection limit used per element), `status` (a matrix of the original
#'   statuses), `signal_to_noise` and `error_fraction` per element, `medium` per
#'   row, `limits` (with `censored = "interval"`: matrices `lower` and `upper`,
#'   equal to `x` for exact values) and `rules` (a text summary of the
#'   settings).
#'
#' @details
#' Uncertainties, with MDL the element's detection limit:
#' * exact value x: `sqrt((error_fraction * x)^2 + (0.5 * MDL)^2)`;
#' * nondetect with reporting limit L: value `L / 2`, uncertainty `5 / 6 * L`;
#' * over-range value at limit U: value `U`, uncertainty `U` (strongly
#'   down-weighted, because only a lower bound is known).
#'
#' Without `mdl`, an element with nondetects gets the lower of the median
#' reporting limit of those nondetects and the 5th percentile of its exact
#' values; an element with none gets its smallest exact value, so that the
#' detection-limit term is negligible. The 5th-percentile cap limits the
#' influence of a few high reporting limits from an older, less sensitive
#' method when many exact values from another method are much lower. These
#' are assumptions about analytical precision, not measured uncertainties, so
#' the absolute value of Q depends on them; compare runs with the same
#' settings, or pass laboratory limits in `mdl`.
#'
#' With `censored = "interval"`, `x` holds a placeholder (L/2 or U) for each
#' censored value, used only to start the fit and for signal-to-noise, and its
#' uncertainty is that of an exact value at the limit,
#' `sqrt((error_fraction * L)^2 + (0.5 * MDL)^2)`. This is how heavily
#' censored elements (Se, Hg, Te, Bi) can be added with a lower
#' `min_exact_fraction`, because no substituted value is ever fitted as if
#' measured.
#'
#' Signal-to-noise follows EPA PMF 5.0: the mean over samples of
#' `(x - s) / s` where `x > s`, and 0 otherwise. Elements below 0.5 are usually
#' excluded and those between 0.5 and 1 treated as weak (see `weak` in
#' [pmf()]).
#' @references
#' Norris, G.; Duvall, R.; Brown, S.; Bai, S. *EPA Positive Matrix
#' Factorization (PMF) 5.0 Fundamentals and User Guide*; EPA/600/R-14/108;
#' U.S. Environmental Protection Agency, 2014.
#' \url{https://www.epa.gov/air-research/epa-positive-matrix-factorization-50-fundamentals-and-user-guide}
#' @seealso [pmf()]
#' @examples
#' # Six synthetic samples: the first Ag report is <0.05 mg/kg.
#' cohort <- data.frame(
#'   record_id = paste0("demo", 1:6), medium = "soil",
#'   target = c(0.05, 0.08, 0.10, 0.12, 0.15, 0.20),
#'   target_status = c("left", rep("exact", 5))
#' )
#' pairs <- data.frame(
#'   record_id = rep(cohort$record_id, each = 2), element = rep(c("Cu", "Pb"), 6),
#'   value = c(10, 8, 12, 9, 15, 11, 18, 14, 22, 17, 30, 21), status = "exact"
#' )
#' inputs <- pmf_inputs(cohort, pairs, elements = c("Cu", "Pb"),
#'                      mdl = c(Ag = 0.05, Cu = 1, Pb = 1), censored = "interval")
#' inputs$status
#' # The nondetect remains an interval; x's starting placeholder is not a measurement.
#' inputs$limits$lower[1, ]
#' inputs$limits$upper[1, ]
#' @export
pmf_inputs <- function(cohort, pairs, medium = NULL, min_exact_fraction = 0.99,
                       elements = NULL, target_name = "Ag", error_fraction = 0.10,
                       mdl = NULL, missing = c("drop", "median"),
                       censored = c("substitute", "interval")) {
  missing <- match.arg(missing); censored <- match.arg(censored)
  need_c <- c("record_id", "medium", "target", "target_status")
  need_p <- c("record_id", "element", "value", "status")
  if (!is.data.frame(cohort) || !all(need_c %in% names(cohort)))
    stop("cohort needs record_id, medium, target and target_status", call. = FALSE)
  if (!is.data.frame(pairs) || !all(need_p %in% names(pairs)))
    stop("pairs needs record_id, element, value and status", call. = FALSE)
  ids <- as.character(cohort$record_id)
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("cohort record_id must be non-missing, non-empty and unique", call. = FALSE)
  if (!is.numeric(min_exact_fraction) || length(min_exact_fraction) != 1L ||
      !is.finite(min_exact_fraction) || min_exact_fraction <= 0 || min_exact_fraction > 1)
    stop("min_exact_fraction must be in (0, 1]", call. = FALSE)
  if (!is.numeric(error_fraction) || any(!is.finite(error_fraction)) || any(error_fraction <= 0))
    stop("error_fraction must be positive", call. = FALSE)
  if (!is.null(medium)) {
    cohort <- cohort[as.character(cohort$medium) %in% medium, , drop = FALSE]
    if (!nrow(cohort)) stop("No records for the requested medium", call. = FALSE)
  }
  ids <- as.character(cohort$record_id)
  pr <- pairs[as.character(pairs$record_id) %in% ids, , drop = FALSE]
  if (anyDuplicated(pr[, c("record_id", "element")]))
    stop("pairs has repeated record/element results; select one per sample first", call. = FALSE)
  if (is.null(elements)) {
    frac <- tapply(pr$status == "exact", pr$element, mean)
    elements <- sort(names(frac)[frac >= min_exact_fraction])
  } else {
    if (!is.character(elements) || !length(elements) || anyNA(elements))
      stop("elements must be a character vector of element names", call. = FALSE)
    absent <- setdiff(elements, unique(pr$element))
    if (length(absent)) stop("No results for: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  elements <- setdiff(elements, target_name)
  if (length(elements) < 2L) stop("Fewer than two companion elements were selected", call. = FALSE)
  parts <- c(target_name, elements)

  n <- length(ids); p <- length(parts)
  raw <- matrix(NA_real_, n, p, dimnames = list(ids, parts))
  status <- matrix(NA_character_, n, p, dimnames = list(ids, parts))
  raw[, 1] <- cohort$target; status[, 1] <- as.character(cohort$target_status)
  pr <- pr[pr$element %in% elements, , drop = FALSE]
  ij <- cbind(match(as.character(pr$record_id), ids), match(pr$element, parts))
  raw[ij] <- pr$value; status[ij] <- as.character(pr$status)
  status[is.na(status)] <- "missing"
  usable <- status %in% c("exact", "left", "right") & is.finite(raw) & raw > 0
  dim(usable) <- dim(raw)
  status[!usable] <- "missing"

  ef <- if (length(error_fraction) == 1L) stats::setNames(rep(error_fraction, p), parts) else {
    if (is.null(names(error_fraction)) || !all(parts %in% names(error_fraction)))
      stop("A named error_fraction needs a value for every selected element", call. = FALSE)
    error_fraction[parts]
  }
  if (is.null(mdl)) {
    mdl <- vapply(seq_len(p), function(j) {
      ex <- raw[status[, j] == "exact", j]
      lim <- raw[status[, j] == "left", j]
      if (!length(lim)) return(if (length(ex)) min(ex) else Inf)
      min(stats::median(lim), if (length(ex)) stats::quantile(ex, 0.05, names = FALSE) else Inf)
    }, numeric(1)); names(mdl) <- parts
  } else {
    if (!is.numeric(mdl) || is.null(names(mdl)) || !all(parts %in% names(mdl)) ||
        any(!is.finite(mdl[parts])) || any(mdl[parts] <= 0))
      stop("mdl must be a named positive vector covering every selected element", call. = FALSE)
    mdl <- mdl[parts]
  }
  if (any(!is.finite(mdl))) stop("Some elements have no usable values: ",
                                 paste(parts[!is.finite(mdl)], collapse = ", "), call. = FALSE)

  x <- raw; s <- raw
  lower <- upper <- raw
  for (j in seq_len(p)) {
    e <- status[, j] == "exact"; l <- status[, j] == "left"; r <- status[, j] == "right"
    s[e, j] <- sqrt((ef[j] * raw[e, j])^2 + (0.5 * mdl[j])^2)
    if (censored == "substitute") {
      x[l, j] <- raw[l, j] / 2; s[l, j] <- 5 / 6 * raw[l, j]
      s[r, j] <- raw[r, j]
    } else {
      # Interval: the value lies in [0, L] or [U, Inf); x holds a placeholder
      # and s is the uncertainty an exact value at the limit would have.
      x[l, j] <- raw[l, j] / 2; lower[l, j] <- 0; upper[l, j] <- raw[l, j]
      lower[r, j] <- raw[r, j]; upper[r, j] <- Inf
      s[l | r, j] <- sqrt((ef[j] * raw[l | r, j])^2 + (0.5 * mdl[j])^2)
    }
  }
  miss <- status == "missing"
  if (missing == "drop") {
    keep <- rowSums(miss) == 0L
    x <- x[keep, , drop = FALSE]; s <- s[keep, , drop = FALSE]; status <- status[keep, , drop = FALSE]
    lower <- lower[keep, , drop = FALSE]; upper <- upper[keep, , drop = FALSE]
    med <- as.character(cohort$medium)[keep]
  } else {
    for (j in seq_len(p)) if (any(miss[, j])) {
      m <- stats::median(x[!miss[, j], j]); x[miss[, j], j] <- m; s[miss[, j], j] <- 4 * m
      if (censored == "interval") { lower[miss[, j], j] <- 0; upper[miss[, j], j] <- Inf
        s[miss[, j], j] <- sqrt((ef[j] * m)^2 + (0.5 * mdl[j])^2) }
      else { lower[miss[, j], j] <- upper[miss[, j], j] <- m }
    }
    med <- as.character(cohort$medium)
  }
  if (nrow(x) <= p) stop("Too few complete samples for the selected elements", call. = FALSE)
  sn <- colMeans(ifelse(x > s, (x - s) / s, 0))
  structure(list(x = x, s = s, mdl = mdl, status = status, signal_to_noise = sn,
                 error_fraction = ef, medium = med,
                 limits = if (censored == "interval") list(lower = lower, upper = upper),
                 rules = c(sprintf("Elements: %s + %d companions (%s)", target_name, length(elements),
                                   if (is.null(match.call()$elements)) sprintf(">= %.0f%% exact", 100 * min_exact_fraction) else "supplied"),
                           sprintf("Exact uncertainty: sqrt((%s x)^2 + (MDL/2)^2)",
                                   if (length(unique(ef)) == 1L) format(ef[1]) else "EF"),
                           if (censored == "substitute")
                             "Nondetect: value L/2, uncertainty 5L/6; over-range: value U, uncertainty U" else
                             "Censored values fitted as intervals: nondetect [0, L], over-range [U, Inf)",
                           sprintf("Missing values: %s%s", missing,
                                   if (censored == "interval" && missing == "median") " (fitted as [0, Inf))" else ""))),
            class = "geocensor_pmf_inputs")
}

#' Positive matrix factorization
#'
#' Splits a samples-by-elements concentration matrix into `p` non-negative
#' factors, weighting each value by its uncertainty, as in PMF (Paatero and
#' Tapper 1994). Each factor has a profile (how much of each element it
#' carries) and a contribution in every sample. The fit minimises
#' `Q = sum(((x - G F) / s)^2)` with `G` and `F` non-negative.
#'
#' @param limits Optional censoring intervals, `list(lower, upper)` of matrices
#'   shaped like `x`: `lower == upper == x` for exact values, `[0, L]` for a
#'   nondetect, `[U, Inf)` for an over-range value. Taken from a
#'   [pmf_inputs()] result made with `censored = "interval"`. A censored value
#'   adds nothing to Q while the model lies inside its interval, and
#'   `((model - limit) / s)^2` (or the robust equivalent) once it lies outside.
#'   This is an experimental interval-distance penalty, not a Tobit
#'   (censored-Gaussian) likelihood: every model value inside the interval
#'   scores zero, however close to the limit, whereas a likelihood would weigh
#'   the probability of falling below or above the limit. All other functions that refit (`pmf_bootstrap()`,
#'   `pmf_constrained()`, `pmf_cv()`, `pmf_share_range()`,
#'   `pmf_tune_uncertainty()`) take the intervals from their `inputs`.
#' @param select Score used to choose among starts: `"Q_robust"` (default),
#'   the linear-tail score (`r^2` within `alpha`, `alpha |r|` beyond it),
#'   which counts gross outliers half as heavily as the Huber loss and on
#'   contaminated data favours a start that leaves them unfitted; or
#'   `"Q_huber"`, the objective every start minimises, so the reported
#'   solution is the lowest minimum found of that objective. The default is a
#'   deliberate choice of a more outlier-resistant ranking than the objective
#'   itself; `selection` records which was used. With few starts the two can
#'   pick different solutions; compare both before relying on an apportionment.
#' @param x Concentration matrix (samples in rows, elements in columns), or a
#'   [pmf_inputs()] result, in which case `s` is taken from it.
#' @param s Uncertainty matrix of the same shape, all positive.
#' @param p Number of factors.
#' @param weights Optional positive weight per sample, such as cell-declustering
#'   weights from [spatial_cell_weights()]. They are rescaled to mean 1 and
#'   multiply each sample's `1 / s^2`, so a weight of 2 counts the sample
#'   twice. `NULL` (default) weights samples equally. Named weights must carry
#'   the row names of `x` in the same order.
#' @param robust Logical; down-weight values whose scaled residual exceeds
#'   `alpha`, as in EPA PMF's robust mode. Default `TRUE`.
#' @param alpha Robust threshold on `|residual / s|`. Default 4.
#' @param weak Optional element names whose uncertainties are tripled before
#'   fitting (EPA's "weak" category).
#' @param n_starts Number of random starts; the fit with the lowest Q is kept.
#'   Default 10.
#' @param max_iter,tol Sweep cap per start, and the relative change in Q
#'   between sweeps below which a start is treated as converged.
#' @param seed Random seed for the starts. The caller's random-number state is
#'   restored afterwards. `NULL` uses the current state.
#' @param cores Number of processes for the starts (forked, so more than 1
#'   works on macOS and Linux only; Windows runs them in turn). Results do not
#'   depend on `cores`.
#'
#' @return A list of class `geocensor_pmf` with:
#'   * `profiles` (`F`): factors in rows, elements in columns, in the units of
#'     `x`, scaled so that each factor's mean contribution is 1;
#'   * `contributions` (`G`): samples in rows, factors in columns (mean 1);
#'   * `percent_of_element`: share (%) of each element's total modelled mass
#'     attributed to each factor (weighted by `weights` when given);
#'   * fit scores (see Details): `Q_true` (`sum(w r^2)`), `Q_huber` (the
#'     objective the sweeps minimise), `Q_robust` (the default start-selection
#'     score; `selection` records the one used) (`r^2` within `alpha`,
#'     `alpha |r|` beyond it), `Q_epa` (`r^2` summed over values with
#'     `|r| <= alpha` only, the exclusion convention EPA PMF 5.0 uses for its
#'     Q(robust); EPA's cutoff is 4, so it is EPA-comparable only at
#'     `alpha = 4`), `Q_expected` (`n * m - p * (n + m)`), `Q_ratio`
#'     (`Q_robust / Q_expected`) and `Q_ratio_epa` (`Q_epa / Q_expected`);
#'   * `scaled_residuals` (`(x - G F) / s`; for a censored value, the
#'     distance from the model to its interval, zero inside it), `starts` (Q
#'     and convergence of every start, the lowest correlation of its matched
#'     contributions with the reported solution, `min_r_to_best`, and the
#'     largest difference in any element's share from the reported solution,
#'     `max_share_difference`, in percentage points), `start_percent` (each
#'     start's `percent_of_element`, start x factor x element, aligned to the
#'     reported factors; `NA` where the start's factors cannot be matched one
#'     to one), and the settings;
#'   * `censored` (number of values fitted as intervals) and
#'     `censored_outside` (how many of those the model places outside their
#'     interval, for example above a reporting limit).
#'
#' @details
#' The fit uses weighted hierarchical alternating least squares (Cichocki and
#' Phan 2009, with weights `1 / s^2`): each factor's contributions and profile
#' are updated in turn in closed form, keeping `G` and `F` non-negative. In
#' robust mode the weights are recomputed after every sweep. Each sweep is
#' followed by an extrapolation step (Ang and Gillis 2019) that is kept only
#' if it lowers the objective the sweeps minimise. This is an independent
#' implementation written from the published method (Paatero and Tapper 1994;
#' Norris et al. 2014); it is not affiliated with or derived from EPA PMF 5.0
#' or the PMF2/ME-2
#' programs and uses none of their code. It is not the
#' ME-2 engine behind EPA PMF 5.0, so solutions should agree in substance but
#' not in run time or every digit. In robust mode the reweighting
#' (EPA's `s * sqrt(|r| / alpha)`) makes each sweep lower the Huber (1964) function
#' (`r^2` up to `alpha`, `2 alpha |r| - alpha^2` beyond), returned as
#' `Q_huber`. Steps and convergence are judged on it. Two diagnostics are
#' reported beside it and are not minimised, so they can rise slightly
#' between sweeps; by default (see `select`) starts are ranked on the first:
#' `Q_robust`, with a linear tail `alpha |r|` beyond `alpha`, and `Q_epa`, which
#' leaves out values with `|r| > alpha` altogether. Only `Q_epa` follows the
#' exclusion convention EPA PMF 5.0 describes for Q(robust), and only at
#' `alpha = 4`, EPA's fixed cutoff: `Q_epa` excludes values beyond `alpha`,
#' so with any other `alpha` it is not comparable with EPA output. For an
#' EPA-style figure from a fit made at another `alpha`, sum `w r^2` over
#' `abs(scaled_residuals) <= 4` yourself and say whether sample weights were
#' applied (`Q_ratio` and `Q_ratio_epa` include them). Even then the fit was
#' made under a different robust cutoff from EPA's. For scaled residuals 1, 2 and 10
#' at `alpha = 4`, `Q_huber` is 69, `Q_robust` 45 and `Q_epa` 5. With
#' `robust = FALSE` the objective is `Q_true` and `Q_huber` equals it.
#'
#' Convergence is a relative change in the objective below `tol`; an exact fit
#' (objective 0) counts as converged.
#'
#' With `limits`, censored values are fitted by majorisation: before each
#' sweep every censored value is replaced by the model's current value clipped
#' into its interval, and the sweep fits to that. The clipped value is the
#' closest point of the interval, so the censored objective can only fall,
#' and at convergence each censored value contributes exactly its one-sided
#' misfit. Hunter and Lange (2004) describe the general majorization-minimization
#' principle; this clipped-interval adaptation is implemented in geoCensor.
#' Nothing below a reporting limit is ever treated as if it had been
#' measured at L/2. EPA PMF 5.0 has no equivalent; its convention is the
#' `censored = "substitute"` option of [pmf_inputs()].
#'
#' **Weights.** With declustering weights, the fit and the apportionment
#' describe the region rather than the samples: a district sampled 50 times in
#' one cell counts as much as one sample alone in another cell. Q is then a
#' weighted Q, still comparable with `Q_expected` because the weights have
#' mean 1.
#'
#' **Choosing p.** Look at how `Q_ratio` falls as `p` rises, at
#' whether factors stay the same across starts, and at whether each profile is
#' interpretable. Q depends on the uncertainties you assume, so its absolute
#' value is less informative than its change with `p`.
#'
#' **Rotational ambiguity.** For a given `p`, other non-negative solutions
#' with the same Q can exist. This function does not provide the Fpeak or
#' constrained rotations of EPA PMF, nor bootstrap or displacement error
#' estimates; check the stability of factors you interpret by refitting
#' with different seeds, `alpha` and `p`.
#'
#' **Compositions.** PMF works on concentrations and keeps mass balance, so
#' factor contributions add up. It does not remove closure, so a dilution
#' component (for example quartz or carbonate) may appear as a factor with low
#' loadings everywhere.
#' @references
#' Paatero, P.; Tapper, U. Positive matrix factorization: a non-negative
#' factor model with optimal utilization of error estimates of data values.
#' *Environmetrics* 1994, 5 (2), 111-126. \doi{10.1002/env.3170050203}
#'
#' Norris, G.; Duvall, R.; Brown, S.; Bai, S. *EPA Positive Matrix
#' Factorization (PMF) 5.0 Fundamentals and User Guide*; EPA/600/R-14/108;
#' U.S. Environmental Protection Agency, 2014.
#' \url{https://www.epa.gov/air-research/epa-positive-matrix-factorization-50-fundamentals-and-user-guide}
#'
#' Huber, P. J. Robust estimation of a location parameter. *Annals of
#' Mathematical Statistics* 1964, 35 (1), 73-101. \doi{10.1214/aoms/1177703732}
#'
#' Hunter, D. R.; Lange, K. A tutorial on MM algorithms.
#' *The American Statistician* 2004, 58 (1), 30-37.
#' \doi{10.1198/0003130042836}
#'
#' Ang, A. M. S.; Gillis, N. Accelerating nonnegative matrix factorization
#' algorithms using extrapolation. *Neural Computation* 2019, 31 (2),
#' 417-439. \doi{10.1162/neco_a_01157}
#'
#' Cichocki, A.; Phan, A.-H. Fast local algorithms for large scale nonnegative
#' matrix and tensor factorizations. *IEICE Transactions on Fundamentals of
#' Electronics, Communications and Computer Sciences* 2009, E92-A (3),
#' 708-721. \doi{10.1587/transfun.E92.A.708}
#' @seealso [pmf_inputs()], [pmf_bootstrap()], [spatial_cell_weights()]
#' @examples
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
#'            ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
#' G <- cbind(rlnorm(300, 0, 0.4), rlnorm(300, -2, 1))
#' x <- G %*% F; s <- 0.1 * x + 0.01
#' x <- x * exp(rnorm(length(x), 0, 0.05))
#' fit <- pmf(x, s, p = 2, n_starts = 3)
#' fit
#' round(fit$percent_of_element, 1)
#' @export
pmf <- function(x, s = NULL, p, weights = NULL, robust = TRUE, alpha = 4, weak = NULL,
                n_starts = 10L, max_iter = 2000L, tol = 1e-7, seed = 1L, cores = 1L,
                limits = NULL, select = c("Q_robust", "Q_huber")) {
  select <- match.arg(select)
  if (inherits(x, "geocensor_pmf_inputs")) {
    if (!is.null(s)) stop("Give either a pmf_inputs() result or x and s, not both", call. = FALSE)
    if (is.null(limits)) limits <- x$limits
    s <- x$s; x <- x$x
  }
  x <- as.matrix(x); s <- as.matrix(s)
  if (!is.numeric(x) || !is.numeric(s) || !identical(dim(x), dim(s)))
    stop("x and s must be numeric matrices of the same shape", call. = FALSE)
  if (any(!is.finite(x)) || any(x < 0)) stop("x must be finite and non-negative", call. = FALSE)
  if (any(!is.finite(s)) || any(s <= 0)) stop("s must be finite and positive", call. = FALSE)
  limits <- .pmf_check_limits(limits, x)
  n <- nrow(x); m <- ncol(x)
  if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(m))
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p != round(p) || p < 1 || p >= m)
    stop("p must be a whole number from 1 to the number of elements minus one", call. = FALSE)
  p <- as.integer(p)
  if (n * m <= p * (n + m)) stop("Too few samples for this many factors", call. = FALSE)
  if (!is.logical(robust) || length(robust) != 1L || is.na(robust))
    stop("robust must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0)
    stop("alpha must be a positive number", call. = FALSE)
  if (!is.null(weak)) {
    bad <- setdiff(weak, colnames(x))
    if (length(bad)) stop("Unknown weak elements: ", paste(bad, collapse = ", "), call. = FALSE)
    s[, weak] <- 3 * s[, weak]
  }
  for (nm in c("n_starts", "max_iter")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != round(v))
      stop(nm, " must be a positive whole number", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop("tol must be a positive number", call. = FALSE)
  w <- .pmf_weights(weights, n, rownames(x))
  cores <- .pmf_cores(cores)

  # One seed per start, drawn up front, so results do not depend on `cores`.
  start_seeds <- .pmf_with_seed(seed, sample.int(.Machine$integer.max, n_starts))
  fits <- .pmf_lapply(seq_len(n_starts), function(k)
    .pmf_with_seed(start_seeds[k], .pmf_fit(x, s, p, robust, alpha, max_iter, tol, w, lims = limits)), cores)
  # By default starts are ranked on the linear-tail score (Q_robust), which is
  # more outlier-resistant than the Huber objective the sweeps minimise;
  # select = "Q_huber" ranks them on that objective instead.
  q <- vapply(fits, `[[`, numeric(1), "Q_robust")
  qh <- vapply(fits, `[[`, numeric(1), "Q_huber")
  qe <- vapply(fits, `[[`, numeric(1), "Q_epa")
  best <- fits[[which.min(if (select == "Q_huber") qh else q)]]
  G <- best$G; F <- best$F
  # Scale each factor so its mean contribution is 1, then order by share of total mass.
  g <- colMeans(G); g[g == 0] <- 1
  G <- sweep(G, 2, g, `/`); F <- sweep(F, 1, g, `*`)
  mass <- colSums(w * G) * rowSums(F)
  o <- order(mass, decreasing = TRUE); G <- G[, o, drop = FALSE]; F <- F[o, , drop = FALSE]
  fac <- paste0("F", seq_len(p))
  colnames(G) <- fac; rownames(G) <- rownames(x)
  rownames(F) <- fac; colnames(F) <- colnames(x)
  share <- .pmf_share(G, F, w)
  # Every start's apportionment, aligned to the reported factors by contribution
  # correlation: starts that reach almost the same Q can still split an element
  # differently (competing minima), which the Q range alone does not show.
  start_percent <- array(NA_real_, c(n_starts, p, m), dimnames = list(NULL, fac, colnames(x)))
  start_r <- rep(NA_real_, n_starts)
  for (k in seq_len(n_starts)) {
    rr <- suppressWarnings(stats::cor(fits[[k]]$G, G)); rr[!is.finite(rr)] <- -1
    mp <- apply(rr, 2, which.max)
    if (!anyDuplicated(mp)) {
      start_percent[k, , ] <- .pmf_share(fits[[k]]$G, fits[[k]]$F, w)[mp, , drop = FALSE]
      start_r[k] <- min(rr[cbind(mp, seq_len(p))])
    }
  }
  start_diff <- apply(start_percent, 1, function(a) if (anyNA(a)) NA_real_ else max(abs(a - share)))
  fitted <- G %*% F
  lp <- .pmf_lim_prep(limits)
  res <- .pmf_resid(x, fitted, lp) / s
  structure(list(profiles = F, contributions = G, percent_of_element = share,
                 Q_true = sum(w * res^2), Q_huber = best$Q_huber, Q_robust = best$Q_robust,
                 Q_epa = best$Q_epa,
                 Q_expected = n * m - p * (n + m),
                 Q_ratio = best$Q_robust / (n * m - p * (n + m)),
                 Q_ratio_epa = best$Q_epa / (n * m - p * (n + m)),
                 selection = select,
                 scaled_residuals = res,
                 starts = data.frame(start = seq_len(n_starts), Q_huber = qh, Q_robust = q, Q_epa = qe,
                                     iterations = vapply(fits, `[[`, numeric(1), "iterations"),
                                     converged = vapply(fits, `[[`, logical(1), "converged"),
                                     min_r_to_best = start_r, max_share_difference = start_diff),
                 start_percent = start_percent, p = p, robust = robust, alpha = alpha, weak = weak, n = n, elements = colnames(x),
                 weights = if (is.null(weights)) NULL else w, max_iter = max_iter, tol = tol,
                 censored = if (is.null(lp)) 0L else length(lp$idx),
                 censored_outside = if (is.null(lp)) 0L else
                   sum(fitted[lp$idx] < lp$lo - 1e-12 | fitted[lp$idx] > lp$hi + 1e-12)),
            class = "geocensor_pmf")
}

# One start: weighted hierarchical alternating least squares (HALS).
# Each factor's contributions and profile are updated in turn in closed form,
# which is exact coordinate descent on the weighted objective with G, F >= 0.
# `w` are per-sample weights (mean 1); `start` an optional list(G, F) to start from;
# `zero` an optional p x m logical matrix of profile entries held at zero;
# `ratio` an optional list(k, e, ref, r): hold F[k, e] = r * F[k, ref].
# `lims` optional censoring limits (see .pmf_resid). Censored values are
# handled by majorisation: each sweep fits to the model's own values clipped
# into their intervals, which can only lower the censored objective.
.pmf_fit <- function(x, s, p, robust, alpha, max_iter, tol, w = rep(1, nrow(x)), start = NULL,
                     zero = NULL, ratio = NULL, lims = NULL, accelerate = TRUE, trace = FALSE,
                     extrap = c(beta0 = 0.5, gamma = 1.01, gamma_bar = 1.005, eta = 1.5)) {
  n <- nrow(x); m <- ncol(x); eps <- 1e-12
  W0 <- w / s^2                                   # w recycles down the rows
  if (is.null(start)) {
    F <- x[sample.int(n, p), , drop = FALSE] * matrix(stats::runif(p * m, 0.5, 1.5), p, m) + eps
    G <- matrix(stats::runif(n * p, 0.5, 1.5), n, p)
    G <- G * (sum(x) / sum(G %*% F))
  } else {
    F <- pmax(start$F, eps); G <- pmax(start$G, eps)
  }
  if (!is.null(zero)) F[zero] <- 0
  if (!is.null(ratio)) F[ratio$k, ratio$e] <- ratio$r * F[ratio$k, ratio$ref]
  # Robust objective and weights at a given residual matrix. The reweighting
  # s' = s * sqrt(|r| / alpha) is the majoriser of the Huber function
  # r^2 (|r| <= alpha), 2 alpha |r| - alpha^2 (|r| > alpha), so each sweep
  # lowers that function (q), and steps are accepted and convergence judged on
  # it. Two diagnostics are also returned, neither of which the sweeps descend
  # monotonically: q_lin, r^2 inside the cutoff and alpha |r| outside it
  # (geoCensor's long-standing `Q_robust`), and q_excl, the sum of r^2 over
  # values with |r| <= alpha only, the exclusion convention EPA PMF 5.0 uses
  # for its Q(robust).
  objective <- function(R) {
    r <- R / s
    big <- abs(r) > alpha
    wr2 <- w * r^2
    q_excl <- sum(wr2[!big])
    if (robust) {
      Wn <- W0; Wn[big] <- W0[big] * alpha / abs(r[big])   # s' = s * sqrt(|r| / alpha)
      wr <- wr2; we <- wr2
      wr[big] <- (w * (2 * alpha * abs(r) - alpha^2))[big]
      we[big] <- (w * alpha * abs(r))[big]
      list(q = sum(wr), q_lin = sum(we), q_excl = q_excl, W = Wn)
    } else { q <- sum(wr2); list(q = q, q_lin = q, q_excl = q_excl, W = W0) }
  }
  lp <- .pmf_lim_prep(lims)
  R <- .pmf_resid(x, G %*% F, lp)
  # Effective data: x, with censored values replaced by the clipped model.
  xe <- if (is.null(lp)) NULL else x - 0
  if (!is.null(lp)) xe[lp$idx] <- R[lp$idx] + (G %*% F)[lp$idx]
  ob <- objective(R); W <- ob$W; q <- ob$q
  # Extrapolation with restarts, after Ang and Gillis (2019, Neural Computation
  # 31, 417-439): after each sweep, step further along the last change and keep
  # the step only if it lowers the robust objective (a safeguarded variant of
  # their Algorithm 2). Step sizes follow their Algorithm 3 with the values
  # they recommend for HALS.
  beta <- extrap[["beta0"]]; beta_max <- 1; beta_prev <- beta; accepted <- 0L
  Gp <- G; Fp <- F
  q_old <- Inf; converged <- FALSE; it <- 0L; path <- if (trace) numeric(0)
  for (it in seq_len(max_iter)) {
    for (k in seq_len(p)) {
      Rk <- R + outer(G[, k], F[k, ])
      WR <- W * Rk
      G[, k] <- pmax(eps, drop(WR %*% F[k, ]) / pmax(drop(W %*% F[k, ]^2), eps))
      num <- drop(crossprod(WR, G[, k])); den <- pmax(drop(crossprod(W, G[, k]^2)), eps)
      F[k, ] <- pmax(eps, num / den)
      if (!is.null(zero)) F[k, zero[k, ]] <- 0     # each element updates independently, so this is exact
      if (!is.null(ratio) && k == ratio$k) {       # joint exact update of the tied pair
        e <- ratio$e; rf <- ratio$ref; r <- ratio$r
        t <- max(eps, (num[rf] + r * num[e]) / (den[rf] + r^2 * den[e]))
        F[k, rf] <- t; F[k, e] <- r * t
      }
      R <- Rk - outer(G[, k], F[k, ])
    }
    if (!is.null(lp)) {                              # re-clip at the new model values
      mm <- xe[lp$idx] - R[lp$idx]
      v <- pmin(pmax(mm, lp$lo), lp$hi)
      R[lp$idx] <- v - mm; xe[lp$idx] <- v
    }
    ob <- objective(R)
    if (accelerate && it > 1L) {
      Gy <- pmax(G + beta * (G - Gp), eps); Fy <- pmax(F + beta * (F - Fp), eps)
      if (!is.null(zero)) Fy[zero] <- 0
      if (!is.null(ratio)) Fy[ratio$k, ratio$e] <- ratio$r * Fy[ratio$k, ratio$ref]
      My <- Gy %*% Fy; Ry <- .pmf_resid(x, My, lp); oy <- objective(Ry)
      Gp <- G; Fp <- F
      if (oy$q < ob$q) {
        G <- Gy; F <- Fy; R <- Ry; ob <- oy; accepted <- accepted + 1L
        if (!is.null(lp)) xe[lp$idx] <- My[lp$idx] + Ry[lp$idx]
        beta_prev <- beta
        beta <- min(beta_max, extrap[["gamma"]] * beta)
        beta_max <- min(1, extrap[["gamma_bar"]] * beta_max)
      } else {
        beta_max <- beta_prev; beta <- beta / extrap[["eta"]]
      }
    } else {
      Gp <- G; Fp <- F
    }
    W <- ob$W; q <- ob$q
    if (trace) path <- c(path, q)
    # Relative change, written without dividing by q: an exact fit (q = 0)
    # counts as converged instead of giving 0/0.
    if (q <= 0 || (is.finite(q_old) && abs(q_old - q) < tol * q)) { converged <- TRUE; break }
    q_old <- q
  }
  list(G = G, F = F, Q_huber = ob$q, Q_robust = ob$q_lin, Q_epa = ob$q_excl,
       iterations = it, converged = converged,
       accepted_steps = accepted, path = path)
}

# Censoring. `lims` is NULL or list(lower, upper) of matrices shaped like x:
# lower == upper == x for exact values, [0, L] for a nondetect, [U, Inf) for an
# over-range value, [0, Inf) for a value treated as missing. The residual of a
# censored value is zero while the model lies inside its interval and is the
# distance to the nearer end otherwise (a one-sided misfit).
.pmf_lim_prep <- function(lims) {
  if (is.null(lims)) return(NULL)
  idx <- which(lims$lower != lims$upper)
  if (!length(idx)) return(NULL)
  list(idx = idx, lo = lims$lower[idx], hi = lims$upper[idx])
}
.pmf_lim_sub <- function(lims, rows = TRUE, cols = TRUE) {
  if (is.null(lims)) return(NULL)
  list(lower = lims$lower[rows, cols, drop = FALSE], upper = lims$upper[rows, cols, drop = FALSE])
}
.pmf_resid <- function(x, M, lp) {
  R <- x - M
  if (!is.null(lp)) { mm <- M[lp$idx]; R[lp$idx] <- pmin(pmax(mm, lp$lo), lp$hi) - mm }
  R
}
.pmf_check_limits <- function(limits, x) {
  if (is.null(limits)) return(NULL)
  if (!is.list(limits) || !is.matrix(limits$lower) || !is.matrix(limits$upper) ||
      !identical(dim(limits$lower), dim(x)) || !identical(dim(limits$upper), dim(x)))
    stop("limits must be list(lower, upper) of matrices shaped like x", call. = FALSE)
  lo <- limits$lower; hi <- limits$upper
  if (anyNA(lo) || anyNA(hi) || any(!is.finite(lo)) || any(lo < 0) || any(hi < lo))
    stop("limits need finite lower >= 0 and upper >= lower (upper may be Inf)", call. = FALSE)
  ex <- lo == hi
  if (any(abs(lo[ex] - x[ex]) > 1e-9 * pmax(1, x[ex])))
    stop("where lower equals upper it must equal x", call. = FALSE)
  if (all(ex)) return(NULL)
  list(lower = lo, upper = hi)
}

# Refits reuse a fit's contributions, weights and censoring limits row by row,
# so the inputs must be the same records in the same order: identical, unique,
# non-missing row names (record_id) and identical element columns.
.pmf_check_same_records <- function(x, fit) {
  if (nrow(x) != nrow(fit$contributions) || !identical(colnames(x), colnames(fit$profiles)))
    stop("inputs do not match the fit (rows or elements differ)", call. = FALSE)
  ids <- rownames(x); fid <- rownames(fit$contributions)
  if (is.null(ids) || is.null(fid))
    stop("inputs$x and the fit need row names (record_id) so records can be matched; ",
         "build both with pmf_inputs() or set rownames(x) before calling pmf()", call. = FALSE)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("inputs$x row names (record_id) must be unique, non-missing and non-empty", call. = FALSE)
  if (!identical(ids, fid)) {
    if (setequal(ids, fid))
      stop("inputs$x holds the fit's records in a different order; reorder it to match ",
           "rownames(fit$contributions)", call. = FALSE)
    stop("inputs$x and the fit hold different records (row names differ)", call. = FALSE)
  }
  if (!is.null(fit$weights) && length(fit$weights) != nrow(x))
    stop("the fit's weights do not match the number of records", call. = FALSE)
  invisible(TRUE)
}

# Weighted share (%) of each element's modelled mass carried by each factor.
.pmf_share <- function(G, F, w) {
  mass <- F * colSums(w * G)
  sweep(mass, 2, colSums(mass), `/`) * 100
}

.pmf_weights <- function(weights, n, ids = NULL) {
  if (is.null(weights)) return(rep(1, n))
  if (!is.numeric(weights) || length(weights) != n || any(!is.finite(weights)) || any(weights <= 0))
    stop("weights must be positive finite numbers, one per sample", call. = FALSE)
  # Named weights are checked against the record IDs, so a reordered weight
  # vector cannot silently move unequal weights onto other records. Names on
  # the weights claim an identity, so an unlabelled x cannot carry them.
  if (!is.null(names(weights)) && is.null(ids))
    stop("weights are named, but x has no row names (record_id) to check them against; ",
         "set rownames(x) or pass unnamed weights", call. = FALSE)
  if (!is.null(names(weights)) && !is.null(ids) && !identical(names(weights), ids))
    stop("weights are named, but their names do not match the row names (record_id) of x in order",
         call. = FALSE)
  weights <- unname(weights)
  weights / mean(weights)
}

.pmf_cores <- function(cores) {
  if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores) || cores < 1 || cores != round(cores))
    stop("cores must be a positive whole number", call. = FALSE)
  as.integer(cores)
}

.pmf_lapply <- function(X, FUN, cores) {
  if (cores > 1L && .Platform$OS.type == "unix")
    parallel::mclapply(X, FUN, mc.cores = cores, mc.set.seed = FALSE) else lapply(X, FUN)
}

.pmf_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != round(seed))
    stop("seed must be NULL or a single whole number", call. = FALSE)
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = env, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = env)
          else if (exists(".Random.seed", envir = env, inherits = FALSE))
            rm(".Random.seed", envir = env))
  set.seed(seed)
  expr
}

# Start score used for selection (older fit objects only have Q_robust).
.pmf_start_q <- function(x) {
  sel <- if (is.null(x$selection)) "Q_robust" else x$selection
  x$starts[[sel]]
}

#' @export
print.geocensor_pmf <- function(x, ...) {
  cat(sprintf("PMF, %d factors, %d samples x %d elements (%s)\n", x$p, x$n,
              length(x$elements), if (x$robust) sprintf("robust, alpha %g", x$alpha) else "not robust"))
  sel <- if (is.null(x$selection)) "Q_robust" else x$selection
  cat(sprintf("Q robust%s %.4g, Q expected %.4g, ratio %.2f; Q true %.4g\n",
              if (sel == "Q_robust") " (selects starts)" else "", x$Q_robust, x$Q_expected, x$Q_ratio, x$Q_true))
  if (!is.null(x$Q_huber))
    cat(sprintf("Q Huber (minimised%s) %.4g; Q excluding |r| > %g %.4g, ratio %.2f%s\n",
                if (sel == "Q_huber") ", selects starts" else "", x$Q_huber, x$alpha, x$Q_epa, x$Q_ratio_epa,
                if (isTRUE(x$alpha == 4)) " (EPA's Q(robust) convention)" else " (not EPA's: EPA excludes |r| > 4)"))
  if (isTRUE(x$censored > 0))
    cat(sprintf("Censored values fitted as intervals: %d (model outside its interval for %d)\n",
                x$censored, x$censored_outside))
  cat(sprintf("Starts: %d, converged %d, selection score range %.4g to %.4g\n", nrow(x$starts),
              sum(x$starts$converged), min(qs <- .pmf_start_q(x)), max(qs)))
  near <- qs <= 1.005 * min(qs)
  if (!is.null(x$start_percent) && sum(near) > 1) {
    d <- abs(sweep(x$start_percent[near, , , drop = FALSE], 2:3, x$percent_of_element))
    if (anyNA(d)) {
      cat("  Some starts within 0.5% of the lowest Q have factors that do not match one to one\n")
    } else if (max(d) >= 5) {
      i <- arrayInd(which.max(d), dim(d))
      cat(sprintf("  Starts within 0.5%% of the lowest Q differ by up to %.0f points in an element's share (%s in %s): competing solutions\n",
                  max(d), dimnames(x$start_percent)[[3]][i[3]], dimnames(x$start_percent)[[2]][i[2]]))
    }
  }
  top <- apply(x$percent_of_element, 1, function(v) {
    o <- order(v, decreasing = TRUE)[seq_len(min(5L, length(v)))]
    paste(sprintf("%s %.0f%%", names(v)[o], v[o]), collapse = ", ")
  })
  cat("Elements each factor carries most of:\n")
  for (k in seq_along(top)) cat(sprintf("  %s: %s\n", names(top)[k], top[k]))
  invisible(x)
}

#' Cell bootstrap of a PMF solution
#'
#' Measures how stable a [pmf()] solution and its apportionment are by
#' resampling whole grid cells, refitting, and matching the refitted factors to
#' the base factors. It uses the same resampling as the S3 rank correlations:
#' each replicate picks one of the grid origins at random and draws as many
#' cells, with replacement, as that grid has occupied cells; every sample in a
#' drawn cell comes with it.
#'
#' @param inputs A [pmf_inputs()] result, or a list with matrices `x` and `s`,
#'   the same data the base fit used.
#' @param fit The base [pmf()] fit.
#' @param coords Data frame with `record_id`, `x_m` and `y_m` (projected
#'   metres) for every row of `inputs$x` (matched by its row names).
#' @param cell_size Cell width in metres. Default 20000.
#' @param n_boot Number of replicates. Default 100.
#' @param grid_origins Grid offsets as in [spatial_cell_weights()]; `NULL`
#'   uses its 100 default origins.
#' @param min_r A refitted factor is matched to the base factor whose
#'   contributions it correlates with best, if that correlation is at least
#'   `min_r` (EPA PMF uses 0.6).
#' @param max_iter,tol Iteration cap and convergence tolerance for each refit.
#'   Refits start from the base solution, so they need far fewer sweeps; but
#'   for the same reason a loose `tol` stops them close to the base solution
#'   and pulls the intervals towards it. The stopping rule is a relative change
#'   in Q per sweep, which can stay small while a refit is still drifting. Use
#'   `tol = 1e-9` or smaller for reported intervals and check
#'   `replicates$iterations`.
#' @param seed Random seed; the caller's random-number state is restored.
#' @param cores Processes for the refits (macOS and Linux only). Results do
#'   not depend on `cores`.
#'
#' @param require_converged If `TRUE`, only replicates whose refit converged
#'   within `max_iter` enter the intervals. Default `FALSE`; either way a
#'   warning reports complete replicates that did not converge, since a refit
#'   stopped early can sit close to the base solution and make an interval
#'   look narrower than it is.
#' @return A list of class `geocensor_pmf_bootstrap` with:
#'   * `mapping`: for each base factor, how many replicates matched at least
#'     one refitted factor to it (EPA PMF reports this as the bootstrap
#'     mapping; below about 80% the factor is not reproducible). It counts
#'     every replicate, including any left out of the intervals by
#'     `require_converged`;
#'   * `complete`: logical per replicate, `TRUE` when every base factor was
#'     matched by exactly one refitted factor, whether or not its refit
#'     converged;
#'   * `used`: logical per replicate, the replicates that enter the intervals:
#'     complete ones, and with `require_converged = TRUE` only those that also
#'     converged;
#'   * `percent`: an array (replicate x factor x element) of each refit's
#'     `percent_of_element`, aligned to the base factors (`NA` if not used);
#'   * `summary`: one row per factor and element with the base share, the
#'     median, 2.5th and 97.5th percentiles over the replicates used, and
#'     `replicates_used`;
#'   * `replicates`: per replicate, the grid origin, the number of distinct
#'     samples, Q, convergence, the number of sweeps (`iterations`) and the
#'     number of refitted factors left unmatched;
#'   * `draws`: the grid origin and cell counts of every replicate, and the
#'     settings.
#'
#' @details
#' A replicate's weights are the base fit's weights (or 1) multiplied by the
#' number of times each sample's cell was drawn, which is the same as
#' repeating the drawn rows. Each refit is robust if the base fit was, uses the
#' same `alpha` and `p`, and starts from the base solution (its profiles and
#' the drawn samples' contributions).
#'
#' The intervals describe sampling variability at the cell scale, given the
#' uncertainties, the number of factors and the base solution's rotation.
#' They do not cover rotational ambiguity: where Q is flat, other solutions
#' with the same Q can move a small share of an element between factors (for
#' example a few percent of Ag between a dust factor and an ore factor), and
#' refits started elsewhere can land on them. Nor do they cover errors in the
#' assumed uncertainties. Paatero et al. (2014) discuss why sampling and
#' rotational uncertainty need separate assessment. The random-origin spatial
#' cell resampling used here is a geoCensor adaptation, not the EPA BS-DISP
#' algorithm described in that paper.
#' @references
#' Paatero, P.; Eberly, S.; Brown, S. G.; Norris, G. A. Methods for estimating
#' uncertainty in factor analytic solutions. *Atmospheric Measurement
#' Techniques* 2014, 7, 781-797. \doi{10.5194/amt-7-781-2014}
#'
#' Norris, G.; Duvall, R.; Brown, S.; Bai, S. *EPA Positive Matrix
#' Factorization (PMF) 5.0 Fundamentals and User Guide*; EPA/600/R-14/108;
#' U.S. Environmental Protection Agency, 2014.
#' \url{https://www.epa.gov/air-research/epa-positive-matrix-factorization-50-fundamentals-and-user-guide}
#' @seealso [pmf()], [spatial_cell_weights()]
#' @examples
#' \donttest{
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
#'            ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
#' n <- 400
#' xy <- data.frame(record_id = sprintf("r%03d", 1:n),
#'                  x_m = runif(n, 0, 2e5), y_m = runif(n, 0, 2e5))
#' G <- cbind(rlnorm(n, 0, 0.4), rlnorm(n, -2, 1))
#' x <- G %*% F * exp(rnorm(n * 5, 0, 0.05))
#' rownames(x) <- xy$record_id
#' inp <- list(x = x, s = 0.1 * x + 0.01)
#' fit <- pmf(inp$x, inp$s, p = 2, n_starts = 2)
#' bs <- pmf_bootstrap(inp, fit, xy, cell_size = 40000, n_boot = 20)
#' print(bs)
#' bs$mapping
#' subset(bs$summary, element == "Ag")
#' }
#' @export
pmf_bootstrap <- function(inputs, fit, coords, cell_size = 20000, n_boot = 100L,
                          grid_origins = NULL, min_r = 0.6, max_iter = 500L, tol = 1e-6,
                          seed = 1L, cores = 1L, require_converged = FALSE) {
  if (!inherits(fit, "geocensor_pmf")) stop("fit must be a pmf() result", call. = FALSE)
  if (!is.list(inputs) || !is.matrix(inputs$x) || !is.matrix(inputs$s) ||
      !identical(dim(inputs$x), dim(inputs$s)))
    stop("inputs must hold matrices x and s of the same shape", call. = FALSE)
  x <- inputs$x; s <- inputs$s; lims <- inputs$limits
  .pmf_check_same_records(x, fit)
  if (!is.null(fit$weak)) s[, fit$weak] <- 3 * s[, fit$weak]
  ids <- rownames(x)
  if (is.null(ids) || anyDuplicated(ids)) stop("inputs$x needs unique row names (record_id)", call. = FALSE)
  if (!is.data.frame(coords) || !all(c("record_id", "x_m", "y_m") %in% names(coords)))
    stop("coords needs record_id, x_m and y_m", call. = FALSE)
  cid <- as.character(coords$record_id)
  if (anyNA(cid) || anyDuplicated(cid)) stop("coords record_id must be unique", call. = FALSE)
  i <- match(ids, cid)
  if (anyNA(i)) stop(sprintf("%d samples have no coordinates", sum(is.na(i))), call. = FALSE)
  xm <- coords$x_m[i]; ym <- coords$y_m[i]
  if (!is.numeric(xm) || any(!is.finite(xm)) || !is.numeric(ym) || any(!is.finite(ym)))
    stop("Coordinates must be finite", call. = FALSE)
  if (!is.numeric(cell_size) || length(cell_size) != 1L || !is.finite(cell_size) || cell_size <= 0)
    stop("cell_size must be one positive number", call. = FALSE)
  for (nm in c("n_boot", "max_iter")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != round(v))
      stop(nm, " must be a positive whole number", call. = FALSE)
  }
  if (!is.numeric(min_r) || length(min_r) != 1L || !is.finite(min_r) || min_r <= 0 || min_r >= 1)
    stop("min_r must be between 0 and 1", call. = FALSE)
  if (!is.logical(require_converged) || length(require_converged) != 1L || is.na(require_converged))
    stop("require_converged must be TRUE or FALSE", call. = FALSE)
  cores <- .pmf_cores(cores)
  origins <- .sr_origins(grid_origins, cell_size)
  geo <- .sr_geometry(xm, ym, cell_size, origins)
  w0 <- if (is.null(fit$weights)) rep(1, nrow(x)) else fit$weights
  p <- fit$p; fac <- rownames(fit$profiles); el <- colnames(x)

  draws <- .pmf_with_seed(seed, {
    o <- sample.int(nrow(origins), n_boot, replace = TRUE)
    counts <- lapply(o, function(k) {
      nc <- length(geo$cell_keys[[k]])
      as.vector(stats::rmultinom(1L, nc, rep(1 / nc, nc)))
    })
    list(origin_id = o, counts = counts, seeds = sample.int(.Machine$integer.max, n_boot))
  })

  one <- function(b) {
    k <- draws$counts[[b]][geo$index[, draws$origin_id[b]]]
    rows <- which(k > 0)
    wb <- (k * w0)[rows]; wb <- wb / mean(wb)
    f <- .pmf_with_seed(draws$seeds[b], .pmf_fit(x[rows, , drop = FALSE], s[rows, , drop = FALSE],
                        p, fit$robust, fit$alpha, max_iter, tol, wb,
                        start = list(G = fit$contributions[rows, , drop = FALSE], F = fit$profiles),
                        lims = .pmf_lim_sub(lims, rows)))
    r <- suppressWarnings(stats::cor(f$G, fit$contributions[rows, , drop = FALSE]))
    r[!is.finite(r)] <- -1
    best <- apply(r, 1, which.max); ok <- apply(r, 1, max) >= min_r
    map <- ifelse(ok, best, NA_integer_)
    share <- .pmf_share(f$G, f$F, wb)
    aligned <- matrix(NA_real_, p, ncol(x), dimnames = list(fac, el))
    complete <- !anyNA(map) && !anyDuplicated(map)
    if (complete) aligned[map, ] <- share
    list(map = map, complete = complete, share = aligned, Q = f$Q_robust, Q_huber = f$Q_huber,
         converged = f$converged, iterations = f$iterations, n_rows = length(rows))
  }
  out <- .pmf_lapply(seq_len(n_boot), one, cores)

  matched <- vapply(out, function(r) tabulate(r$map[!is.na(r$map)], nbins = p) > 0, logical(p))
  matched <- matrix(matched, nrow = p)
  unm <- vapply(out, function(r) sum(is.na(r$map)), integer(1))
  mapping <- data.frame(base = fac, times_matched = as.integer(rowSums(matched)), row.names = NULL)
  mapping$share_of_replicates <- mapping$times_matched / n_boot
  complete <- vapply(out, `[[`, logical(1), "complete")
  conv <- vapply(out, `[[`, logical(1), "converged")
  # `complete` keeps its documented meaning (every factor matched once). A
  # replicate that hit max_iter can still be complete; such replicates are
  # flagged, and dropped from the intervals with require_converged = TRUE.
  used <- complete & (conv | !require_converged)
  n_nc <- sum(complete & !conv)
  if (n_nc)
    warning(sprintf("%d of %d complete replicates did not converge within max_iter = %d (tol %g); %s",
                    n_nc, sum(complete), as.integer(max_iter), tol,
                    if (require_converged) "they are left out of the intervals"
                    else "their shares may sit near the base solution; consider require_converged = TRUE or a larger max_iter"),
            call. = FALSE)
  arr <- array(NA_real_, c(n_boot, p, ncol(x)), dimnames = list(NULL, fac, el))
  for (b in which(used)) arr[b, , ] <- out[[b]]$share
  q <- function(a, pr) if (all(is.na(a))) NA_real_ else stats::quantile(a, pr, na.rm = TRUE, names = FALSE)
  summ <- expand.grid(factor = fac, element = el, stringsAsFactors = FALSE)
  summ$base <- fit$percent_of_element[cbind(summ$factor, summ$element)]
  summ$median <- mapply(function(f, e) q(arr[, f, e], 0.5), summ$factor, summ$element)
  summ$lower <- mapply(function(f, e) q(arr[, f, e], 0.025), summ$factor, summ$element)
  summ$upper <- mapply(function(f, e) q(arr[, f, e], 0.975), summ$factor, summ$element)
  summ$replicates_used <- sum(used)
  structure(list(mapping = mapping, complete = complete, used = used, require_converged = require_converged,
                 percent = arr, summary = summ,
                 replicates = data.frame(replicate = seq_len(n_boot), origin_id = draws$origin_id,
                   samples = vapply(out, `[[`, integer(1), "n_rows"),
                   Q_huber = vapply(out, `[[`, numeric(1), "Q_huber"),
                   Q_robust = vapply(out, `[[`, numeric(1), "Q"),
                   converged = conv,
                   iterations = vapply(out, function(r) as.integer(r$iterations), integer(1)),
                   unmapped_factors = unm, complete = complete),
                 draws = draws[c("origin_id", "counts")], grid_origins = origins,
                 cell_size = cell_size, min_r = min_r, n_boot = n_boot),
            class = "geocensor_pmf_bootstrap")
}

#' @export
print.geocensor_pmf_bootstrap <- function(x, ...) {
  cat(sprintf("PMF cell bootstrap: %d replicates, %s km cells, %d complete (every factor matched once)\n",
              x$n_boot, format(x$cell_size / 1000), sum(x$complete)))
  if (!is.null(x$replicates$converged)) {
    nc <- sum(x$complete & !x$replicates$converged)
    if (nc) cat(sprintf("  %d complete replicates did not converge (%s)\n", nc,
                        if (isTRUE(x$require_converged)) "left out of the intervals" else "included in the intervals"))
  }
  cat("Times each base factor was matched:\n")
  print(x$mapping, row.names = FALSE)
  invisible(x)
}

# Robust Q contributed by each element (column).
.pmf_qcols <- function(x, s, G, F, w, robust, alpha, lims = NULL) {
  r <- .pmf_resid(x, G %*% F, .pmf_lim_prep(lims)) / s
  q <- w * r^2
  if (robust) { big <- abs(r) > alpha; q[big] <- (w * alpha * abs(r))[big] }
  colSums(q)
}

#' Test a PMF solution by pinning profile entries to zero
#'
#' Checks whether part of a solution is forced by the data or is one of
#' several equally good rotations. Chosen profile entries (for example Ag in
#' a felsic factor) are held at zero, the model is refitted from the base
#' solution, and the rise in Q is compared with a refit that has no
#' constraint. A small rise means the data do not require that entry; a large
#' one means they do.
#'
#' @param inputs A [pmf_inputs()] result, or a list with matrices `x` and `s`,
#'   the same data the base fit used.
#' @param fit The base [pmf()] fit.
#' @param zero A named list: names are factor names (`"F3"`), values are the
#'   elements to hold at zero in that factor, e.g. `list(F3 = "Ag")`.
#' @param max_iter,tol Iteration cap and convergence tolerance for both refits.
#'
#' @return A list of class `geocensor_pmf_constrained` with `dQ` (rise in
#'   robust Q over the unconstrained refit), `dQ_percent`, `Q_control`,
#'   `Q_constrained`, `percent_of_element` for the `control` and `constrained`
#'   refits, `profiles` and `contributions` of both, `Q_by_element` (each element's own Q in both
#'   refits and its change in percent), the constraint `zero`, `moved` (for
#'   each pinned element, its share (%) in every factor before and after),
#'   `factor_match` (how well each constrained factor's contributions correlate
#'   with the same factor, and with its best match, in the control refit) and
#'   `relabelled`.
#'
#' @details
#' Both refits start from the base solution and use its weights, robust
#' setting and `alpha`, so the difference in Q is due to the constraint and
#' not to further convergence. Each element of a factor profile is updated on
#' its own in the fitting algorithm, so holding an entry at zero is an exact
#' constraint, not a penalty. As a guide from EPA PMF practice, a rise of less
#' than about 0.5% of Q is usually treated as within the rotational freedom of
#' the solution, and a rise of several percent as a constraint the data
#' resist; this is a convention, not a test with a known error rate. With many
#' elements the total Q dilutes a change confined to one element, so also look
#' at that element's own Q in `Q_by_element`: a pinned element whose own Q rises
#' by tens of percent is poorly fitted without the pinned entry, even if total Q
#' barely moves.
#'
#' A constraint can be dodged: the refit may rebuild the constrained factor in
#' another factor's slot, so the pinned element sits in the same kind of
#' factor as before and Q barely rises. `relabelled` is `TRUE` (with a warning)
#' when any factor, constrained or not, matches a different control factor
#' best, or correlates below 0.8 with its own. Checking every factor is
#' deliberate: a constraint can leave its own factor in place and reshape
#' another one instead. When the flag is set, the Q change describes a
#' different solution, not only the pinned entry, and should be reported with
#' that caveat (see `factor_match` for which factor moved).
#' @references
#' Paatero, P.; Hopke, P. K. Rotational tools for factor analytic models.
#' *Journal of Chemometrics* 2009, 23 (2), 91-100. \doi{10.1002/cem.1197}
#' @seealso [pmf()], [pmf_bootstrap()]
#' @examples
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
#'            ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
#' G <- cbind(rlnorm(300, 0, 0.4), rlnorm(300, -2, 1))
#' x <- G %*% F * exp(rnorm(1500, 0, 0.05))
#' rownames(x) <- paste0("s", seq_len(nrow(x)))   # record IDs let refits check records
#' inp <- list(x = x, s = 0.1 * x + 0.01)
#' fit <- pmf(inp$x, inp$s, p = 2, n_starts = 2)
#' ore <- rownames(fit$profiles)[which.max(fit$profiles[, "Pb"])]
#' # pinning Ag in the ore factor should cost a lot of Q
#' pinned <- pmf_constrained(inp, fit, zero = stats::setNames(list("Ag"), ore))
#' print(pinned)
#' pinned$dQ_percent
#' @export
pmf_constrained <- function(inputs, fit, zero, max_iter = 2000L, tol = 1e-8) {
  if (!inherits(fit, "geocensor_pmf")) stop("fit must be a pmf() result", call. = FALSE)
  if (!is.list(inputs) || !is.matrix(inputs$x) || !is.matrix(inputs$s) ||
      !identical(dim(inputs$x), dim(inputs$s)))
    stop("inputs must hold matrices x and s of the same shape", call. = FALSE)
  x <- inputs$x; s <- inputs$s; lims <- inputs$limits
  .pmf_check_same_records(x, fit)
  if (!is.null(fit$weak)) s[, fit$weak] <- 3 * s[, fit$weak]
  fac <- rownames(fit$profiles); el <- colnames(x)
  if (!is.list(zero) || !length(zero) || is.null(names(zero)) || !all(names(zero) %in% fac))
    stop("zero must be a list named by factor, e.g. list(F3 = \"Ag\")", call. = FALSE)
  mask <- matrix(FALSE, length(fac), length(el), dimnames = list(fac, el))
  for (k in names(zero)) {
    bad <- setdiff(zero[[k]], el)
    if (length(bad)) stop("Unknown elements: ", paste(bad, collapse = ", "), call. = FALSE)
    mask[k, zero[[k]]] <- TRUE
  }
  if (any(rowSums(mask) == ncol(mask))) stop("A factor cannot have every element pinned", call. = FALSE)
  for (nm in c("max_iter")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != round(v))
      stop(nm, " must be a positive whole number", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop("tol must be a positive number", call. = FALSE)
  w <- if (is.null(fit$weights)) rep(1, nrow(x)) else fit$weights
  start <- list(G = fit$contributions, F = fit$profiles)
  ctl <- .pmf_fit(x, s, fit$p, fit$robust, fit$alpha, max_iter, tol, w, start = start, lims = lims)
  con <- .pmf_fit(x, s, fit$p, fit$robust, fit$alpha, max_iter, tol, w, start = start, zero = mask, lims = lims)
  name <- function(f) { dimnames(f$F) <- list(fac, el); colnames(f$G) <- fac; f }
  ctl <- name(ctl); con <- name(con)
  pc <- .pmf_share(ctl$G, ctl$F, w); pk <- .pmf_share(con$G, con$F, w)
  qc <- .pmf_qcols(x, s, ctl$G, ctl$F, w, fit$robust, fit$alpha, lims)
  qk <- .pmf_qcols(x, s, con$G, con$F, w, fit$robust, fit$alpha, lims)
  rr <- suppressWarnings(stats::cor(con$G, ctl$G)); rr[!is.finite(rr)] <- 0
  best <- apply(rr, 1, which.max)
  factor_match <- data.frame(factor = fac, r_with_same_factor = round(diag(rr), 4),
                             best_match = fac[best], r_best = round(apply(rr, 1, max), 4), row.names = NULL)
  relabelled <- any(best != seq_along(fac)) || any(diag(rr) < 0.8)
  if (relabelled)
    warning("The constrained refit rebuilt factors in different slots (see factor_match); ",
            "the rise in Q then does not measure the constraint as intended", call. = FALSE)
  pinned <- unique(unlist(zero))
  moved <- do.call(rbind, lapply(pinned, function(e)
    data.frame(element = e, factor = fac, control = pc[, e], constrained = pk[, e], row.names = NULL)))
  structure(list(dQ = con$Q_robust - ctl$Q_robust,
                 dQ_percent = 100 * (con$Q_robust - ctl$Q_robust) / ctl$Q_robust,
                 Q_control = ctl$Q_robust, Q_constrained = con$Q_robust,
                 converged = c(control = ctl$converged, constrained = con$converged),
                 iterations = c(control = ctl$iterations, constrained = con$iterations),
                 percent_of_element = list(control = pc, constrained = pk),
                 profiles = list(control = ctl$F, constrained = con$F),
                 contributions = list(control = ctl$G, constrained = con$G),
                 Q_by_element = data.frame(element = el, control = unname(qc), constrained = unname(qk),
                                           change_percent = unname(100 * (qk - qc) / qc)),
                 zero = zero, moved = moved, factor_match = factor_match, relabelled = relabelled),
            class = "geocensor_pmf_constrained")
}

#' @export
print.geocensor_pmf_constrained <- function(x, ...) {
  what <- paste(sprintf("%s in %s", vapply(x$zero, paste, character(1), collapse = ", "), names(x$zero)),
                collapse = "; ")
  cat(sprintf("PMF with %s held at zero: Q rises by %.4g (%.3f%%)\n", what, x$dQ, x$dQ_percent))
  if (isTRUE(x$relabelled)) cat("  Warning: factors were rebuilt in different slots; see $factor_match\n")
  qe <- x$Q_by_element[x$Q_by_element$element %in% unique(unlist(x$zero)), ]
  for (i in seq_len(nrow(qe))) cat(sprintf("  %s's own Q rises by %.1f%%\n", qe$element[i], qe$change_percent[i]))
  m <- x$moved; m <- m[m$control >= 0.5 | m$constrained >= 0.5, ]
  m$control <- round(m$control, 1); m$constrained <- round(m$constrained, 1)
  cat("Share of each pinned element by factor (%), before and after:\n")
  print(m, row.names = FALSE)
  invisible(x)
}

#' Tune PMF uncertainties to the fit
#'
#' The uncertainties given to [pmf()] are assumptions, and when they are too
#' small Q is inflated and robust mode down-weights many ordinary values. This
#' helper fits the model, measures how widely each element's scaled residuals
#' spread, and raises that element's error fraction until the spread is about
#' 1, repeating a few times.
#'
#' @param inputs A [pmf_inputs()] result.
#' @param p Number of factors to tune with.
#' @param n_iter Number of tuning rounds (each one fit). Default 3.
#' @param inflate_only Logical; only ever raise error fractions (default
#'   `TRUE`). See Details for why lowering them is risky.
#' @param max_error_fraction Upper limit for any error fraction. Default 1.
#' @param subset Optional element names to drop before tuning, for example
#'   major elements in a traces-only model.
#' @param min_error_fraction Floor for lowered fractions (default 0.01), used
#'   and checked only with `inflate_only = FALSE`: a spread of 0 (a perfect
#'   fit) would otherwise give a zero fraction that later calls reject. Raise-
#'   only tuning ignores it, so an initial fraction below 0.01 is kept and a
#'   `max_error_fraction` below 0.01 remains valid. Name it when you pass it.
#' @param ... Passed to [pmf()] (for example `weights`, `alpha`, `n_starts`,
#'   `seed`, `cores`). The seed is recorded in `settings`: omitted, [pmf()]'s
#'   default fixed seed (1) is used (`seed_mode = "default"`); a whole number is
#'   used as given (`"explicit"`); `seed = NULL` uses the caller's RNG stream
#'   (`"caller_rng"`), recorded as `seed = NULL` with the starting RNG kind and
#'   state in `initial_rng`, so a serial run (`cores = 1`) can be replayed by
#'   restoring them.
#'
#' @return A list of class `geocensor_pmf_tuning` with `inputs` (a
#'   [pmf_inputs()]-style object with the tuned `s` and `error_fraction`, ready
#'   for [pmf()], [pmf_bootstrap()] and [pmf_constrained()]), `fit` (the fit
#'   made with the tuned uncertainties), and `history` (one row per round and
#'   element: error fraction used, residual spread, and Q/Qexp of that round),
#'   and `settings` (the tuning arguments actually used, including the seed
#'   passed to [pmf()], `seed_mode` and, in caller-RNG mode, `initial_rng`).
#'
#' @details
#' An element's spread is `stats::mad()` of its scaled residuals
#' `(x - G F) / s`, using R's default normal-consistency constant (1.4826)
#' once, so a standard normal residual has spread near 1. The MAD ignores a
#' few gross outliers. Each round multiplies
#' its error fraction by that spread and rebuilds the uncertainties of exact
#' values as `sqrt((error_fraction * x)^2 + (MDL / 2)^2)`. With substituted
#' nondetects and over-range values (`censored = "substitute"`) their
#' uncertainties are left as [pmf_inputs()] set them; with
#' `censored = "interval"` they are rebuilt the same way at their limit (or, for
#' a missing value, at its placeholder), as [pmf_inputs()] defines them. The last
#' round's fit uses the final error fractions, so its spreads show how well
#' the tuning converged.
#'
#' Lowering error fractions is allowed only with `inflate_only = FALSE`, and it
#' can feed on itself: an element that the model fits closely, often because a
#' factor has formed around it alone, gets a smaller uncertainty, so it weighs
#' more, so the factor fits it even more closely. This feedback can create
#' factors dominated by single elements. Raising only avoids
#' that, at the cost of leaving elements fitted better than their starting
#' fraction implies with a spread below 1. Because the MAD ignores the tails,
#' Q/Qexp of a tuned fit can still be well above 1 when residuals are
#' heavy-tailed. A near-unit central
#' spread does not identify the cause of that excess or establish that the
#' model fits: heavy tails, structured residuals the model does not capture
#' (lack of fit) and misspecified uncertainties can all contribute, and their
#' relative contributions are not resolved by the tuning. Q/Qexp of fits tuned
#' separately at different `p` is not comparable.
#'
#' Tuning uses the model it is tuning, so the result depends on `p`; Q from a
#' tuned fit is not an independent test of `p`. Tune once at a reasonable `p`,
#' then compare numbers of factors with the tuned uncertainties held fixed.
#' The underlying uncertainty conventions are described by Norris et al.
#' (2014); the repeated MAD-based tuning rule here is a geoCensor heuristic,
#' not an EPA PMF tuning algorithm.
#' @references
#' Norris, G.; Duvall, R.; Brown, S.; Bai, S. *EPA Positive Matrix
#' Factorization (PMF) 5.0 Fundamentals and User Guide*; EPA/600/R-14/108;
#' U.S. Environmental Protection Agency, 2014.
#' \url{https://www.epa.gov/air-research/epa-positive-matrix-factorization-50-fundamentals-and-user-guide}
#' @seealso [pmf_inputs()], [pmf()]
#' @examples
#' \donttest{
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.05, Fe = 30000, Ti = 3000, Cu = 20, Pb = 10),
#'            ore  = c(Ag = 5,    Fe = 3000,  Ti = 10,   Cu = 300, Pb = 600))
#' G <- cbind(rlnorm(300, 0, 0.4), rlnorm(300, -2, 1))
#' x0 <- G %*% F
#' noise <- c(Ag = 0.1, Fe = 0.1, Ti = 0.1, Cu = 0.3, Pb = 0.1)  # Cu is noisier
#' x <- x0 * exp(sweep(matrix(rnorm(length(x0)), nrow(x0)), 2, noise, `*`))
#' inp <- structure(list(x = x, s = 0.1 * x, status = matrix("exact", nrow(x), ncol(x),
#'                       dimnames = dimnames(x)), mdl = setNames(rep(1e-6, 5), colnames(x)),
#'                       error_fraction = setNames(rep(0.1, 5), colnames(x))),
#'                  class = "geocensor_pmf_inputs")
#' tuned <- pmf_tune_uncertainty(inp, p = 2, n_starts = 2)
#' print(tuned)
#' round(tuned$inputs$error_fraction, 2)
#' }
#' @export
pmf_tune_uncertainty <- function(inputs, p, n_iter = 3L, inflate_only = TRUE,
                                 max_error_fraction = 1, subset = NULL, min_error_fraction = 0.01, ...) {
  need <- c("x", "s", "status", "mdl")
  if (!inherits(inputs, "geocensor_pmf_inputs") || !all(need %in% names(inputs)))
    stop("inputs must be a pmf_inputs() result", call. = FALSE)
  if (!is.numeric(n_iter) || length(n_iter) != 1L || !is.finite(n_iter) || n_iter < 1 || n_iter != round(n_iter))
    stop("n_iter must be a positive whole number", call. = FALSE)
  if (!is.logical(inflate_only) || length(inflate_only) != 1L || is.na(inflate_only))
    stop("inflate_only must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(max_error_fraction) || length(max_error_fraction) != 1L ||
      !is.finite(max_error_fraction) || max_error_fraction <= 0)
    stop("max_error_fraction must be a positive number", call. = FALSE)
  # min_error_fraction belongs to the lowering policy only: raise-only tuning
  # never reads it, so it is neither validated nor applied there (an initial
  # fraction below it, or a max_error_fraction below its default, stays valid).
  if (!inflate_only && (!is.numeric(min_error_fraction) || length(min_error_fraction) != 1L ||
      !is.finite(min_error_fraction) || min_error_fraction <= 0 || min_error_fraction > max_error_fraction))
    stop("min_error_fraction must be a positive number no larger than max_error_fraction", call. = FALSE)
  # Seed provenance (re-review of 1.3.1.9004, F1): presence, not value, decides.
  # Omitted -> pmf()'s default fixed seed; a whole number -> that seed; an
  # explicit NULL -> the caller's RNG stream, recorded with its starting state.
  dots <- list(...)
  seed_given <- "seed" %in% names(dots)
  tune_seed <- if (seed_given) dots[["seed"]] else formals(pmf)$seed
  seed_mode <- if (is.null(tune_seed)) "caller_rng" else if (seed_given) "explicit" else "default"
  initial_rng <- NULL
  if (identical(seed_mode, "caller_rng")) {
    # A session with no RNG state yet gets one here, so the starting state
    # can be recorded (this draws once from the caller's stream).
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    initial_rng <- list(kind = RNGkind(), .Random.seed = get(".Random.seed", envir = globalenv(), inherits = FALSE))
  }
  seed_label <- if (identical(seed_mode, "caller_rng")) "caller RNG (seed = NULL)" else
    sprintf("seed %s%s", format(tune_seed), if (identical(seed_mode, "default")) " (pmf() default)" else "")
  keep <- colnames(inputs$x)
  if (!is.null(subset)) {
    bad <- setdiff(subset, keep)
    if (length(bad)) stop("Unknown elements in subset: ", paste(bad, collapse = ", "), call. = FALSE)
    keep <- setdiff(keep, subset)
    if (length(keep) < 3L) stop("Fewer than three elements left after subset", call. = FALSE)
  }
  x <- inputs$x[, keep, drop = FALSE]; st <- inputs$status[, keep, drop = FALSE]
  lims <- .pmf_lim_sub(inputs$limits, TRUE, keep)
  mdl <- inputs$mdl[keep]
  ef <- if (is.null(inputs$error_fraction)) stats::setNames(rep(0.10, length(keep)), keep) else inputs$error_fraction[keep]
  if (any(!is.finite(ef)) || any(ef <= 0)) stop("inputs$error_fraction must be positive", call. = FALSE)
  base_s <- inputs$s[, keep, drop = FALSE]
  build <- function(ef) {
    s <- base_s
    for (j in keep) {
      e <- st[, j] == "exact"
      s[e, j] <- sqrt((ef[[j]] * x[e, j])^2 + (0.5 * mdl[[j]])^2)
      if (!is.null(lims)) {
        # Interval mode: a censored or missing value's uncertainty is that of an
        # exact value at its limit (or placeholder), as pmf_inputs() builds it,
        # so it must follow the tuned error fraction too.
        cen <- lims$lower[, j] != lims$upper[, j]
        at <- ifelse(st[, j] == "left", lims$upper[, j], ifelse(st[, j] == "right", lims$lower[, j], x[, j]))
        s[cen, j] <- sqrt((ef[[j]] * at[cen])^2 + (0.5 * mdl[[j]])^2)
      }
    }
    s
  }
  hist <- list(); fit <- NULL
  for (it in seq_len(n_iter + 1L)) {
    s <- build(ef)
    fit <- pmf(x, s, p = p, limits = lims, ...)
    # Spread over exact values only: censored values inside their interval
    # have zero residual and would make the spread look too small.
    spread <- vapply(keep, function(j) {
      v <- fit$scaled_residuals[st[, j] == "exact", j]
      # stats::mad() already applies the 1.4826 normal-consistency constant.
      if (length(v) < 10L) 1 else stats::mad(v)
    }, numeric(1))
    hist[[it]] <- data.frame(round = it - 1L, element = keep, error_fraction = unname(ef),
                             spread = unname(spread), Q_ratio = fit$Q_ratio)
    if (it <= n_iter) {
      new <- ef * spread
      ef <- if (inflate_only) {
        # Raise only: unchanged from 1.3.1.9002. A fraction never falls, so it
        # cannot reach zero, and min_error_fraction plays no part.
        pmin(pmax(new, ef), max_error_fraction)
      } else {
        # Lowering never goes below min_error_fraction, so a perfect fit
        # (spread 0) cannot produce a zero fraction that pmf_inputs()/pmf()
        # would reject.
        pmin(pmax(new, min_error_fraction), max_error_fraction)
      }
    }
  }
  out <- inputs
  out$x <- x; out$s <- s; out$status <- st; out$mdl <- mdl; out$error_fraction <- ef
  out$limits <- lims
  if (!is.null(out$signal_to_noise)) out$signal_to_noise <- colMeans(ifelse(x > s, (x - s) / s, 0))
  out$rules <- c(inputs$rules, sprintf("Error fractions tuned with pmf_tune_uncertainty(p = %d, %d rounds, %s, %s)",
                                       as.integer(p), as.integer(n_iter),
                                       if (inflate_only) "raise only" else sprintf("raise or lower, floor %g", min_error_fraction),
                                       seed_label),
                 if (!is.null(subset)) paste("Dropped:", paste(subset, collapse = ", ")))
  settings <- list(p = as.integer(p), n_iter = as.integer(n_iter), inflate_only = inflate_only,
                   max_error_fraction = max_error_fraction,
                   min_error_fraction = if (inflate_only) NA_real_ else min_error_fraction,
                   subset = subset, seed = tune_seed, seed_mode = seed_mode, initial_rng = initial_rng)
  structure(list(inputs = out, fit = fit, history = do.call(rbind, hist), settings = settings),
            class = "geocensor_pmf_tuning")
}

#' @export
print.geocensor_pmf_tuning <- function(x, ...) {
  h <- x$history; r <- split(h, h$round)
  cat(sprintf("PMF uncertainty tuning: %d rounds, %d elements\n", length(r) - 1L, length(unique(h$element))))
  for (z in r) cat(sprintf("  round %d: Q/Qexp %.2f, residual spread %.2f-%.2f\n", z$round[1],
                           z$Q_ratio[1], min(z$spread), max(z$spread)))
  ef <- sort(x$inputs$error_fraction, decreasing = TRUE)
  cat("Largest error fractions:", paste(sprintf("%s %.2f", names(ef)[1:min(6, length(ef))],
                                                 ef[1:min(6, length(ef))]), collapse = ", "), "\n")
  invisible(x)
}

# Contributions for new samples with profiles held fixed (weighted, robust HALS on G only).
.pmf_fit_G <- function(x, s, F, w, robust, alpha, max_iter = 300L, tol = 1e-6, lims = NULL) {
  n <- nrow(x); p <- nrow(F); eps <- 1e-12
  W0 <- w / s^2; W <- W0
  G <- matrix(stats::runif(n * p, 0.5, 1.5), n, p)
  G <- G * (sum(x) / sum(G %*% F))
  lp <- .pmf_lim_prep(lims)
  R <- .pmf_resid(x, G %*% F, lp); q_old <- Inf
  for (it in seq_len(max_iter)) {
    if (!is.null(lp)) R <- .pmf_resid(x, G %*% F, lp)
    for (k in seq_len(p)) {
      Rk <- R + outer(G[, k], F[k, ])
      G[, k] <- pmax(eps, drop((W * Rk) %*% F[k, ]) / pmax(drop(W %*% F[k, ]^2), eps))
      R <- Rk - outer(G[, k], F[k, ])
    }
    r <- R / s
    if (robust) {
      big <- abs(r) > alpha
      W <- W0; W[big] <- W0[big] * alpha / abs(r[big])
    }
    q <- sum(W * R^2)
    if (q <= 0 || (is.finite(q_old) && abs(q_old - q) < tol * q)) break
    q_old <- q
  }
  G
}

# Held-out score of residuals (per value), on the same criterion that chose the
# start: r^2, or with robust = TRUE the Huber loss (2 alpha |r| - alpha^2 beyond
# alpha) for select = "Q_huber", or the linear tail (alpha |r|) for "Q_robust".
.pmf_score <- function(r, w, robust, alpha, select = "Q_robust") {
  v <- r^2
  if (robust) {
    big <- abs(r) > alpha
    v[big] <- if (select == "Q_huber") 2 * alpha * abs(r[big]) - alpha^2 else alpha * abs(r[big])
  }
  sum(w * v) / (sum(w) * ncol(r))
}

#' Choose the number of PMF factors by cell-blocked cross-validation
#'
#' Compares numbers of factors by how well a model fitted without some places
#' predicts them. Whole grid cells are held out, so a held-out sample's
#' neighbours are not in the training data. The elements are also split at
#' random into groups; for each held-out sample and each group, its factor
#' contributions are estimated from the other elements, with the training
#' profiles held fixed, and the group's values are predicted and scored. This
#' is bi-cross-validation (Owen and Perry 2009): scoring a sample on the same
#' values used to fit its contributions would always favour more factors.
#'
#' @param inputs A [pmf_inputs()] result (or [pmf_tune_uncertainty()]
#'   `$inputs`), or a list with matrices `x` and `s` with `record_id` row
#'   names.
#' @param coords Data frame with `record_id`, `x_m` and `y_m`.
#' @param p Numbers of factors to compare. Default `5:10`.
#' @param weights Optional positive weight per sample (for example cell
#'   declustering weights), used both in training and in the score.
#' @param folds Number of folds of cells. Default 5.
#' @param element_folds Number of element groups predicted in turn. Default 4,
#'   so contributions are estimated from three quarters of the elements; with
#'   only two groups a factor can lose all its tracer elements.
#' @param cell_size Width (m) of the cells that are held out together.
#'   Default 20000.
#' @param robust,alpha As in [pmf()]; the score uses the same robust rule.
#' @param n_starts Random starts per training fit. Default 1.
#' @param max_iter,tol Iteration cap and tolerance for training fits.
#' @param seed Random seed (folds, element halves and starts); the caller's
#'   random-number state is restored.
#' @param cores Processes (macOS and Linux only); results do not depend on it.
#' @param weak Optional elements treated as weak (uncertainty tripled), as in
#'   [pmf()], so a model with weak elements is cross-validated as it is fitted.
#' @param element_repeats Number of independent random partitions of the
#'   elements into `element_folds` groups; the score is averaged over them.
#'   Default 5. The first partition is the one earlier versions used, so
#'   `element_repeats = 1` reproduces them. See Details.
#' @param select As in [pmf()]: the score that chooses among each training
#'   fold's starts, also used to score held-out values (linear tail for
#'   `"Q_robust"`, the default, which with `element_repeats = 1` reproduces
#'   versions before 1.3.1.9001; Huber loss for `"Q_huber"`).
#'
#' @return A list of class `geocensor_pmf_cv` with `scores` (one row per
#'   number of factors and fold: the mean robust squared scaled prediction
#'   error of held-out values, weighted, averaged over element partitions, and
#'   its standard deviation across partitions), `element_scores` (mean score of
#'   each held-out element per number of factors), `element_partitions`, `summary` (mean and standard error
#'   across folds per number of factors, with `best` marking the lowest mean
#'   and `one_se` the smallest number of factors within one standard error of
#'   it), `folds` (the fold of every sample) and `element_groups`.
#'
#' @details
#' A score near 1 means held-out values are predicted about as well as their
#' uncertainties say they can be. The score usually falls steeply while added
#' factors capture real structure and then flattens or rises once they fit
#' noise. The one-standard-error choice is the conventional, more cautious
#' pick. Results depend on the uncertainties, so tune them first
#' ([pmf_tune_uncertainty()]) and keep them fixed across `p`.
#'
#' Each training fit starts from random values, as in [pmf()]. The number of
#' fits is `length(p) * folds * n_starts`, so this is slow on large data;
#' `cores` helps.
#'
#' Two cautions. Uncertainties tuned on all samples (and at one `p`) are used
#' for every fold, so held-out samples have influenced their own uncertainty
#' scale slightly. And the score need not behave smoothly in `p`: a single
#' element partition can put all tracers of one factor in the same held-out
#' group, so that factor cannot be estimated from the remaining elements.
#' The held-out tracers can then dominate the prediction error. Elements that
#' trace a factor together should not all be held out at once, so use several
#' partitions and look at `element_scores`. Check the
#' whole curve and the interpretability of the factors before choosing; a
#' minimum at the smallest `p` tried is a reason to widen `p`, and a minimum at
#' a `p` too small to separate known sources is not a usable answer.
#' @references
#' Owen, A. B.; Perry, P. O. Bi-cross-validation of the SVD and the
#' nonnegative matrix factorization. *Annals of Applied Statistics* 2009,
#' 3 (2), 564-594. \doi{10.1214/08-AOAS227}
#' @seealso [pmf()], [pmf_tune_uncertainty()]
#' @examples
#' \donttest{
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.05, Fe = 30000, Ti = 3000, Cu = 20, Pb = 10, Zn = 50),
#'            ore  = c(Ag = 5,    Fe = 3000,  Ti = 10,   Cu = 300, Pb = 600, Zn = 900),
#'            carb = c(Ag = 0.01, Fe = 300,   Ti = 5,    Cu = 2,  Pb = 2,  Zn = 5))
#' n <- 400
#' xy <- data.frame(record_id = sprintf("r%03d", 1:n),
#'                  x_m = runif(n, 0, 4e5), y_m = runif(n, 0, 4e5))
#' G <- cbind(rlnorm(n, 0, 0.4), rlnorm(n, -2, 1), rlnorm(n, -1, 0.8))
#' x <- G %*% F * exp(rnorm(n * 6, 0, 0.1))
#' rownames(x) <- xy$record_id
#' cv <- pmf_cv(list(x = x, s = 0.1 * x), xy, p = 1:3, folds = 4, cell_size = 50000)
#' print(cv)
#' cv$summary
#' }
#' @export
pmf_cv <- function(inputs, coords, p = 5:10, weights = NULL, folds = 5L, element_folds = 4L,
                   cell_size = 20000, robust = TRUE, alpha = 4, n_starts = 1L, max_iter = 2000L,
                   tol = 1e-6, seed = 1L, cores = 1L, weak = NULL, element_repeats = 5L,
                   select = c("Q_robust", "Q_huber")) {
  select <- match.arg(select)
  if (!is.list(inputs) || !is.matrix(inputs$x) || !is.matrix(inputs$s) ||
      !identical(dim(inputs$x), dim(inputs$s)))
    stop("inputs must hold matrices x and s of the same shape", call. = FALSE)
  x <- inputs$x; s <- inputs$s; n <- nrow(x); m <- ncol(x); lims <- inputs$limits
  if (!is.null(weak)) {
    bad <- setdiff(weak, colnames(x))
    if (length(bad)) stop("Unknown weak elements: ", paste(bad, collapse = ", "), call. = FALSE)
    s[, weak] <- 3 * s[, weak]                       # as in pmf(), for training and scoring
  }
  ids <- rownames(x)
  if (is.null(ids) || anyDuplicated(ids)) stop("inputs$x needs unique row names (record_id)", call. = FALSE)
  if (any(!is.finite(x)) || any(x < 0) || any(!is.finite(s)) || any(s <= 0))
    stop("x must be finite and non-negative and s finite and positive", call. = FALSE)
  if (!is.data.frame(coords) || !all(c("record_id", "x_m", "y_m") %in% names(coords)))
    stop("coords needs record_id, x_m and y_m", call. = FALSE)
  cid <- as.character(coords$record_id)
  if (anyNA(cid) || anyDuplicated(cid)) stop("coords record_id must be unique", call. = FALSE)
  i <- match(ids, cid)
  if (anyNA(i)) stop(sprintf("%d samples have no coordinates", sum(is.na(i))), call. = FALSE)
  xm <- coords$x_m[i]; ym <- coords$y_m[i]
  if (!is.numeric(xm) || !is.numeric(ym) || any(!is.finite(c(xm, ym)))) stop("Coordinates must be finite", call. = FALSE)
  if (!is.numeric(p) || !length(p) || any(!is.finite(p)) || any(p != round(p)) || any(p < 1) ||
      any(p >= m - ceiling(m / max(2, element_folds))))
    stop("p must be whole numbers smaller than the number of elements used to estimate contributions",
         call. = FALSE)
  for (nm in c("folds", "element_folds", "n_starts", "max_iter", "element_repeats")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != round(v))
      stop(nm, " must be a positive whole number", call. = FALSE)
  }
  if (folds < 2) stop("folds must be at least 2", call. = FALSE)
  if (element_folds < 2 || element_folds > m) stop("element_folds must be from 2 to the number of elements", call. = FALSE)
  if (!is.numeric(cell_size) || length(cell_size) != 1L || !is.finite(cell_size) || cell_size <= 0)
    stop("cell_size must be one positive number", call. = FALSE)
  w <- .pmf_weights(weights, n, ids); cores <- .pmf_cores(cores)
  cell <- paste(floor(xm / cell_size), floor(ym / cell_size))
  ucell <- unique(cell)
  if (length(ucell) < folds) stop("Fewer occupied cells than folds", call. = FALSE)
  setup <- .pmf_with_seed(seed, {
    fc <- sample(rep_len(seq_len(folds), length(ucell)))
    half <- sample(rep_len(seq_len(element_folds), m))
    jobs <- expand.grid(fold = seq_len(folds), p = sort(unique(as.integer(p))))
    jobs$seed <- sample.int(.Machine$integer.max, nrow(jobs))
    # Further element partitions are drawn after everything above, so the
    # first partition, the folds and the start seeds do not depend on
    # element_repeats (element_repeats = 1 reproduces earlier versions).
    halves <- cbind(half, vapply(seq_len(element_repeats - 1L), function(i) sample(rep_len(seq_len(element_folds), m)),
                                 integer(m)))
    list(fold = fc[match(cell, ucell)], half = half, halves = halves, jobs = jobs)
  })
  fold <- setup$fold; half <- setup$half; halves <- setup$halves; jobs <- setup$jobs
  one <- function(j) {
    f <- jobs$fold[j]; k <- jobs$p[j]
    tr <- which(fold != f); te <- which(fold == f)
    wtr <- w[tr] / mean(w[tr])
    fits <- .pmf_with_seed(jobs$seed[j], lapply(seq_len(n_starts), function(r)
      .pmf_fit(x[tr, , drop = FALSE], s[tr, , drop = FALSE], k, robust, alpha, max_iter, tol, wtr,
               lims = .pmf_lim_sub(lims, tr))))
    best <- fits[[which.min(vapply(fits, `[[`, numeric(1), select))]]
    wte <- w[te] / mean(w[te])
    rep_score <- numeric(ncol(halves)); el_score <- matrix(NA_real_, ncol(halves), m)
    for (q in seq_len(ncol(halves))) {
      hv <- halves[, q]; sc <- numeric(element_folds); nv <- numeric(element_folds)
      for (h in seq_len(element_folds)) {
        a <- hv != h; b <- hv == h
        if (!any(b)) next
        sd_h <- (jobs$seed[j] %% 1000003L) + 1000003L * (q - 1L) + h   # stays an integer seed
        G <- .pmf_with_seed(if (q == 1L) jobs$seed[j] + h else sd_h,
                            .pmf_fit_G(x[te, a, drop = FALSE], s[te, a, drop = FALSE],
                                       best$F[, a, drop = FALSE], wte, robust, alpha,
                                       lims = .pmf_lim_sub(lims, te, a)))
        r <- .pmf_resid(x[te, b, drop = FALSE], G %*% best$F[, b, drop = FALSE],
                        .pmf_lim_prep(.pmf_lim_sub(lims, te, b))) / s[te, b, drop = FALSE]
        sc[h] <- .pmf_score(r, wte, robust, alpha, select); nv[h] <- sum(b)
        el_score[q, b] <- vapply(seq_len(ncol(r)), function(i) .pmf_score(r[, i, drop = FALSE], wte, robust, alpha, select), numeric(1))
      }
      rep_score[q] <- sum(sc * nv) / sum(nv)
    }
    list(row = data.frame(p = k, fold = f, score = mean(rep_score), score_sd_partitions = if (length(rep_score) > 1) stats::sd(rep_score) else NA_real_,
                          train_samples = length(tr), test_samples = length(te), converged = best$converged,
                          iterations = best$iterations),
         el = colMeans(el_score, na.rm = TRUE))
  }
  res <- .pmf_lapply(seq_len(nrow(jobs)), one, cores)
  sc <- do.call(rbind, lapply(res, `[[`, "row"))
  el_tab <- do.call(rbind, lapply(split(seq_len(nrow(sc)), sc$p), function(ii)
    data.frame(p = sc$p[ii[1]], element = colnames(x), score = colMeans(do.call(rbind, lapply(res[ii], `[[`, "el"))))))
  rownames(el_tab) <- NULL
  summ <- do.call(rbind, lapply(split(sc, sc$p), function(z)
    data.frame(p = z$p[1], mean = mean(z$score), se = stats::sd(z$score) / sqrt(nrow(z)),
               converged = sum(z$converged), fits = nrow(z))))
  summ$best <- summ$mean == min(summ$mean)
  lim <- summ$mean[summ$best] + summ$se[summ$best]
  summ$one_se <- summ$p == min(summ$p[summ$mean <= lim])
  rownames(summ) <- NULL
  structure(list(scores = sc, summary = summ, element_scores = el_tab, folds = stats::setNames(fold, ids),
                 element_groups = stats::setNames(half, colnames(x)),
                 element_partitions = `rownames<-`(halves, colnames(x)), cell_size = cell_size),
            class = "geocensor_pmf_cv")
}

#' @export
print.geocensor_pmf_cv <- function(x, ...) {
  cat(sprintf("PMF cross-validation: %d folds of %s km cells\n", max(x$scores$fold), format(x$cell_size / 1000)))
  s <- x$summary
  for (i in seq_len(nrow(s))) cat(sprintf("  p = %2d: score %.4f (se %.4f)%s%s\n", s$p[i], s$mean[i], s$se[i],
                                          if (s$best[i]) "  lowest" else "", if (s$one_se[i]) "  one-SE choice" else ""))
  invisible(x)
}

#' How far can one factor's share of an element move?
#'
#' Scans the rotational freedom of a [pmf()] solution for one element in one
#' factor. The element's profile value is tied to a reference element of the
#' same factor (by default the element the factor carries most of, other than
#' the one scanned) at a series of multiples of their fitted ratio, the model is
#' refitted from the base solution each time, and the element's share in that
#' factor is recorded with the rise in Q. The range is the set of shares
#' reached along this path while Q stays within `threshold` percent of the
#' unconstrained refit, interpolated between scan points (see Details).
#'
#' @inheritParams pmf_constrained
#' @param factor Factor name, e.g. `"F7"`.
#' @param element Element name, e.g. `"Ag"`.
#' @param reference Element the scanned element is tied to. Default: the
#'   element with the largest share in `factor`, other than `element`.
#' @param multipliers Multiples of the fitted ratio to hold. Default
#'   `c(0, 0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5, 2, 3)`; 1 is the unconstrained refit and
#'   0 is the same as pinning the element to zero.
#' @param threshold Allowed rise in Q, in percent. Default 0.5.
#' @param cores Processes (macOS and Linux only).
#'
#' @return A list of class `geocensor_pmf_share_range` with `scan` (one row
#'   per multiplier: the element's share in the factor, Q rise in percent,
#'   change in the element's own Q, and whether factors were rebuilt in other
#'   slots), `range` (lowest and highest share within the threshold), `open`
#'   (which ends reached the edge of the scan, so the true range may extend
#'   further), `reference`, and the settings.
#'
#' @details
#' A factor's overall scale is free in PMF: contributions can grow while the
#' whole profile shrinks. Holding one profile value at a fixed amount is
#' therefore no constraint at all, because the rest of the profile simply
#' rescales around it. A ratio between two elements of the same profile is
#' unaffected by that rescaling, so tying the element to a reference element
#' is a real constraint. In the fitting algorithm the tied pair is updated
#' jointly in closed form, so the constraint is exact.
#'
#' Scan points where factors were rebuilt in other slots (see
#' [pmf_constrained()]) are reported but not used: the share there no longer belongs to
#' the same factor, so the walk out from the base stops at the last scan point
#' before a rebuilt one, and that end is reported as open (a rebuilt point is
#' never stepped over). A walk that reaches multiplier 0 within the threshold
#' is not open, because the tied entry is then zero. An extreme reached
#' anywhere along a walk that ended without crossing the threshold is open.
#'
#' The scan follows one path (one ratio, refitted locally from the base
#' solution), so `range` is the range along that path, not the set of all
#' solutions within the threshold: pinning another factor's share of the same
#' element with [pmf_constrained()] can move this factor's share outside it at
#' a smaller rise in Q. Shares between scan points are interpolated linearly
#' in Q, which places a crossing inside the true one when Q rises faster than
#' linearly; refine `multipliers` near a crossing before quoting it closely.
#' The range describes
#' rotational freedom for the fixed number of factors and uncertainties and
#' complements the sampling intervals of [pmf_bootstrap()]. The default 0.5%
#' threshold is a convention for this local scan, not a calibrated confidence
#' level. The EPA guide also uses percentage-Q limits for constrained-model
#' expressions (Norris et al. 2014, Section 6.2); these differ from the absolute
#' Q-change limits used by DISP. Paatero and Hopke (2009) discuss rotational
#' constraints, and Paatero et al. (2014) distinguish rotational from sampling
#' uncertainty. This local ratio scan does not reproduce EPA DISP or BS-DISP.
#' @references
#' Paatero, P.; Hopke, P. K. Rotational tools for factor analytic models.
#' *Journal of Chemometrics* 2009, 23 (2), 91-100. \doi{10.1002/cem.1197}
#'
#' Paatero, P.; Eberly, S.; Brown, S. G.; Norris, G. A. Methods for estimating
#' uncertainty in factor analytic solutions. *Atmospheric Measurement
#' Techniques* 2014, 7, 781-797. \doi{10.5194/amt-7-781-2014}
#'
#' Norris, G.; Duvall, R.; Brown, S.; Bai, S. *EPA Positive Matrix
#' Factorization (PMF) 5.0 Fundamentals and User Guide*; EPA/600/R-14/108;
#' U.S. Environmental Protection Agency, 2014.
#' \url{https://www.epa.gov/air-research/epa-positive-matrix-factorization-50-fundamentals-and-user-guide}
#' @seealso [pmf_constrained()], [pmf_bootstrap()]
#' @examples
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
#'            ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
#' G <- cbind(rlnorm(300, 0, 0.4), rlnorm(300, -2, 1))
#' x <- G %*% F * exp(rnorm(1500, 0, 0.05))
#' rownames(x) <- paste0("s", seq_len(nrow(x)))   # record IDs let refits check records
#' inp <- list(x = x, s = 0.1 * x + 0.01)
#' fit <- pmf(inp$x, inp$s, p = 2, n_starts = 2)
#' dust <- rownames(fit$profiles)[which.max(fit$profiles[, "Ti"])]
#' pmf_share_range(inp, fit, factor = dust, element = "Pb")
#' @export
pmf_share_range <- function(inputs, fit, factor, element, reference = NULL,
                            multipliers = c(0, 0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5, 2, 3),
                            threshold = 0.5, max_iter = 2000L, tol = 1e-8, cores = 1L) {
  if (!inherits(fit, "geocensor_pmf")) stop("fit must be a pmf() result", call. = FALSE)
  if (!is.list(inputs) || !is.matrix(inputs$x) || !is.matrix(inputs$s) ||
      !identical(dim(inputs$x), dim(inputs$s)))
    stop("inputs must hold matrices x and s of the same shape", call. = FALSE)
  x <- inputs$x; s <- inputs$s; lims <- inputs$limits
  .pmf_check_same_records(x, fit)
  if (!is.null(fit$weak)) s[, fit$weak] <- 3 * s[, fit$weak]
  fac <- rownames(fit$profiles); el <- colnames(x)
  if (!is.character(factor) || length(factor) != 1L || !factor %in% fac)
    stop("factor must be one of: ", paste(fac, collapse = ", "), call. = FALSE)
  if (!is.character(element) || length(element) != 1L || !element %in% el)
    stop("element must be one of the fit's elements", call. = FALSE)
  if (is.null(reference)) {
    sh <- fit$percent_of_element[factor, ]; sh[element] <- -Inf
    reference <- names(which.max(sh))
  } else if (!is.character(reference) || length(reference) != 1L || !reference %in% el || reference == element) {
    stop("reference must be another element of the fit", call. = FALSE)
  }
  if (!is.numeric(multipliers) || !length(multipliers) || any(!is.finite(multipliers)) || any(multipliers < 0))
    stop("multipliers must be non-negative numbers", call. = FALSE)
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) || threshold <= 0)
    stop("threshold must be a positive percentage", call. = FALSE)
  cores <- .pmf_cores(cores)
  multipliers <- sort(unique(setdiff(multipliers, 1)))
  w <- if (is.null(fit$weights)) rep(1, nrow(x)) else fit$weights
  start <- list(G = fit$contributions, F = fit$profiles)
  k <- match(factor, fac); e <- match(element, el); rf <- match(reference, el)
  r0 <- fit$profiles[k, e] / fit$profiles[k, rf]
  runs <- c(list(NULL), lapply(multipliers, function(mlt) list(k = k, e = e, ref = rf, r = mlt * r0)))
  fits <- .pmf_lapply(runs, function(rt)
    .pmf_fit(x, s, fit$p, fit$robust, fit$alpha, max_iter, tol, w, start = start, ratio = rt, lims = lims), cores)
  ctl <- fits[[1]]
  qc <- .pmf_qcols(x, s, ctl$G, ctl$F, w, fit$robust, fit$alpha, lims)
  row <- function(f, mlt) {
    sh <- .pmf_share(f$G, f$F, w)
    qk <- .pmf_qcols(x, s, f$G, f$F, w, fit$robust, fit$alpha, lims)
    rr <- suppressWarnings(stats::cor(f$G, ctl$G)); rr[!is.finite(rr)] <- 0
    data.frame(multiplier = mlt, ratio = f$F[k, e] / f$F[k, rf], share = sh[k, e],
               Q_rise_percent = 100 * (f$Q_robust - ctl$Q_robust) / ctl$Q_robust,
               own_Q_change_percent = 100 * (qk[[e]] - qc[[e]]) / qc[[e]],
               rebuilt = any(apply(rr, 1, which.max) != seq_along(fac)) || any(diag(rr) < 0.8),
               converged = f$converged)
  }
  scan <- do.call(rbind, c(list(row(ctl, 1)), Map(row, fits[-1], multipliers)))
  scan <- scan[order(scan$multiplier), ]; rownames(scan) <- NULL
  rg <- .pmf_range_from_scan(scan, threshold)
  structure(list(scan = scan, range = rg$range, open = rg$open,
                 base_share = fit$percent_of_element[factor, element],
                 factor = factor, element = element, reference = reference, threshold = threshold),
            class = "geocensor_pmf_share_range")
}

# Range of shares reachable within `threshold` percent of Q, walking out from
# the unconstrained refit (multiplier 1) in both directions. Every scan point
# passed on the way counts, not only the end of each walk, because the share
# need not change monotonically with the multiplier. A walk stops at the first
# rebuilt point (its share belongs to another factor; that end is open) or
# where Q first exceeds the threshold (the share there is interpolated). An end
# is open when the extreme share comes from a walk that ran out of scan points
# (other than at multiplier 0) or hit a rebuilt point, so the true range may
# extend further.
.pmf_range_from_scan <- function(scan, threshold) {
  ok <- scan[order(scan$multiplier), ]
  ok$rebuilt[ok$multiplier == 1] <- FALSE
  i1 <- which(ok$multiplier == 1)
  walk <- function(dir) {
    idx <- if (dir < 0) rev(seq_len(i1)) else i1:nrow(ok)
    vals <- ok$share[idx[1]]; last <- idx[1]
    for (j in idx[-1]) {
      if (ok$rebuilt[j]) return(list(values = vals, end = ok$share[last], open = TRUE))
      if (ok$Q_rise_percent[j] > threshold) {
        a <- ok[last, ]; b <- ok[j, ]
        f <- (threshold - a$Q_rise_percent) / (b$Q_rise_percent - a$Q_rise_percent)
        v <- a$share + f * (b$share - a$share)
        return(list(values = c(vals, v), end = v, open = FALSE))
      }
      vals <- c(vals, ok$share[j]); last <- j
    }
    # Running out of scan points at multiplier 0 is not open: the tied entry
    # is then zero, the end of the path.
    list(values = vals, end = ok$share[last], open = ok$multiplier[last] > 0)
  }
  lo <- walk(-1); hi <- walk(1)
  v <- c(lo$values, hi$values)
  # An extreme is open when it comes from a walk that did not end at a
  # threshold crossing, wherever along that walk it lies: the unexplored part
  # of the path beyond the walk's end could reach further (the share need not
  # be monotone in the multiplier).
  from <- function(x, wk) any(abs(wk$values - x) <= 1e-9 * max(1, abs(x)))
  is_open <- function(x) (lo$open && from(x, lo)) || (hi$open && from(x, hi))
  list(range = c(low = min(v), high = max(v)), open = c(low = is_open(min(v)), high = is_open(max(v))))
}

#' @export
print.geocensor_pmf_share_range <- function(x, ...) {
  cat(sprintf("Share of %s in %s (tied to %s): base %.1f%%; within +%.2g%% Q: %s%.1f%% to %s%.1f%%\n",
              x$element, x$factor, x$reference, x$base_share, x$threshold,
              if (x$open[["low"]]) "<= " else "", x$range[["low"]],
              if (x$open[["high"]]) ">= " else "", x$range[["high"]]))
  sc <- x$scan; sc$share <- round(sc$share, 1); sc$Q_rise_percent <- round(sc$Q_rise_percent, 3)
  sc$ratio <- signif(sc$ratio, 3)
  sc$own_Q_change_percent <- round(sc$own_Q_change_percent, 1)
  print(sc, row.names = FALSE)
  invisible(x)
}

#' Compare square-grid and Dirichlet-tile declustering across scales
#'
#' Runs cell declustering ([spatial_cell_weights()]) and Voronoi (Dirichlet
#' tessellation) declustering ([voronoi_weights()]) over a range of scales,
#' fits each medium's censored lognormal ([fit_cen_lognorm()]) and computes
#' censored percentile bounds ([censored_quantile_bounds()]) under each
#' weighting, and lines the two methods up at matched scales. It shows how
#' much a declustered estimate depends on the method and the scale chosen.
#'
#' @param cohort Data frame with a unique `record_id`, a non-missing `medium`,
#'   finite projected coordinates `x_m` and `y_m` in metres, and the standard
#'   censoring columns `detected_val`, `left_cen`, `left_limit`, `right_cen`
#'   and `right_limit` (see [fit_cen_lognorm()]).
#' @param cell_sizes Grid cell widths in metres. Default
#'   `c(5, 10, 20, 40, 80) * 1000`.
#' @param radii Tile radius caps in metres, one per cell size. The default,
#'   `cell_sizes / sqrt(pi)`, gives each cap the same area as the matching
#'   cell, so the two methods are compared at the same scale.
#' @param probs Percentiles to report, as probabilities.
#' @param boundary Optional study-area polygon (`sf` or `sfc`, in the CRS of
#'   `x_m` and `y_m`). Records outside it are left out of every method (with a
#'   warning) before any weights are computed, so grid, tile and unweighted
#'   results describe the same population; the tiles are also clipped to it
#'   (see [voronoi_weights()]).
#' @param grid_origins Passed to [spatial_cell_weights()].
#'
#' @return A list of class `geocensor_declustering_methods` with
#'   * `results`: one row per medium, method (`none`, `grid`, `tiles`) and
#'     scale. Columns give the scale (`cell_size_km`, the matching
#'     `radius_km`), Kish effective sample size, largest weight over the mean,
#'     weighted share of exact values, the fitted geometric mean, and the
#'     lower and upper censored bounds for each percentile (`P50_lower`,
#'     `P50_upper`, ...).
#'   * `matched`: for each medium and scale, tiles over grid for the
#'     geometric mean and each percentile (upper bounds), and the Spearman
#'     correlation between the two sets of weights.
#'   * `spread`: for each medium and statistic, the smallest and largest value
#'     over every weighting tried, and their ratio.
#'   * `weights`: the weights, one column per method and scale, keyed by
#'     `record_id`, for reuse.
#'   * `outside_boundary`: `record_id`s left out because they lie outside
#'     `boundary` (empty without one).
#'
#' @details
#' Both methods give each part of the sampled ground similar influence,
#' however many samples were taken there. The grid does this in blocks whose
#' edges fall wherever the grid happens to lie (averaged over grid origins);
#' the tiles follow the actual sample spacing, and the radius cap stops
#' isolated samples from standing for unlimited ground. Where the two agree at
#' matched scale, the declustered estimate does not depend on that choice.
#' Where they don't, usually in the upper tail, the result depends on a few
#' heavily weighted samples and should be reported with its range.
#'
#' Neither method estimates anything about unsampled ground, and a ratio in
#' `matched` or `spread` is a description of sensitivity, not a confidence
#' interval. Choose the scale from the sampling spacing and geology, not from
#' the estimate it gives.
#'
#' Needs the sf package for the tiles.
#' @seealso [voronoi_weights()], [spatial_cell_weights()],
#'   [declustering_sensitivity()]
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   set.seed(2)
#'   n <- 400
#'   hot <- seq_len(n) <= 250                       # a densely sampled high-value patch
#'   x <- ifelse(hot, stats::runif(n, 0, 20000), stats::runif(n, 0, 200000))
#'   y <- ifelse(hot, stats::runif(n, 0, 20000), stats::runif(n, 0, 200000))
#'   v <- stats::rlnorm(n, log(ifelse(hot, 0.3, 0.1)), 0.5)
#'   cohort <- data.frame(record_id = seq_len(n), medium = "soil", x_m = x, y_m = y,
#'     detected_val = v, left_cen = FALSE, left_limit = NA_real_,
#'     right_cen = FALSE, right_limit = NA_real_)
#'   d <- declustering_method_sensitivity(cohort, cell_sizes = c(10, 20, 40) * 1000)
#'   d
#' } else {
#'   message("Install optional package sf to run this declustering-method comparison.")
#' }
#' @references
#' Deutsch, C. V. DECLUS: A FORTRAN 77 Program for Determining Optimum Spatial
#' Declustering Weights. *Computers & Geosciences* 1989, 15 (3), 325-332.
#' \doi{10.1016/0098-3004(89)90043-5}
#'
#' Isaaks, E. H.; Srivastava, R. M. *An Introduction to Applied Geostatistics*;
#' Oxford University Press, 1989; Chapter 10 (declustering).
#'
#' Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#' @export
declustering_method_sensitivity <- function(cohort, cell_sizes = c(5, 10, 20, 40, 80) * 1000,
                                            radii = cell_sizes / sqrt(pi),
                                            probs = c(0.5, 0.9, 0.95, 0.99),
                                            boundary = NULL, grid_origins = NULL) {
  cen <- c("detected_val", "left_cen", "left_limit", "right_cen", "right_limit")
  if (!is.data.frame(cohort) || !all(cen %in% names(cohort)))
    stop("cohort needs the censoring columns: ", paste(cen, collapse = ", "), call. = FALSE)
  if (!is.numeric(cell_sizes) || !length(cell_sizes) || any(!is.finite(cell_sizes)) || any(cell_sizes <= 0))
    stop("cell_sizes must be positive finite numbers", call. = FALSE)
  if (!is.numeric(radii) || length(radii) != length(cell_sizes) || any(!is.finite(radii)) || any(radii <= 0))
    stop("radii must be positive finite numbers, one per cell size", call. = FALSE)
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) || any(probs < 0 | probs > 1))
    stop("probs must be probabilities", call. = FALSE)
  if (!requireNamespace("sf", quietly = TRUE))
    stop("declustering_method_sensitivity() needs the sf package", call. = FALSE)
  ord <- order(cell_sizes); cell_sizes <- cell_sizes[ord]; radii <- radii[ord]
  # A boundary defines the study population for every method, not only the
  # tiles: records outside it are dropped before any weighting, so the grid,
  # tile and unweighted results describe the same records.
  outside <- character(0)
  if (!is.null(boundary)) {
    if (!inherits(boundary, c("sf", "sfc")))
      stop("boundary must be an sf or sfc polygon object", call. = FALSE)
    if (!all(c("record_id", "x_m", "y_m") %in% names(cohort)) ||
        !is.numeric(cohort$x_m) || !is.numeric(cohort$y_m) || any(!is.finite(c(cohort$x_m, cohort$y_m))))
      stop("cohort needs record_id and finite x_m and y_m", call. = FALSE)
    b <- sf::st_union(sf::st_make_valid(sf::st_geometry(boundary)))
    # x_m and y_m carry no CRS of their own; they are read in the boundary's
    # CRS, so a geographic (longitude/latitude) boundary cannot be right.
    if (isTRUE(sf::st_is_longlat(b)))
      stop("boundary is in a geographic (longitude/latitude) CRS; transform it to the projected CRS ",
           "of x_m and y_m first (sf::st_transform())", call. = FALSE)
    pts <- sf::st_as_sf(data.frame(x = cohort$x_m, y = cohort$y_m), coords = c("x", "y"), crs = sf::st_crs(b))
    inside <- lengths(sf::st_intersects(pts, b)) > 0
    if (!any(inside)) stop("No record lies inside the boundary; check that boundary is in the CRS of x_m and y_m",
                           call. = FALSE)
    if (!all(inside)) {
      outside <- as.character(cohort$record_id[!inside])
      warning(length(outside), " record(s) outside the boundary are left out of every method",
              call. = FALSE)
      cohort <- cohort[inside, , drop = FALSE]
    }
  }
  ids <- as.character(cohort$record_id)
  W <- data.frame(record_id = ids, medium = as.character(cohort$medium), stringsAsFactors = FALSE)
  for (i in seq_along(cell_sizes)) {
    g <- spatial_cell_weights(cohort, cell_sizes[i], grid_origins)$weights   # validates the cohort
    W[[sprintf("grid_%g", cell_sizes[i] / 1000)]] <- g$weight[match(ids, g$record_id)]
    v <- voronoi_weights(cohort, radii[i], boundary = boundary)$weights
    W[[sprintf("tiles_%g", cell_sizes[i] / 1000)]] <- v$weight[match(ids, v$record_id)]
  }
  pn <- paste0("P", formatC(100 * probs, format = "fg"))
  runs <- data.frame(method = c("none", rep(c("grid", "tiles"), length(cell_sizes))),
                     cell_size_km = c(NA, rep(cell_sizes / 1000, each = 2)),
                     radius_km = c(NA, rep(radii / 1000, each = 2)), stringsAsFactors = FALSE)
  runs$radius_km[runs$method == "grid"] <- NA
  runs$col <- ifelse(runs$method == "none", NA, sprintf("%s_%g", runs$method, runs$cell_size_km))
  res <- list()
  for (m in sort(unique(W$medium), method = "radix")) {
    rows <- which(W$medium == m)
    d <- cohort[rows, cen, drop = FALSE]
    exact <- !d$left_cen & !d$right_cen & is.finite(d$detected_val)
    for (r in seq_len(nrow(runs))) {
      w <- if (is.na(runs$col[r])) rep(1 / length(rows), length(rows)) else W[[runs$col[r]]][rows]
      w <- w / sum(w); d$.w <- w
      fit <- if (is.na(runs$col[r])) fit_cen_lognorm(d) else fit_cen_lognorm(d, weight_col = ".w")
      q <- if (is.na(runs$col[r])) censored_quantile_bounds(d, probs) else censored_quantile_bounds(d, probs, ".w")
      qq <- stats::setNames(c(q$quantiles$lower, q$quantiles$upper),
                            c(paste0(pn, "_lower"), paste0(pn, "_upper")))
      res[[length(res) + 1L]] <- data.frame(medium = m, runs[r, c("method", "cell_size_km", "radius_km")],
        records = length(rows), effective_n = 1 / sum(w^2), max_weight_over_mean = max(w) * length(w),
        weighted_exact_fraction = sum(w[exact]), geomean = fit$geomean, t(qq), check.names = FALSE)
    }
  }
  results <- do.call(rbind, res); rownames(results) <- NULL
  stats_cols <- c("geomean", paste0(pn, "_upper"))
  matched <- do.call(rbind, lapply(unique(results$medium), function(m) {
    do.call(rbind, lapply(cell_sizes / 1000, function(cs) {
      g <- results[results$medium == m & results$method == "grid" & results$cell_size_km == cs, ]
      t <- results[results$medium == m & results$method == "tiles" & results$cell_size_km == cs, ]
      rows <- W$medium == m
      out <- data.frame(medium = m, cell_size_km = cs, radius_km = t$radius_km,
        weight_spearman = stats::cor(W[[sprintf("grid_%g", cs)]][rows], W[[sprintf("tiles_%g", cs)]][rows],
                                     method = "spearman"))
      for (s in stats_cols) out[[paste0(sub("_upper$", "", s), "_tiles_over_grid")]] <- t[[s]] / g[[s]]
      out
    }))
  }))
  spread <- do.call(rbind, lapply(unique(results$medium), function(m) {
    r <- results[results$medium == m & results$method != "none", ]
    u <- results[results$medium == m & results$method == "none", ]
    do.call(rbind, lapply(stats_cols, function(s) data.frame(medium = m, statistic = sub("_upper$", "", s),
      unweighted = u[[s]], lowest = min(r[[s]]), highest = max(r[[s]]), highest_over_lowest = max(r[[s]]) / min(r[[s]]))))
  }))
  structure(list(results = results, matched = matched, spread = spread, weights = W,
                 cell_sizes = cell_sizes, radii = radii, probs = probs,
                 outside_boundary = outside),
            class = "geocensor_declustering_methods")
}

#' @export
print.geocensor_declustering_methods <- function(x, ...) {
  cat("Declustering sensitivity: square grid vs Dirichlet tiles\n")
  cat("Cell sizes (km):", paste(format(x$cell_sizes / 1000), collapse = ", "),
      "  tile radius caps (km):", paste(format(round(x$radii / 1000, 1)), collapse = ", "), "\n\n")
  cat("Range over all weightings (upper bounds for percentiles):\n")
  s <- x$spread; s[3:6] <- lapply(s[3:6], signif, 3)
  print(s, row.names = FALSE)
  cat("\nTiles / grid at matched scale:\n")
  m <- x$matched; m[-1] <- lapply(m[-1], function(v) round(v, 2))
  print(m, row.names = FALSE)
  invisible(x)
}

#' Plot a declustering method comparison
#'
#' @param x A [declustering_method_sensitivity()] result.
#' @param statistics Statistics to plot: `"geomean"` and/or percentile names
#'   such as `"P95"`. Default: the geometric mean and every percentile.
#' @param ... Unused.
#' @return A ggplot: each statistic against scale, one line per method, faceted
#'   by statistic and medium, with the unweighted value as a dashed line.
#'   Percentiles show their censored bounds as a band.
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   # Synthetic clustered locations in projected metres, with numerical values.
#'   set.seed(7)
#'   cohort <- data.frame(record_id = seq_len(24), medium = "soil",
#'     x_m = c(stats::runif(16, 0, 10000), stats::runif(8, 20000, 100000)),
#'     y_m = c(stats::runif(16, 0, 10000), stats::runif(8, 20000, 100000)),
#'     detected_val = exp(seq(log(0.05), log(0.4), length.out = 24)),
#'     left_cen = FALSE, left_limit = NA_real_,
#'     right_cen = FALSE, right_limit = NA_real_)
#'   comparison <- declustering_method_sensitivity(cohort,
#'     cell_sizes = c(10000, 20000), probs = 0.5)
#'   plot(comparison, statistics = "geomean")
#' }
#' @export
plot.geocensor_declustering_methods <- function(x, statistics = NULL, ...) {
  pn <- paste0("P", formatC(100 * x$probs, format = "fg"))
  if (is.null(statistics)) statistics <- c("geomean", pn)
  bad <- setdiff(statistics, c("geomean", pn))
  if (length(bad)) stop("Unknown statistics: ", paste(bad, collapse = ", "), call. = FALSE)
  r <- x$results
  long <- do.call(rbind, lapply(statistics, function(s) {
    lo <- if (s == "geomean") r$geomean else r[[paste0(s, "_lower")]]
    hi <- if (s == "geomean") r$geomean else r[[paste0(s, "_upper")]]
    data.frame(medium = r$medium, method = r$method, scale = r$cell_size_km, statistic = s,
               lower = lo, upper = hi, value = hi)
  }))
  long$statistic <- factor(long$statistic, statistics)
  base <- long[long$method == "none", ]; w <- long[long$method != "none", ]
  w$method <- factor(w$method, c("grid", "tiles"), c("Square grid", "Dirichlet tiles"))
  ggplot2::ggplot(w, ggplot2::aes(.data$scale, .data$value, colour = .data$method, fill = .data$method)) +
    ggplot2::geom_hline(data = base, ggplot2::aes(yintercept = .data$value), linetype = 2, colour = "grey40") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.2, colour = NA) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::scale_x_log10(breaks = x$cell_sizes / 1000) +
    ggplot2::scale_colour_manual(values = c("#1b6ca8", "#d1495b"), name = NULL) +
    ggplot2::scale_fill_manual(values = c("#1b6ca8", "#d1495b"), name = NULL) +
    ggplot2::facet_grid(statistic ~ medium, scales = "free_y") +
    ggplot2::labs(x = "Cell size (km); tiles at equal-area radius", y = "Concentration") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
}

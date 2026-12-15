#' Map the results of a compositional PCA
#'
#' Draws where samples sit on one principal component, or how unusual each
#' sample is, using the output of [pca_coda()]. Samples can be drawn as points
#' or summarised in square cells (the same grid as [declustered_cell_map()]),
#' and several fits (for example soil and sediment) can be shown side by side.
#'
#' @param fit A `geocensor_pca_coda` object from [pca_coda()], or a named list
#'   of them; each list element becomes one panel.
#' @param coords A data frame with `x_m` and `y_m` (projected metres) for the
#'   samples in `fit`, or a list of such data frames in the same order as a
#'   list `fit`. If `coords` has a `record_id` column and the matrix given to
#'   [pca_coda()] had row names, samples are matched by those. Both sets of IDs
#'   must be non-missing, non-empty and unique. Extra coordinate rows are
#'   ignored. Otherwise rows must be in the same order as that matrix.
#'   Coordinates used in the map must be finite numeric values; samples with
#'   missing locations must be handled before calling this function.
#' @param value What to map: `"score"` (the sample's score on `component`),
#'   `"distance"` (robust or classical distance from the centre),
#'   `"outlier"` (whether the distance is beyond the fit's cutoff) or
#'   `"residual"` (how far each `element` is from what the first
#'   `n_components` components predict; see Details).
#' @param component Component number for `value = "score"`. Default 1.
#' @param element For `value = "residual"`: one or more element names from
#'   the fit. Each element gets its own panel (per fit).
#' @param n_components For `value = "residual"`: the number of leading
#'   components, K, treated as the regional signal. Default 3. Fix it before
#'   looking at the map, and avoid keeping a component on which the element is
#'   among the top loadings, since that component is the element-specific
#'   signal the residual is meant to show.
#' @param ratio_threshold For `value = "residual"`: samples at least this many
#'   times their prediction (or at most its reciprocal) are counted in the
#'   caption and flagged in `data`. Default 4.
#' @param cell_size `NULL` (default) to draw each sample as a point. A width
#'   in metres, such as 20000, to draw the median value of the samples in each
#'   cell instead (for `"outlier"`, the share of flagged samples).
#' @param min_records With `cell_size`, cells with fewer samples than this are
#'   drawn in grey. Default 3.
#' @param limits Optional colour-scale limits. For scores the default is
#'   symmetric about zero at the 98th percentile of absolute scores; for
#'   distances it runs from the 2nd to the 98th percentile. Values beyond the
#'   limits are drawn in the end colour.
#' @param n_labels Maximum number of elements named at each end of the
#'   component in the caption (largest positive and negative clr loadings,
#'   selected separately). Default 4.
#' @param borders Logical; overlay US state borders (needs `sf` and `maps`).
#' @param crs Coordinate reference system of `x_m`/`y_m`, used for the
#'   borders and state labels. Defaults to an Albers equal-area projection
#'   for the contiguous United States.
#' @param panel_spacing Space between panels, in centimetres. Default 2.
#' @param frame Logical; draw a box around each map extent. Default `TRUE`.
#' @param state_labels Logical; add two-letter US state codes. Defaults to
#'   the value of `borders` and also needs `sf` and `maps`. Labels are placed
#'   inside visible state polygons, clear of the map frame. Very thin state
#'   fragments at the edge may not be labelled.
#'
#' @return A list with `data` (one row per sample, or per cell, with `panel`
#'   and the mapped `value`) and `plot` (a ggplot object). For residuals,
#'   `value` is the ratio observed / predicted (cell medians with
#'   `cell_size`); point data also carry `element`, `log_residual` and
#'   `record_id` (when the fit has row names), and cell data carry
#'   `n_high` and `n_low`, the samples beyond `ratio_threshold` either way.
#'
#' @details Scores use a diverging scale centred on zero, so the two colours
#'   are the two ends of the component; the subtitle names the elements that
#'   load most strongly on each end. A score describes a sample's relative
#'   composition (its log-ratios), not the concentration of any one element.
#'   Distances are drawn on a log scale. As explained in [pca_coda()], in
#'   regional data that mix geological domains a large share of samples can
#'   exceed the outlier cutoff, so the distance map is best read as a ranking
#'   of how unusual samples are.
#'
#'   **Residuals.** On the clr scale each element's value splits exactly into
#'   the centre, the part carried by components 1 to K, and the rest:
#'   `clr(x)[j] - center[j] = sum_k score[k] * loading[j, k]`. The residual is
#'   the sum over components after K, so `exp(residual)` is the factor by which
#'   the element exceeds (above 1) or falls short of (below 1) what the
#'   regional, multi-element structure predicts for that sample. A high residual
#'   with low absolute concentration is still a relative anomaly, so read the
#'   map with the concentrations. A residual points to local mineralisation,
#'   contamination, or an analytical or sampling artefact; it cannot say which.
#'   Residuals are on a log scale centred on 1, with default limits symmetric
#'   at the 98th percentile of absolute log residuals. The ratio is relative to
#'   the sample's own composition (clr scale), not an independent prediction of
#'   absolute concentration: the element itself contributes to the scores.
#'
#'   With `cell_size`, a cell's residual is the median of its log residuals,
#'   back-transformed (`exp(median(log_residual))`). With an even number of
#'   records this is the geometric mean of the two middle ratios, which can
#'   differ from `median()` of the ratios (for 1.5 and 5: 2.74 versus 3.25);
#'   it keeps a doubling and a halving symmetric, as on the colour scale.
#'
#'   `element`, `n_components` and `ratio_threshold` come after the arguments
#'   of earlier versions, so calls that pass those arguments by position keep
#'   their meaning.
#'
#'   Points are drawn with the largest absolute values on top, so isolated
#'   extremes stay visible. Cell maps use unweighted medians of the samples in
#'   each cell; like any cell summary they are only as representative as the
#'   samples that fall there.
#'   The compositional PCA and distance methods, with their references, are
#'   documented in [pca_coda()]. Mapping cell medians does not turn that
#'   unweighted PCA fit into a spatially weighted fit.
#' @seealso [pca_coda()], [declustered_cell_map()]
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 400
#' xy <- data.frame(x_m = runif(n, 0, 5e5), y_m = runif(n, 0, 5e5))
#' east <- xy$x_m / 5e5
#' x <- cbind(Ag = exp(rnorm(n) + 2 * east), Cd = exp(rnorm(n) + 2 * east),
#'            Fe = exp(rnorm(n)), Ti = exp(rnorm(n)), K = exp(rnorm(n)))
#' method <- "classical"
#' if (requireNamespace("robustbase", quietly = TRUE)) {
#'   method <- "robust"
#' } else {
#'   message("Using classical PCA; install robustbase to also try the robust fit.")
#' }
#' fit <- pca_coda(x, method = method)
#' pca_coda_map(fit, xy)$plot
#' pca_coda_map(fit, xy, value = "distance", cell_size = 50000)$plot
#' pca_coda_map(fit, xy, value = "residual", element = c("Ag", "Cd"),
#'              n_components = 1, cell_size = 50000)$plot
#' }
#' @export
pca_coda_map <- function(fit, coords, value = c("score", "distance", "outlier", "residual"),
                         component = 1L, cell_size = NULL, min_records = 3L,
                         limits = NULL, n_labels = 4L, borders = FALSE,
                         crs = paste0("+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 ",
                                      "+lat_2=45.5 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"),
                         panel_spacing = 2, frame = TRUE, state_labels = borders,
                         element = NULL, n_components = 3L, ratio_threshold = 4) {
  value <- match.arg(value)
  if (!is.numeric(panel_spacing) || length(panel_spacing) != 1L ||
      !is.finite(panel_spacing) || panel_spacing < 0)
    stop("panel_spacing must be a non-negative number of centimetres", call. = FALSE)
  for (name in c("borders", "frame", "state_labels")) {
    setting <- get(name)
    if (!is.logical(setting) || length(setting) != 1L || is.na(setting))
      stop(paste(name, "must be TRUE or FALSE"), call. = FALSE)
  }
  single <- inherits(fit, "geocensor_pca_coda")
  fits <- if (single) list(fit) else fit
  if (!is.list(fits) || !length(fits) ||
      !all(vapply(fits, inherits, logical(1), "geocensor_pca_coda")))
    stop("fit must be a pca_coda() result or a list of them", call. = FALSE)
  if (single) {
    names(fits) <- paste("PCA,", fit$method)
  } else if (is.null(names(fits)) || anyNA(names(fits)) ||
             any(!nzchar(trimws(names(fits)))) || anyDuplicated(names(fits))) {
    stop("A list of fits needs unique, non-empty names (used as panel titles)", call. = FALSE)
  }
  coord_list <- if (is.data.frame(coords)) list(coords) else coords
  if (!is.list(coord_list) || length(coord_list) != length(fits) ||
      !all(vapply(coord_list, is.data.frame, logical(1))))
    stop("coords must be a data frame, or a list of data frames matching fit", call. = FALSE)
  if (value == "score") {
    d <- vapply(fits, function(f) ncol(f$scores), integer(1))
    if (!is.numeric(component) || length(component) != 1L || is.na(component) ||
        component != round(component) || component < 1 || component > min(d))
      stop(sprintf("component must be a whole number from 1 to %d", min(d)), call. = FALSE)
    component <- as.integer(component)
  }
  if (value == "residual") {
    if (!is.character(element) || !length(element) || anyNA(element) || anyDuplicated(element))
      stop("value = \"residual\" needs element: one or more distinct element names", call. = FALSE)
    for (f in fits) {
      bad <- setdiff(element, rownames(f$loadings))
      if (length(bad)) stop("Elements not in the fit: ", paste(bad, collapse = ", "), call. = FALSE)
    }
    d <- vapply(fits, function(f) ncol(f$scores), integer(1))
    if (!is.numeric(n_components) || length(n_components) != 1L || is.na(n_components) ||
        n_components != round(n_components) || n_components < 0 || n_components >= min(d))
      stop(sprintf("n_components must be a whole number from 0 to %d", min(d) - 1L), call. = FALSE)
    n_components <- as.integer(n_components)
    if (!is.numeric(ratio_threshold) || length(ratio_threshold) != 1L ||
        !is.finite(ratio_threshold) || ratio_threshold <= 1)
      stop("ratio_threshold must be a number greater than 1", call. = FALSE)
  }
  if (!is.null(cell_size) && (!is.numeric(cell_size) || length(cell_size) != 1L ||
                              !is.finite(cell_size) || cell_size <= 0))
    stop("cell_size must be NULL or a positive number of metres", call. = FALSE)
  if (!is.numeric(n_labels) || length(n_labels) != 1L || !is.finite(n_labels) ||
      n_labels < 0 || n_labels != round(n_labels) || n_labels > .Machine$integer.max)
    stop("n_labels must be a non-negative whole number", call. = FALSE)
  min_records <- .sr_integer(min_records, "min_records", minimum = 0L)

  rows <- list(); notes <- character()
  for (k in seq_along(fits)) {
    f <- fits[[k]]; xy <- coord_list[[k]]; panel <- names(fits)[k]
    if (!all(c("x_m", "y_m") %in% names(xy)))
      stop(sprintf("coords for \"%s\" need x_m and y_m columns", panel), call. = FALSE)
    ids <- rownames(f$scores)
    if ("record_id" %in% names(xy) && !is.null(ids)) {
      coord_ids <- as.character(xy$record_id)
      if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
        stop(sprintf("%s: fit row names must be non-missing, non-empty and unique", panel),
             call. = FALSE)
      if (length(coord_ids) != nrow(xy) || anyNA(coord_ids) ||
          any(!nzchar(trimws(coord_ids))) || anyDuplicated(coord_ids))
        stop(sprintf("%s: coords record_id must be non-missing, non-empty and unique", panel),
             call. = FALSE)
      i <- match(ids, coord_ids)
      if (anyNA(i)) stop(sprintf("%s: %d samples have no matching record_id in coords",
                                 panel, sum(is.na(i))), call. = FALSE)
      xy <- xy[i, , drop = FALSE]
    } else if (nrow(xy) != f$n) {
      stop(sprintf("%s: coords has %d rows but the fit has %d samples", panel, nrow(xy), f$n),
           call. = FALSE)
    }
    if (!is.numeric(xy$x_m) || !is.numeric(xy$y_m) ||
        !is.null(dim(xy$x_m)) || !is.null(dim(xy$y_m)) ||
        any(!is.finite(xy$x_m) | !is.finite(xy$y_m)))
      stop(sprintf("%s: coordinates must be finite numeric projected metres", panel), call. = FALSE)
    if (value == "residual") {
      K <- n_components; rest <- setdiff(seq_len(ncol(f$scores)), seq_len(K))
      for (el in element) {
        lab <- if (length(fits) == 1L) el else paste0(panel, ": ", el)
        r <- drop(f$scores[, rest, drop = FALSE] %*% f$loadings[el, rest])
        share <- if (K) sum(f$eigenvalues[seq_len(K)] * f$loadings[el, seq_len(K)]^2) /
          sum(f$eigenvalues * f$loadings[el, ]^2) else 0
        rows[[length(rows) + 1L]] <- data.frame(panel = lab, element = el,
          record_id = if (is.null(ids)) NA_character_ else ids, x_m = xy$x_m, y_m = xy$y_m,
          log_residual = unname(r), value = unname(exp(r)), stringsAsFactors = FALSE)
        notes[lab] <- sprintf("%s: PC1-PC%d hold %.0f%% of %s's log-ratio variance; %d of %d samples >= %gx their prediction, %d <= 1/%g",
                              lab, K, 100 * share, el, sum(r >= log(ratio_threshold)), length(r),
                              ratio_threshold, sum(r <= -log(ratio_threshold)), ratio_threshold)
      }
      next
    }
    v <- switch(value, score = unname(f$scores[, component]),
                distance = unname(f$distance), outlier = unname(f$outlier))
    rows[[length(rows) + 1L]] <- data.frame(panel = panel, x_m = xy$x_m, y_m = xy$y_m, value = v,
                                            stringsAsFactors = FALSE)
    notes[k] <- if (value == "score") {
      L <- f$loadings[, component]
      positive <- sort(L[L > 0], decreasing = TRUE)
      negative <- sort(L[L < 0])
      ends <- if (n_labels > 0) sprintf("; high: %s; low: %s",
                                 paste(names(utils::head(positive, n_labels)), collapse = ", "),
                                 paste(names(utils::head(negative, n_labels)), collapse = ", ")) else ""
      sprintf("%s PC%d (%.0f%%)%s", panel, component, 100 * f$explained[component], ends)
    } else {
      sprintf("%s: %d samples, %.0f%% beyond cutoff %.2f", panel, f$n,
              100 * mean(f$outlier), f$cutoff)
    }
  }
  pts <- do.call(rbind, rows)
  panels <- unique(pts$panel)
  pts$panel <- factor(pts$panel, levels = panels)
  if (value == "outlier") pts$value <- as.numeric(pts$value)

  if (is.null(cell_size)) {
    shown <- pts[order(abs(if (value %in% c("distance", "residual")) log(pts$value) else pts$value)), ]
    data <- pts
  } else {
    cx <- floor(pts$x_m / cell_size); cy <- floor(pts$y_m / cell_size)
    key <- interaction(pts$panel, cx, cy, drop = TRUE, lex.order = TRUE)
    agg <- if (value == "outlier") mean else stats::median
    data <- data.frame(
      panel = factor(tapply(as.character(pts$panel), key, `[`, 1L), levels = panels),
      xmin = tapply(cx, key, `[`, 1L) * cell_size,
      ymin = tapply(cy, key, `[`, 1L) * cell_size,
      n_records = as.integer(tapply(pts$value, key, length)),
      value = as.numeric(tapply(pts$value, key, agg)), row.names = NULL)
    data$xmax <- data$xmin + cell_size; data$ymax <- data$ymin + cell_size
    data <- data[, c("panel", "xmin", "xmax", "ymin", "ymax", "n_records", "value")]
    if (value == "residual") {
      # Cell value: the median of the log residuals, back-transformed. With an
      # even number of records this is the geometric mean of the two middle
      # ratios (for 1.5 and 5: sqrt(7.5) = 2.74), not R's median of the
      # ratios (3.25), so a doubling and a halving balance. Counts beyond the
      # threshold are reported beside it.
      data$value <- exp(as.numeric(tapply(pts$log_residual, key, stats::median)))
      data$n_high <- as.integer(tapply(pts$log_residual >= log(ratio_threshold), key, sum))
      data$n_low <- as.integer(tapply(pts$log_residual <= -log(ratio_threshold), key, sum))
    }
    shown <- data
    shown$value[shown$n_records < min_records] <- NA_real_
  }

  if (is.null(limits)) {
    v <- shown$value[is.finite(shown$value)]
    limits <- switch(value,
      score = { a <- if (length(v)) stats::quantile(abs(v), 0.98, names = FALSE) else 1
                c(-a, a) },
      distance = if (length(v)) stats::quantile(v, c(0.02, 0.98), names = FALSE) else c(1, 10),
      outlier = c(0, 1),
      residual = { a <- if (length(v)) stats::quantile(abs(log(v)), 0.98, names = FALSE) else log(4)
                   a <- max(a, log(1.25)); exp(c(-a, a)) })
    if (value == "distance" && !(limits[1] > 0)) limits[1] <- min(v[v > 0])
  }
  legend <- switch(value,
    score = sprintf("PC%d score", component), distance = "Distance",
    residual = "Observed /\npredicted",
    outlier = if (is.null(cell_size)) "Beyond cutoff" else "Share beyond\ncutoff")
  if (!is.null(cell_size)) legend <- paste0(legend, if (value == "outlier") "" else "\n(cell median)")

  if (is.null(cell_size) && value == "outlier")
    shown$flag <- factor(ifelse(shown$value == 1, "yes", "no"), levels = c("no", "yes"))
  p <- ggplot2::ggplot(shown)
  if (is.null(cell_size) && value == "outlier") {
    p <- p + ggplot2::geom_point(ggplot2::aes(.data$x_m, .data$y_m, colour = .data$flag),
                                 size = 0.4, stroke = 0)
  } else if (is.null(cell_size)) {
    p <- p + ggplot2::geom_point(ggplot2::aes(.data$x_m, .data$y_m, colour = .data$value),
                                 size = 0.4, stroke = 0)
  } else {
    p <- p + ggplot2::geom_rect(ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                             ymin = .data$ymin, ymax = .data$ymax,
                                             fill = .data$value), colour = NA)
  }
  aes_name <- if (is.null(cell_size)) "colour" else "fill"
  scale <- switch(value,
    score = ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b",
                                            midpoint = 0, limits = limits, oob = .squish,
                                            na.value = "grey70", name = legend, aesthetics = aes_name),
    residual = ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b",
                                               midpoint = 0, trans = "log10", limits = limits,
                                               breaks = .pca_coda_ratio_breaks(limits),
                                               labels = function(b) format(signif(b, 2), drop0trailing = TRUE),
                                               oob = .squish, na.value = "grey70", name = legend,
                                               aesthetics = aes_name),
    distance = ggplot2::scale_colour_viridis_c(option = "magma", direction = -1, trans = "log10",
                                               limits = limits, oob = .squish,
                                               na.value = "grey70", name = legend, aesthetics = aes_name),
    outlier = if (is.null(cell_size))
      ggplot2::scale_colour_manual(values = c(no = "grey75", yes = "#b2182b"), drop = FALSE,
                                   name = legend,
                                   guide = ggplot2::guide_legend(override.aes = list(size = 3))) else
      ggplot2::scale_colour_viridis_c(option = "magma", direction = -1, limits = c(0, 1),
                                      na.value = "grey70", name = legend, aesthetics = aes_name))
  title <- switch(value,
    score = sprintf("Compositional PCA: PC%d scores", component),
    distance = "Compositional PCA: how unusual each sample's composition is",
    outlier = "Compositional PCA: samples beyond the outlier cutoff",
    residual = sprintf("Compositional PCA: what PC1-PC%d do not explain", n_components))
  caption <- paste(c(unname(notes), if (!is.null(cell_size))
    sprintf("%s km cells; grey: fewer than %d samples.", format(cell_size / 1000), min_records)),
    collapse = "\n")
  p <- p + scale + ggplot2::facet_wrap(~ panel) +
    ggplot2::labs(x = "Easting (m)", y = "Northing (m)", title = title, caption = caption) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.spacing.x = grid::unit(panel_spacing, "cm"),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.border = if (frame)
                     ggplot2::element_rect(fill = NA, colour = "grey30", linewidth = 0.4) else
                     ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"),
                   plot.caption = ggplot2::element_text(hjust = 0))
  bb <- if (is.null(cell_size)) c(range(pts$x_m), range(pts$y_m)) else
    c(min(data$xmin), max(data$xmax), min(data$ymin), max(data$ymax))
  if (borders || state_labels) {
    if (!requireNamespace("sf", quietly = TRUE) || !requireNamespace("maps", quietly = TRUE))
      stop("State borders or labels need the sf and maps packages", call. = FALSE)
    states <- sf::st_transform(sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)), crs)
    pad <- 0.02 * max(bb[2] - bb[1], bb[4] - bb[3])
    xlim <- c(bb[1] - pad, bb[2] + pad)
    ylim <- c(bb[3] - pad, bb[4] + pad)
    if (borders)
      p <- p + ggplot2::geom_sf(data = states, fill = NA, colour = "grey35",
                                linewidth = 0.3, inherit.aes = FALSE)
    if (state_labels) {
      labels <- .pca_coda_state_labels(states, xlim, ylim)
      if (nrow(labels))
        p <- p + ggplot2::geom_sf_label(data = labels,
          ggplot2::aes(label = .data$state_code), inherit.aes = FALSE,
          show.legend = FALSE, size = 3, fontface = "bold", colour = "grey20",
          fill = "white", alpha = 0.9, label.padding = grid::unit(0.08, "lines"))
    }
    p <- p + ggplot2::coord_sf(crs = crs, xlim = xlim,
                        ylim = ylim, expand = FALSE) +
      ggplot2::labs(x = NULL, y = NULL)
  } else {
    p <- p + ggplot2::coord_equal()
  }
  list(data = data, plot = p)
}

# Clip label geometry to an inset of the common map window. This keeps a
# partial state's code inside that state and clear of the outer frame.
.pca_coda_state_labels <- function(states, xlim, ylim) {
  states <- sf::st_make_valid(states)
  codes <- c(stats::setNames(datasets::state.abb, tolower(datasets::state.name)),
             "district of columbia" = "DC")
  states$state_code <- unname(codes[as.character(states$ID)])
  states <- states[!is.na(states$state_code), "state_code", drop = FALSE]
  sf::st_agr(states) <- "constant"
  inset <- sf::st_as_sfc(sf::st_bbox(c(
    xmin = xlim[1] + 0.03 * diff(xlim), xmax = xlim[2] - 0.03 * diff(xlim),
    ymin = ylim[1] + 0.03 * diff(ylim), ymax = ylim[2] - 0.03 * diff(ylim)),
    crs = sf::st_crs(states)))
  visible <- sf::st_intersection(states, inset)
  visible <- visible[!sf::st_is_empty(visible) &
    as.character(sf::st_geometry_type(visible)) %in% c("POLYGON", "MULTIPOLYGON"), ]
  sf::st_sf(state_code = visible$state_code,
    geometry = sf::st_point_on_surface(sf::st_geometry(visible)))
}

# Clamp values to the colour-scale limits (keeps NA as NA).
.squish <- function(x, range = c(0, 1), only.finite = TRUE) {
  ok <- is.finite(x)
  x[ok] <- pmin(pmax(x[ok], range[1]), range[2])
  x
}

# Ratio breaks for a log-symmetric residual scale (e.g. 1/4, 1/2, 1, 2, 4).
.pca_coda_ratio_breaks <- function(limits) {
  b <- c(1 / 16, 1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8, 16)
  b <- b[b >= limits[1] * 0.999 & b <= limits[2] * 1.001]
  if (length(b) < 3) b <- sort(unique(c(limits[1], 1, limits[2])))
  b
}

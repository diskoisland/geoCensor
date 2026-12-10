#' Map the occupied declustering cells for one grid origin
#'
#' Draws the square cells that hold records for one grid origin, filled by
#' how many records fall in each cell, by the total declustering weight the
#' cell carries, or by the fraction of its records that are exact (uncensored)
#' values. The cells are the ones that `spatial_cell_weights()` uses, so the
#' map shows the sampling pattern behind the weights rather than a new
#' analysis. Weights are averaged over all grid origins; the drawn cells belong
#' to the single origin chosen by `origin`.
#'
#' @param cohort Data frame with a unique, non-missing, non-empty `record_id`,
#'   an explicit `medium`, and finite numeric `x_m`, `y_m` (projected metres).
#'   Records with missing locations must be handled before calling this function.
#'   `target_status` is needed for `fill = "exact_fraction"` and concentration
#'   fills. `"exact"` values enter concentration summaries; `"left"` and
#'   `"right"` are censored. Other or missing statuses are counted in `n_other`.
#' @param cell_size Cell width in metres. Default 20000.
#' @param origin Row of the origin table to draw. Default 1 (offset 0, 0).
#' @param grid_origins Optional origin table, as for `spatial_cell_weights()`.
#' @param fill One of `"n_records"`, `"weight"`, `"exact_fraction"`,
#'   `"geomean"` or `"median"`. The last two summarise the exact values in
#'   `value_col` per cell, weighted by the record weights. Left- or right-censored
#'   records are counted in `n_censored` but not substituted.
#' @param value_col Column holding the concentration (default `"target"`,
#'   canonical mg/kg in the manuscript cohort). Used only for the
#'   concentration fills.
#' @param value_label Legend label for the concentration fills, e.g.
#'   `"Ag (mg/kg)"`. Defaults to `value_col`.
#' @param min_records Cells with fewer exact records than this are drawn in
#'   grey for the concentration fills, so a single sample does not colour a
#'   400 km^2 cell. Default 3. Ignored for the other fills.
#' @param weights Optional data frame with unique, non-missing, non-empty
#'   `record_id` and finite nonnegative numeric `weight`. Every selected cohort
#'   record needs a matching weight; extra weight rows are ignored. Supplied
#'   weights are used as provided, without renormalising after media selection.
#'   When `NULL`, `spatial_cell_weights()` is run with the same cell size and origins.
#' @param media Optional character vector of media to draw. Default all.
#' @param points Logical; overlay record locations as small points.
#' @param log_fill Logical; use a log10 colour scale for `n_records`, `weight`,
#'   `geomean` and `median`. Default `TRUE`. Ignored for `exact_fraction`.
#' @param combine_media Logical; pool all media into one panel. Records per
#'   cell are summed across media. Cell weight is the sum of record weights
#'   divided by the number of selected media; see Details.
#' @param borders Logical; overlay US state borders from the `maps` package,
#'   projected into `crs`. Needs `sf` and `maps` (Suggests). Default `FALSE`.
#' @param crs Coordinate reference system of `x_m`/`y_m`, as a PROJ string or
#'   EPSG code, used only to project the borders. The default is the WGS84
#'   Albers equal-area definition recorded in the manuscript data dictionary
#'   (central meridian -96, latitude of origin 23, standard parallels 29.5 and
#'   45.5). Pass your own if the cohort is stored in another projection.
#'
#' @return A list with `cells` (one row per occupied cell and medium with
#'   `medium`, `cell_key`, `xmin`, `xmax`, `ymin`, `ymax`, `n_records`,
#'   `weight`, `n_exact`, `n_censored`, `n_other`, `exact_fraction`, `geomean`
#'   and `median`), `origin` (the dx/dy used) and `plot` (a ggplot object
#'   faceted by medium). `n_other` counts records whose status is neither exact
#'   nor left- or right-censored, including missing statuses. The exact fraction
#'   uses all records as its denominator. Status diagnostics are `NA` when
#'   `target_status` is absent.
#'
#' @details Cell colour reflects sampling density and declustering weight, not
#'   concentration, unless a concentration fill is chosen. The concentration
#'   fills show a within-cell summary of the samples that happen to fall there;
#'   declustering corrects between-cell sampling intensity, not within-cell
#'   placement, so a cell's colour is still only as representative as its
#'   samples. Censored and other unavailable values are left out of the summary.
#'   Excluding left-censored values can bias the geometric mean high; excluding
#'   right-censored values can bias it low. With both kinds, the direction is
#'   not determined. Concentration cells also need positive total weight on
#'   their exact values. With the default weights, summed cell weight is close
#'   to uniform by construction; departures show where neighbouring origins
#'   place cell edges differently. The coordinate system is whatever
#'   `x_m`/`y_m` are stored in, and the plot uses equal axis scaling so cells
#'   stay square; the cohort itself is never reprojected. Only the optional
#'   border layer is projected, into `crs`.
#'
#'   With `combine_media = TRUE` a pooled cell's weight is the sum of its
#'   records' weights divided by the number of media present in the selected
#'   cohort. The default weights sum to one within each medium, so the combined
#'   map then sums to one and each medium contributes equally. For supplied
#'   weights that guarantee holds only if they already sum to one within each
#'   selected medium. Otherwise their actual scale is retained, divided by the
#'   number of selected media. This display convention does not change any estimate.
#' @examples
#' cohort <- data.frame(record_id = letters[1:6], medium = "soil",
#'                      x_m = c(0, 1000, 2000, 30000, 31000, 32000), y_m = 0,
#'                      target_status = c("exact", "exact", "left",
#'                                        "exact", "exact", "exact"),
#'                      target = c(1, 2, 0.5, 3, 4, 6))
#' m <- declustered_cell_map(cohort, grid_origins = data.frame(dx = 0, dy = 0))
#' m$plot
#' declustered_cell_map(cohort, fill = "geomean", min_records = 2)$plot
#' @export
declustered_cell_map <- function(cohort, cell_size = 20000, origin = 1L,
                                 grid_origins = NULL,
                                 fill = c("n_records", "weight", "exact_fraction",
                                          "geomean", "median"),
                                 value_col = "target", value_label = value_col,
                                 min_records = 3L,
                                 weights = NULL, media = NULL, points = FALSE,
                                 log_fill = TRUE, combine_media = FALSE,
                                 borders = FALSE,
                                 crs = paste0("+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 ",
                                              "+lat_2=45.5 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")) {
  fill <- match.arg(fill)
  required <- c("record_id", "medium", "x_m", "y_m")
  if (!is.data.frame(cohort) || !nrow(cohort) || !all(required %in% names(cohort)))
    stop("cohort requires record_id/medium/x_m/y_m and at least one record", call. = FALSE)
  conc_fill <- fill %in% c("geomean", "median")
  if ((fill == "exact_fraction" || conc_fill) && !"target_status" %in% names(cohort))
    stop(sprintf("fill = \"%s\" needs a target_status column", fill), call. = FALSE)
  if (conc_fill) {
    if (!value_col %in% names(cohort) || !is.numeric(cohort[[value_col]]))
      stop(sprintf("value_col \"%s\" must be a numeric column of cohort", value_col), call. = FALSE)
    bad <- cohort$target_status == "exact" &
      (!is.finite(cohort[[value_col]]) | cohort[[value_col]] <= 0)
    if (any(bad, na.rm = TRUE))
      stop("Exact records need finite positive values for a concentration fill", call. = FALSE)
  }
  if (!is.null(media)) {
    cohort <- cohort[cohort$medium %in% media, , drop = FALSE]
    if (!nrow(cohort)) stop("No records for the requested media", call. = FALSE)
  }
  ids <- as.character(cohort$record_id)
  medium <- as.character(cohort$medium)
  if (length(ids) != nrow(cohort) || anyNA(ids) ||
      any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("cohort record_id must be non-missing, non-empty and unique", call. = FALSE)
  if (length(medium) != nrow(cohort) || anyNA(medium) || any(!nzchar(trimws(medium))))
    stop("Every cohort record needs an explicit medium", call. = FALSE)
  if (!is.numeric(cohort$x_m) || !is.numeric(cohort$y_m) ||
      !is.null(dim(cohort$x_m)) || !is.null(dim(cohort$y_m)) ||
      any(!is.finite(cohort$x_m)) || any(!is.finite(cohort$y_m)))
    stop("Coordinates must be finite numeric projected metres", call. = FALSE)
  if (!is.numeric(cell_size) || length(cell_size) != 1L ||
      !is.finite(cell_size) || cell_size <= 0)
    stop("cell_size must be one positive number", call. = FALSE)
  min_records <- .sr_integer(min_records, "min_records", minimum = 0L)
  origins <- .sr_origins(grid_origins, cell_size)
  if (!is.numeric(origin) || length(origin) != 1L || is.na(origin) ||
      origin < 1 || origin > nrow(origins) || origin != round(origin))
    stop("origin must index one row of the origin table", call. = FALSE)
  if (is.null(weights)) {
    weights <- spatial_cell_weights(cohort, cell_size = cell_size,
                                    grid_origins = origins)$weights
  }
  if (!is.data.frame(weights) || !all(c("record_id", "weight") %in% names(weights)))
    stop("weights needs record_id and weight columns", call. = FALSE)
  weight_ids <- as.character(weights$record_id)
  if (length(weight_ids) != nrow(weights) || anyNA(weight_ids) ||
      any(!nzchar(trimws(weight_ids))) || anyDuplicated(weight_ids))
    stop("weights record_id must be non-missing, non-empty and unique", call. = FALSE)
  if (!is.numeric(weights$weight) || !is.null(dim(weights$weight)) ||
      length(weights$weight) != nrow(weights) ||
      any(!is.finite(weights$weight)) || any(weights$weight < 0))
    stop("weights must contain one finite nonnegative numeric weight per row", call. = FALSE)
  wi <- match(ids, weight_ids)
  if (anyNA(wi)) stop("Every cohort record needs a weight", call. = FALSE)
  w <- weights$weight[wi]

  dx <- origins$dx[origin]; dy <- origins$dy[origin]
  cx <- floor((cohort$x_m - dx) / cell_size)
  cy <- floor((cohort$y_m - dy) / cell_size)
  if (any(abs(cx) >= 2^52) || any(abs(cy) >= 2^52))
    stop("cell_size is too small for lossless cell indices", call. = FALSE)
  has_status <- "target_status" %in% names(cohort)
  status <- if (has_status) as.character(cohort$target_status) else rep(NA_character_, nrow(cohort))
  exact <- if (has_status) as.integer(status %in% "exact") else NA_integer_
  censored <- if (has_status) as.integer(status %in% c("left", "right")) else NA_integer_
  other <- if (has_status) as.integer(!status %in% c("exact", "left", "right")) else NA_integer_
  value <- if (conc_fill) ifelse(exact == 1L, cohort[[value_col]], NA_real_) else NA_real_
  n_media <- length(unique(as.character(cohort$medium)))
  rec <- data.frame(medium = as.character(cohort$medium),
                    cell_key = paste(sprintf("%.0f", cx), sprintf("%.0f", cy), sep = ":"),
                    cx = cx, cy = cy, weight = w, exact = exact, censored = censored,
                    other = other, value = value,
                    x_m = cohort$x_m, y_m = cohort$y_m,
                    stringsAsFactors = FALSE)
  if (combine_media) {
    rec$medium <- "all media"
    rec$weight <- rec$weight / n_media
  }
  cells <- rec %>%
    dplyr::group_by(.data$medium, .data$cell_key, .data$cx, .data$cy) %>%
    dplyr::summarise(n_records = dplyr::n(),
                     n_exact = sum(.data$exact == 1L),
                     n_censored = sum(.data$censored),
                     n_other = sum(.data$other),
                     exact_fraction = mean(.data$exact),
                     # summaries first: once `weight` is summarised below,
                     # .data$weight would refer to the cell total
                     geomean = .weighted_geomean(.data$value, .data$weight),
                     median = .weighted_median(.data$value, .data$weight),
                     weight = sum(.data$weight),
                     .groups = "drop") %>%
    dplyr::mutate(xmin = .data$cx * cell_size + dx, xmax = .data$xmin + cell_size,
                  ymin = .data$cy * cell_size + dy, ymax = .data$ymin + cell_size) %>%
    dplyr::arrange(.data$medium, .data$cell_key) %>%
    as.data.frame()
  cells <- cells[, c("medium", "cell_key", "xmin", "xmax", "ymin", "ymax",
                     "n_records", "n_exact", "n_censored", "n_other", "weight",
                     "exact_fraction", "geomean", "median")]
  if (conc_fill) {
    shown <- cells
    shown[[fill]][shown$n_exact < min_records] <- NA_real_
  } else shown <- cells

  label <- c(n_records = "Records per cell", weight = "Summed cell weight",
             exact_fraction = "Fraction exact",
             geomean = sprintf("Weighted geometric\nmean %s", value_label),
             median = sprintf("Weighted median\n%s", value_label))[[fill]]
  p <- ggplot2::ggplot(shown) +
    ggplot2::geom_rect(ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                    ymin = .data$ymin, ymax = .data$ymax,
                                    fill = .data[[fill]]),
                       colour = NA) +
    ggplot2::facet_wrap(~ medium) +
    ggplot2::labs(x = "Easting (m)", y = "Northing (m)", fill = label,
                  title = sprintf("Occupied %s km declustering cells, origin %d (dx = %g, dy = %g)",
                                  format(cell_size / 1000), origin, dx, dy)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
  if (!borders) p <- p + ggplot2::coord_equal()
  if (fill == "exact_fraction") {
    p <- p + ggplot2::scale_fill_viridis_c(limits = c(0, 1))
  } else if (conc_fill) {
    p <- p + ggplot2::scale_fill_viridis_c(trans = if (log_fill) "log10" else "identity",
                                           option = "magma", na.value = "grey80") +
      ggplot2::labs(caption = sprintf(
        paste0("Grey: fewer than %d exact records or no positive exact weight. ",
               "Censored and other unavailable records excluded from the summary."),
        min_records)) +
      ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0))
  } else if (log_fill) {
    p <- p + ggplot2::scale_fill_viridis_c(trans = "log10")
  } else {
    p <- p + ggplot2::scale_fill_viridis_c()
  }
  if (borders) {
    if (!requireNamespace("sf", quietly = TRUE) || !requireNamespace("maps", quietly = TRUE))
      stop("borders = TRUE needs the sf and maps packages", call. = FALSE)
    states <- sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE))
    states <- sf::st_transform(states, crs)
    bb <- c(min(cells$xmin), max(cells$xmax), min(cells$ymin), max(cells$ymax))
    pad <- 0.5 * cell_size
    p <- p + ggplot2::geom_sf(data = states, fill = NA, colour = "grey35",
                              linewidth = 0.3, inherit.aes = FALSE) +
      ggplot2::coord_sf(crs = crs, xlim = c(bb[1] - pad, bb[2] + pad),
                        ylim = c(bb[3] - pad, bb[4] + pad), expand = FALSE) +
      ggplot2::labs(x = NULL, y = NULL)
  }
  if (points) {
    p <- p + ggplot2::geom_point(data = rec, ggplot2::aes(.data$x_m, .data$y_m),
                                 size = 0.1, alpha = 0.3, colour = "black")
  }
  list(cells = cells, origin = data.frame(origin = origin, dx = dx, dy = dy),
       combined = combine_media, plot = p)
}

.weighted_geomean <- function(v, w) {
  ok <- is.finite(v) & v > 0 & w > 0
  if (!any(ok)) return(NA_real_)
  exp(sum(w[ok] * log(v[ok])) / sum(w[ok]))
}

.weighted_median <- function(v, w) {
  ok <- is.finite(v) & w > 0
  if (!any(ok)) return(NA_real_)
  v <- v[ok]; w <- w[ok]; o <- order(v); v <- v[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  v[which(cw >= 0.5 - 8 * .Machine$double.eps)[1L]]
}

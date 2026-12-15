#' Voronoi (polygonal) declustering weights, by medium
#'
#' Weights each record by the area of ground closer to it than to any other
#' record of the same medium (its Voronoi tile). Each tile is trimmed to a disk
#' of radius `max_radius` around its record and, optionally, to a study-area
#' `boundary`, so isolated records at the edge of the data don't claim
#' unlimited ground. Each medium is weighted separately, as in
#' [spatial_cell_weights()].
#'
#' @param cohort Data frame with a unique `record_id`, a non-missing `medium`,
#'   and finite projected coordinates `x_m` and `y_m` in metres (an
#'   equal-area projection, so tile areas are true areas).
#' @param max_radius Largest distance, in metres, that a record can represent.
#'   Default 20000, matching the default cell size of [spatial_cell_weights()].
#'   `Inf` trims only to `boundary`.
#' @param boundary Optional study area: an `sf` or `sfc` polygon object in the
#'   same coordinate system as `x_m`/`y_m`. Tiles are trimmed to it, and
#'   records outside it get zero weight (with a warning) and take no part in the
#'   tessellation, so the ground inside the boundary goes to the records inside it.
#' @param tiles If `TRUE`, also return the trimmed tiles as an `sf` object for
#'   mapping.
#' @param n_segments Segments per quarter circle used to draw each disk.
#'
#' @return A list of class `geocensor_voronoi_weights` with:
#'   * `weights`: `record_id`, `medium`, `weight` (summing to one within each
#'     medium, in the original record order), `area_km2` (the trimmed tile of
#'     the record's location), `n_at_location` (records sharing that location)
#'     and `trimmed` (whether the radius or boundary cut the tile).
#'   * `summary`: per medium, the number of records and locations, the share of
#'     tiles trimmed, the Kish effective sample size `1 / sum(w^2)`, and the
#'     largest weight relative to the mean.
#'   * `tiles`: the tiles as `sf` (only when `tiles = TRUE`).
#'   * `max_radius`, `boundary_used`.
#'
#' @details
#' Records at exactly the same coordinates share one tile equally. Nothing is
#' averaged or removed.
#'
#' Without a radius, tiles along the edge of the data stretch to the edge of
#' whatever window bounds the calculation, and a few isolated records can take
#' most of the weight. The disk trim fixes that: the area a record represents
#' is the part of its tile within `max_radius`. Because every point in a tile
#' is nearer to its own record than to any other, trimming each tile to its own
#' disk is the same as trimming the whole tessellation to the union of all
#' disks. With `boundary` the tiles are also clipped to land, a state, or a
#' geological domain.
#'
#' Cell declustering ([spatial_cell_weights()]) and Voronoi declustering answer
#' the same question in different ways. Cell weights are blocky and depend on
#' the cell size; Voronoi weights follow the actual sample spacing and depend
#' on `max_radius`. Compare both, and choose the radius from the sampling
#' spacing and the geology, not from the result it gives.
#'
#' Requires the sf package.
#' @references
#' Isaaks, E. H. and Srivastava, R. M. (1989). An Introduction to Applied
#' Geostatistics. Oxford University Press, chapter 10.
#'
#' Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#' @seealso [spatial_cell_weights()], [cell_declustering_weights()]
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   set.seed(1)
#'   x <- data.frame(record_id = 1:60, medium = "soil",
#'     x_m = c(runif(50, 0, 10000), runif(10, 0, 100000)),
#'     y_m = c(runif(50, 0, 10000), runif(10, 0, 100000)))
#'   v <- voronoi_weights(x, max_radius = 20000)
#'   print(v)
#'   v$summary
#'   # the 10 spread-out records carry most of the weight; the 50 clustered
#'   # in one corner share what their small patch of ground is worth
#'   tapply(v$weights$weight, rep(c("cluster", "spread"), c(50, 10)), sum)
#' } else {
#'   message("Install optional package sf to run the Voronoi weighting example.")
#' }
#' @export
voronoi_weights <- function(cohort, max_radius = 20000, boundary = NULL, tiles = FALSE,
                            n_segments = 16L) {
  if (!requireNamespace("sf", quietly = TRUE))
    stop("voronoi_weights() needs the sf package", call. = FALSE)
  required <- c("record_id", "medium", "x_m", "y_m")
  if (!is.data.frame(cohort) || !nrow(cohort) || !all(required %in% names(cohort)))
    stop("cohort requires record_id/medium/x_m/y_m and at least one record", call. = FALSE)
  ids <- as.character(cohort$record_id); medium <- as.character(cohort$medium)
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("record_id must be nonempty and unique", call. = FALSE)
  if (anyNA(medium) || any(!nzchar(trimws(medium))))
    stop("Every record needs an explicit medium", call. = FALSE)
  if (!is.numeric(cohort$x_m) || !is.numeric(cohort$y_m) ||
      any(!is.finite(cohort$x_m)) || any(!is.finite(cohort$y_m)))
    stop("Coordinates must be finite numeric projected metres", call. = FALSE)
  if (!is.numeric(max_radius) || length(max_radius) != 1L || is.na(max_radius) || max_radius <= 0)
    stop("max_radius must be one positive number (Inf allowed)", call. = FALSE)
  if (is.infinite(max_radius) && is.null(boundary))
    stop("max_radius = Inf needs a boundary, or edge tiles are unbounded", call. = FALSE)
  if (!is.numeric(n_segments) || length(n_segments) != 1L || n_segments < 2)
    stop("n_segments must be a number of at least 2", call. = FALSE)
  if (!is.null(boundary)) {
    if (!inherits(boundary, c("sf", "sfc")))
      stop("boundary must be an sf or sfc polygon object", call. = FALSE)
    boundary <- sf::st_union(sf::st_make_valid(sf::st_geometry(boundary)))
    if (!all(sf::st_geometry_type(boundary) %in% c("POLYGON", "MULTIPOLYGON")))
      stop("boundary must be polygons", call. = FALSE)
    if (isTRUE(sf::st_is_longlat(boundary)))
      stop("boundary is in a geographic (longitude/latitude) CRS; transform it to the projected CRS ",
           "of x_m and y_m first (sf::st_transform())", call. = FALSE)
    crs <- sf::st_crs(boundary)
  } else crs <- sf::NA_crs_
  weight <- area <- numeric(nrow(cohort)); n_loc <- integer(nrow(cohort)); trimmed <- logical(nrow(cohort))
  summaries <- tile_list <- list()
  outside_total <- 0L
  for (m in sort(unique(medium), method = "radix")) {
    group <- which(medium == m)
    key <- paste(cohort$x_m[group], cohort$y_m[group])
    loc <- match(key, unique(key))
    first <- group[!duplicated(loc)]
    ux <- cohort$x_m[first]; uy <- cohort$y_m[first]
    pts <- sf::st_sfc(lapply(seq_along(ux), function(i) sf::st_point(c(ux[i], uy[i]))), crs = crs)
    # Locations outside the boundary get zero weight and must not take part in
    # the tessellation, or the ground inside the boundary nearest to them is lost.
    inside <- if (is.null(boundary)) rep(TRUE, length(ux)) else lengths(sf::st_intersects(pts, boundary)) > 0
    if (!any(inside)) stop("Every tile in medium '", m, "' has zero area", call. = FALSE)
    all_pts <- pts; pts <- pts[inside]; ux_all <- ux; ux <- ux[inside]; uy <- uy[inside]
    pad <- if (is.finite(max_radius)) 2 * max_radius else 0
    bb <- c(xmin = min(ux) - pad, ymin = min(uy) - pad, xmax = max(ux) + pad, ymax = max(uy) + pad)
    if (!is.null(boundary)) {
      b2 <- sf::st_bbox(boundary)
      bb <- c(xmin = min(bb[["xmin"]], b2[["xmin"]]), ymin = min(bb[["ymin"]], b2[["ymin"]]),
              xmax = max(bb[["xmax"]], b2[["xmax"]]), ymax = max(bb[["ymax"]], b2[["ymax"]]))
    }
    span <- max(bb[["xmax"]] - bb[["xmin"]], bb[["ymax"]] - bb[["ymin"]], 1)
    bb <- bb + c(-1, -1, 1, 1) * span
    env <- sf::st_as_sfc(sf::st_bbox(bb, crs = crs))
    if (length(ux) == 1L) {
      cells <- env
      tile_of <- 1L
    } else {
      cells <- sf::st_collection_extract(sf::st_voronoi(sf::st_union(pts), envelope = env), "POLYGON")
      hit <- sf::st_intersects(pts, cells)
      tile_of <- vapply(hit, function(h) if (length(h)) h[1] else NA_integer_, 1L)
      if (anyNA(tile_of)) stop("Could not match every location to a Voronoi tile", call. = FALSE)
    }
    raw <- as.numeric(sf::st_area(cells))[tile_of]
    geo <- vector("list", length(ux)); a <- numeric(length(ux))
    for (i in seq_along(ux)) {
      g <- cells[[tile_of[i]]]
      if (is.finite(max_radius)) g <- sf::st_intersection(g, sf::st_buffer(pts[[i]], max_radius, nQuadSegs = n_segments))
      if (!is.null(boundary) && !sf::st_is_empty(g)) g <- sf::st_intersection(g, boundary[[1]])
      if (inherits(g, "GEOMETRYCOLLECTION") && !sf::st_is_empty(g)) {
        g <- suppressWarnings(sf::st_collection_extract(sf::st_sfc(g), "POLYGON"))
        g <- if (length(g)) sf::st_union(g)[[1]] else sf::st_polygon()
      }
      a[i] <- if (sf::st_is_empty(g)) 0 else as.numeric(sf::st_area(g))
      if (tiles) geo[[i]] <- g
    }
    # Back to every location; those outside the boundary have no tile.
    a_in <- a; a <- numeric(length(ux_all)); a[inside] <- a_in
    raw_in <- raw; raw <- rep(Inf, length(ux_all)); raw[inside] <- raw_in
    geo_in <- geo; geo <- rep(list(sf::st_polygon()), length(ux_all)); geo[inside] <- geo_in
    ux <- ux_all; pts <- all_pts
    if (!is.null(boundary)) outside_total <- outside_total + sum(table(loc)[!inside])
    n_here <- tabulate(loc)
    w <- a[loc] / n_here[loc]
    if (sum(w) <= 0) stop("Every tile in medium '", m, "' has zero area", call. = FALSE)
    w <- w / sum(w)
    weight[group] <- w; area[group] <- a[loc] / 1e6; n_loc[group] <- n_here[loc]
    cut <- a < raw * (1 - 1e-9)
    trimmed[group] <- cut[loc]
    summaries[[m]] <- data.frame(medium = m, records = length(group), locations = length(ux),
      trimmed_percent = 100 * mean(cut), median_area_km2 = stats::median(a) / 1e6,
      effective_n = 1 / sum(w^2), max_weight_over_mean = max(w) * length(w))
    if (tiles) tile_list[[m]] <- sf::st_sf(medium = m, location = seq_along(ux),
      n_at_location = n_here, area_km2 = a / 1e6, geometry = sf::st_sfc(geo, crs = crs))
  }
  if (outside_total > 0)
    warning(outside_total, " record(s) lie outside the boundary and get zero weight", call. = FALSE)
  out <- list(weights = data.frame(record_id = ids, medium = medium, weight = weight, area_km2 = area,
                                   n_at_location = n_loc, trimmed = trimmed),
              summary = do.call(rbind, summaries), max_radius = max_radius,
              boundary_used = !is.null(boundary))
  rownames(out$summary) <- NULL
  if (tiles) out$tiles <- do.call(rbind, tile_list)
  structure(out, class = "geocensor_voronoi_weights")
}

#' @export
print.geocensor_voronoi_weights <- function(x, ...) {
  cat(sprintf("Voronoi declustering weights (max radius %s km%s)\n",
              format(x$max_radius / 1000), if (x$boundary_used) ", clipped to boundary" else ""))
  s <- x$summary
  s$trimmed_percent <- round(s$trimmed_percent, 1); s$median_area_km2 <- signif(s$median_area_km2, 3)
  s$effective_n <- round(s$effective_n); s$max_weight_over_mean <- round(s$max_weight_over_mean, 1)
  print(s, row.names = FALSE)
  invisible(x)
}

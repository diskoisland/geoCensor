#' How widely each state's samples are spread
#'
#' A quick check on whether a state-level estimate rests on samples spread
#' across the state or on many samples bunched in a few places. Counts records
#' with valid coordinates and the latitude/longitude grid cells they occupy.
#'
#' @param df Data frame with state and coordinate columns.
#' @param state_col State column. Default `"state"`.
#' @param lat_col Latitude column. Default `"lat_wgs84"`.
#' @param lon_col Longitude column. Default `"long_wgs84"`.
#' @param grid_deg Grid-cell size in decimal degrees. Default 0.5.
#'
#' @return A tibble with one row per state: records with valid coordinates,
#'   occupied grid cells, average records per occupied cell, latitude and
#'   longitude ranges, and bounding-box area in square degrees.
#' @details
#' This is a screening number, not an area-weighted sampling design. For the
#' same number of records, more occupied cells and fewer records per cell mean
#' a wider spread. `bbox_area_deg2` helps spot very narrow footprints but is not
#' a land area. For projected, origin-averaged cells, use
#' [spatial_cell_weights()] or [declustering_sensitivity()].
#' @examples
#' # Fictional locations illustrate the coverage summary, not state estimates.
#' locations <- data.frame(
#'   state = rep(c("NV", "UT"), each = 3),
#'   lat_wgs84 = c(38, 38.1, 40, 38, 39, NA_real_),
#'   long_wgs84 = c(-117, -117.1, -115, -112, -111, -111)
#' )
#' spatial_coverage_by_state(locations, grid_deg = 0.5)
#' @export
spatial_coverage_by_state <- function(df,
                                      state_col = "state",
                                      lat_col = "lat_wgs84",
                                      lon_col = "long_wgs84",
                                      grid_deg = 0.5) {
  req <- c(state_col, lat_col, lon_col)
  missing <- req[!req %in% names(df)]
  if (length(missing) > 0) {
    stop(
      "spatial_coverage_by_state: Missing columns: ",
      paste(missing, collapse = ", ")
    )
  }

  if (!is.numeric(grid_deg) || length(grid_deg) != 1 ||
      !is.finite(grid_deg) || grid_deg <= 0) {
    stop("spatial_coverage_by_state: grid_deg must be one positive number")
  }

  empty <- tibble::tibble(
    state = character(),
    n_spatial = integer(),
    grid_deg = double(),
    occupied_grid_cells = integer(),
    samples_per_grid_cell = double(),
    lat_min = double(),
    lat_max = double(),
    lon_min = double(),
    lon_max = double(),
    lat_range = double(),
    lon_range = double(),
    bbox_area_deg2 = double()
  )

  coordinate_numeric <- function(x) {
    if (is.numeric(x)) x else suppressWarnings(as.numeric(as.character(x)))
  }
  points <- tibble::tibble(
    state = trimws(as.character(df[[state_col]])),
    # If coordinates arrive as factors, read their labels, not the level numbers.
    lat = coordinate_numeric(df[[lat_col]]),
    lon = coordinate_numeric(df[[lon_col]])
  ) %>%
    dplyr::filter(
      !is.na(.data$state),
      nzchar(.data$state),
      is.finite(.data$lat),
      is.finite(.data$lon),
      .data$lat >= -90,
      .data$lat <= 90,
      .data$lon >= -180,
      .data$lon <= 180
    )

  if (nrow(points) == 0) {
    return(empty)
  }

  points %>%
    dplyr::mutate(
      lat_cell = floor(.data$lat / grid_deg) * grid_deg,
      lon_cell = floor(.data$lon / grid_deg) * grid_deg,
      grid_cell = paste(.data$lat_cell, .data$lon_cell, sep = "_")
    ) %>%
    dplyr::group_by(.data$state) %>%
    dplyr::summarise(
      n_spatial = dplyr::n(),
      occupied_grid_cells = dplyr::n_distinct(.data$grid_cell),
      samples_per_grid_cell = .data$n_spatial / .data$occupied_grid_cells,
      lat_min = min(.data$lat),
      lat_max = max(.data$lat),
      lon_min = min(.data$lon),
      lon_max = max(.data$lon),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      grid_deg = grid_deg,
      .after = "n_spatial"
    ) %>%
    dplyr::mutate(
      lat_range = .data$lat_max - .data$lat_min,
      lon_range = .data$lon_max - .data$lon_min,
      bbox_area_deg2 = .data$lat_range * .data$lon_range
    ) %>%
    dplyr::arrange(.data$state)
}

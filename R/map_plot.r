#' Ranked plot of state geometric means
#'
#' One point per state with its 95% confidence interval, states ordered by
#' geometric mean, on a log scale.
#'
#' @param mle_state_df Result of [mle_by_state()].
#' @param unit_label Unit for the axis label. Default `"ug kg^-1"`.
#' @param title Plot title.
#'
#' @return A ggplot object. The axis label always says "Silver", whatever the
#'   element.
#' @examples
#' # Synthetic concentrations and intervals, not measured state estimates.
#' state_fit <- data.frame(
#'   state = c("CA", "NV", "UT"), geomean = c(75, 100, 125),
#'   ci_low = c(60, 80, 100), ci_high = c(95, 125, 155)
#' )
#' plot_ranked_bar(state_fit, title = "Synthetic Ag demonstration")
#' @export
plot_ranked_bar <- function(mle_state_df,
                            unit_label = "ug kg^-1",
                            title      = "Silver in U.S. soils by state") {
  ggplot2::ggplot(mle_state_df, ggplot2::aes(
    x = stats::reorder(.data$state, .data$geomean),
    y = .data$geomean
  )) +
    ggplot2::geom_point() +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data$ci_low, ymax = .data$ci_high),
      width = 0.25
    ) +
    ggplot2::coord_flip() +
    ggplot2::scale_y_log10(
      name = paste0("Silver (", unit_label, ") - Geomean with 95% CI")
    ) +
    ggplot2::labs(
      x = "State",
      title = title
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

#' Map of state geometric means
#'
#' Colours each US state by its geometric mean, on a log scale.
#'
#' @param mle_state_df Result of [mle_by_state()], with two-letter `state`
#'   codes.
#' @param unit_label Unit for the legend. Default `"ug kg^-1"`.
#' @param element_label Element name for the legend and default title.
#'   Default `"Ag"`.
#' @param medium_label Optional medium for the default title, such as
#'   `"soils"`.
#' @param title Plot title. `NULL` builds one from `element_label` and
#'   `medium_label`.
#'
#' @return A ggplot object (drawn with the usmap package).
#' @examples
#' # Synthetic values in ug/kg, supplied only to demonstrate the map.
#' state_fit <- data.frame(state = c("CA", "NV", "UT"),
#'                         geomean = c(75, 100, 125))
#' plot_us_map(state_fit, unit_label = "ug kg^-1",
#'             title = "Synthetic Ag map: not observed state concentrations")
#' @export
plot_us_map <- function(mle_state_df,
                        unit_label = "ug kg^-1",
                        element_label = "Ag",
                        medium_label = NULL,
                        title = NULL) {
  df <- mle_state_df %>%
    dplyr::mutate(state = toupper(.data$state))

  if (is.null(title)) {
    title <- if (is.null(medium_label)) {
      paste0("State-level ", element_label, " geometric mean (MLE)")
    } else {
      paste0("State-level ", element_label, " geometric mean in U.S. ", medium_label, " (MLE)")
    }
  }
  
  usmap::plot_usmap(data = df, values = "geomean", color = "white") +
    ggplot2::scale_fill_viridis_c(
      name = paste0(element_label, " (", unit_label, ")"),
      trans = "log10"
    ) +
    ggplot2::labs(
      title = title
    ) +
    ggplot2::theme_minimal()
}

#' Map the high values within one state
#'
#' Plots the samples in one state whose value is at or above a threshold,
#' coloured on a log scale, inside the state outline.
#'
#' @param df Data with `long_wgs84`, `lat_wgs84`, `state` and the value
#'   column.
#' @param state Two-letter code or full state name.
#' @param value_col Column of values in mg/kg. Default `"Ag_mgkg"`.
#' @param thr_min Plot only samples with values at or above this. Default 2.
#' @param title Plot title. `NULL` builds one from the state, column and
#'   threshold.
#'
#' @return A ggplot object. It is an error if no sample in the state reaches
#'   the threshold. The colour legend always says "Ag", whatever
#'   `value_col` is.
#' @examples
#' if (requireNamespace("maps", quietly = TRUE)) {
#'   # Fictional Nevada points; these are not locations of known anomalies.
#'   samples <- data.frame(
#'     state = "NV", long_wgs84 = c(-118, -117, -116, -115),
#'     lat_wgs84 = c(39, 40, 38, 37), Ag_mgkg = c(0.2, 1, 3, 5)
#'   )
#'   state_hotspot_map(samples, "Nevada", thr_min = 1,
#'                     title = "Synthetic Nevada points")
#' } else {
#'   message("The optional maps package is needed for the state outline.")
#' }
#' @export
state_hotspot_map <- function(df,
                              state,
                              value_col = "Ag_mgkg",
                              thr_min   = 2,
                              title     = NULL) {
  st_code <- norm_state(state)
  if (is.na(st_code)) stop("state_hotspot_map: could not normalize state: ", state)
  
  df_state <- df %>%
    dplyr::filter(.data$state == st_code) %>%
    dplyr::filter(
      is.finite(.data$long_wgs84),
      is.finite(.data$lat_wgs84),
      !!rlang::sym(value_col) >= thr_min
    )
  
  if (nrow(df_state) == 0L) {
    stop("state_hotspot_map: no points >= ", thr_min, " mg/kg in ", st_code)
  }
  
  if (is.null(title)) {
    title <- paste0(st_code, " ", value_col, " >= ", thr_min, " mg kg^-1")
  }
  
  # Newer ggplot2 calls the state-outline layer annotation_borders(); older
  # versions call it borders(). Use whichever this installation has.
  border_name <- if ("annotation_borders" %in% getNamespaceExports("ggplot2"))
    "annotation_borders" else "borders"
  border_layer <- getExportedValue("ggplot2", border_name)
  ggplot2::ggplot(df_state, ggplot2::aes(
    x = .data$long_wgs84,
    y = .data$lat_wgs84,
    color = !!rlang::sym(value_col)
  )) +
    border_layer(
      "state",
      regions = tolower(datasets::state.name[match(st_code, datasets::state.abb)]),
      colour = "grey60",
      fill = NA
    ) +
    ggplot2::geom_point(alpha = 0.7, size = 2) +
    ggplot2::coord_quickmap() +
    ggplot2::scale_color_viridis_c(
      name  = "Ag (mg kg^-1)",
      trans = "log10"
    ) +
    ggplot2::labs(
      title = title,
      x = "Longitude", y = "Latitude"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

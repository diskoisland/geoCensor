#' @examples
#' # Synthetic reports in ppm (mg/kg); a negative qvalue encodes a nondetect.
#' chemistry <- data.frame(
#'   lab_id = paste0("demo", 1:8), species = "Ag", unit = "ppm",
#'   qvalue = c("-0.05", "0.06", "0.08", "0.10", "0.12", "0.14", "0.18", "0.24")
#' )
#' ag <- build_element(chemistry, element = "Ag")
#' # build_element() defaults to ug/kg; limits retain the same converted unit.
#' ag[c("lab_id", "detected_val", "left_limit", "value_unit")]
#' fit_cen_lognorm(ag)[c("n_total", "n_left", "geomean", "method")]
#' # The working-model estimate does not establish representative background.
#' @section Methods and references:
#' Method-specific references accompany [cell_declustering_weights()] and
#' [spatial_cell_weights()] (spatial representation), [censored_cdf_bounds()]
#' and [fit_cen_lognorm()] (empirical bounds and fitted distributions),
#' [spatial_rank_correlations()] (weighted ranks and exploratory cell
#' bootstrap), [pca_coda()] (compositional PCA), and [pmf()] (uncertainty-
#' weighted nonnegative factorization). Their source references apply to
#' the stated methods, not automatically to every package-specific extension.
#' @references
#' USGS source-archive context:
#' Granitto, M.; Goldman, M. A.; Labay, K.; San Juan, C. A.; Azain, J. S.;
#' Rozinek, T. R. *Geochemical Data for Rock, Sediment, Soil, and Mineral
#' Samples, United States and Territories, 1962 to 2023*;
#' U.S. Geological Survey data release, 2026. \doi{10.5066/P1FXE9GK}
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom magrittr %>%
#' @importFrom rlang .data
## usethis namespace: end
NULL

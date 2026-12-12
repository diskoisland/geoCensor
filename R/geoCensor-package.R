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
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom magrittr %>%
#' @importFrom rlang .data
## usethis namespace: end
NULL

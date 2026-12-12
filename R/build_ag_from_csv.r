#' Read a chemistry CSV and build censoring fields for one element
#'
#' A shortcut for [read_usgs_chemistry()] followed by [build_ag_from_chem()].
#'
#' @param chem_csv Path to a chemistry CSV.
#' @param element Element symbol to keep. Default `"Ag"`.
#' @param to_ugkg If `TRUE`, convert supported units to ug/kg.
#'
#' @return The element's rows, including unusable ones (see
#'   `validation_status`). Repeated results are not merged.
#' @details Every column is read as text, so rare qualifiers, coded limits and
#'   identifier formatting survive. A malformed CSV stops before any chemistry
#'   is parsed.
#' @examples
#' chemistry_file <- tempfile(fileext = ".csv")
#' writeLines(c(
#'   "lab_id,species,qvalue,unit,amethod",
#'   "0001,Ag,0.1200,ppm,MS_HF_UT",
#'   "0002,Ag,-0.05,ppm,MS_HF_UT"
#' ), chemistry_file)
#' silver <- build_ag_from_csv(chemistry_file)
#' silver[c("lab_id", "qvalue_raw", "detected_val", "left_limit", "value_unit")]
#' unlink(chemistry_file)
#' @export
build_ag_from_csv <- function(chem_csv, element = "Ag", to_ugkg = TRUE) {
  chem_df <- read_usgs_chemistry(chem_csv)
  build_ag_from_chem(chem_df, element = element, to_ugkg = to_ugkg)
}

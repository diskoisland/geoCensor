#' Censoring fields for any element
#'
#' The same as [build_ag_from_chem()], under a name that doesn't suggest
#' silver.
#'
#' @param chem_df Chemistry table.
#' @param element Element symbol, for example `"Pb"` or `"Zn"`.
#' @param to_ugkg If `TRUE`, convert values from their reported unit to ug/kg.
#'
#' @return The same columns as [build_ag_from_chem()].
#' @export
build_element <- function(chem_df,
                          element,
                          to_ugkg = TRUE) {
  build_ag_from_chem(chem_df, element = element, to_ugkg = to_ugkg)
}
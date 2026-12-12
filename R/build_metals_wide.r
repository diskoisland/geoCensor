#' Wide table of several elements, with substituted nondetects
#'
#' Builds one row per sample and one column per element, in mg/kg, for
#' methods that need a complete table (such as correlations or PCA). Unlike the
#' censored fits, this **substitutes** values for censored results:
#' * a nondetect becomes `lod_factor` times its reporting limit (half the
#'   limit by default);
#' * an over-range value becomes its upper limit;
#' * an exact value is kept as reported.
#'
#' Censoring is read with [parse_usgs_q()], so negative values, the `.1111`
#' suffix and the `L`, `<`, `G` and `>` qualifiers are handled exactly as in
#' the maximum-likelihood functions. The same upper-limit recovery from
#' `summary` as in [build_element()] is applied; check `summary_recovery_status`
#' there, per row, before widening.
#'
#' Values are converted to mg/kg from ppm, mg/kg, ppb, ug/kg (including
#' micro-sign spellings), pct, percent or %. Other units give `NA`.
#'
#' @param chem_df Long chemistry table with `lab_id`, `species`, `unit`,
#'   `qvalue` and, optionally, `qualifier`.
#' @param elements Element symbols to include.
#' @param lod_factor Fraction of the reporting limit used for nondetects,
#'   greater than 0 and at most 1. Default 0.5.
#' @param suffix Added to each element's column name. Default `"_mgkg"`.
#'
#' @return A wide data frame with one row per `lab_id` and one column per
#'   element. A `validation_summary` attribute counts usable and excluded
#'   rows. Excluded rows give `NA` and a warning. A sample with two results
#'   for the same element is an error; pick one per sample first.
#' @examples
#' chemistry <- data.frame(
#'   lab_id = rep(c("001", "002"), each = 2),
#'   species = rep(c("Ag", "Pb"), 2), unit = "ppm",
#'   qvalue = c("0.12", "15", "-0.05", "20")
#' )
#' # This helper deliberately substitutes half the limit for a nondetect.
#' wide <- build_metals_wide(chemistry, elements = c("Ag", "Pb"), lod_factor = 0.5)
#' wide
#' attr(wide, "validation_summary")
#' chemistry$qvalue  # Original reporting codes remain unchanged.
#' @export
build_metals_wide <- function(chem_df,
                              elements,
                              lod_factor = 0.5,
                              suffix     = "_mgkg") {
  required <- c("lab_id", "species", "qvalue", "unit")
  if (!all(required %in% names(chem_df))) {
    stop("Missing chemistry columns: ", paste(setdiff(required, names(chem_df)), collapse = ", "))
  }
  if (!is.numeric(lod_factor) || length(lod_factor) != 1L ||
      !is.finite(lod_factor) || lod_factor <= 0 || lod_factor > 1) {
    stop("lod_factor must be a number greater than zero and at most one")
  }
  if (!"qualifier" %in% names(chem_df)) {
    chem_df <- dplyr::mutate(chem_df, qualifier = NA_character_)
  }

  df <- chem_df %>%
    dplyr::filter(.data$species %in% elements)

  # Censoring fields in the reported unit, from negative values, the .1111
  # suffix and the L, <, G and > qualifiers.
  cen <- parse_usgs_q(.qvalue_for_censoring(df)$value, df$qualifier)

  # Substituted value, still in the reported unit.
  val_native <- dplyr::case_when(
    cen$left_cen  & is.finite(cen$left_limit)  ~ lod_factor * cen$left_limit,
    cen$right_cen & is.finite(cen$right_limit) ~ cen$right_limit,
    TRUE                                       ~ cen$detected_val
  )

  if (anyDuplicated(df[c("lab_id", "species")])) {
    stop("Duplicate lab_id/species rows; select one result per sample and element before widening")
  }
  to_mgkg <- .concentration_factor_ugkg(df$unit) / 1000
  val_mgkg <- val_native * to_mgkg

  validation_status <- cen$validation_status
  validation_status[validation_status == "usable" & !is.finite(to_mgkg)] <- "unsupported_unit"
  if (any(validation_status != "usable")) {
    warning(sum(validation_status != "usable"),
            " chemistry rows excluded; see the validation_summary attribute", call. = FALSE)
  }
  out <- tibble::tibble(
    lab_id   = df$lab_id,
    species  = paste0(df$species, suffix),
    val_mgkg = val_mgkg
  ) %>%
    tidyr::pivot_wider(
      id_cols     = "lab_id",
      names_from  = "species",
      values_from = "val_mgkg"
    )
  attr(out, "validation_summary") <- dplyr::count(
    tibble::tibble(validation_status = validation_status),
    .data$validation_status, name = "n_observations"
  )
  out
}

#' Wide element table with sample location, optionally for one state
#'
#' Runs [build_metals_wide()], joins `state`, `lat_wgs84` and `long_wgs84` from
#' the sample metadata, and optionally keeps a single state.
#'
#' @param chem_df Chemistry table.
#' @param main_df Sample metadata, from [read_clean_main()].
#' @param elements Elements to include.
#' @param state Two-letter code or full state name, or `NULL` for all states.
#'
#' @return The wide table with the location columns added. Nondetects are
#'   substituted, as in [build_metals_wide()].
#' @examples
#' # Synthetic chemistry and locations, not field observations.
#' chemistry <- data.frame(
#'   lab_id = rep(c("001", "002"), each = 2),
#'   species = rep(c("Ag", "Pb"), 2), unit = "ppm",
#'   qvalue = c("0.12", "15", "-0.05", "20")
#' )
#' metadata <- data.frame(
#'   lab_id = c("001", "002"), state = c("NV", "UT"),
#'   lat_wgs84 = c(38.5, 39.0), long_wgs84 = c(-116, -111)
#' )
#' build_ag_metals_state(chemistry, metadata, elements = c("Ag", "Pb"),
#'                       state = "Nevada")
#' @export
build_ag_metals_state <- function(chem_df,
                                  main_df,
                                  elements,
                                  state = NULL) {
  wide <- build_metals_wide(chem_df, elements = elements)
  
  out <- join_soil_main(
    wide, main_df, extra_cols = c("state", "lat_wgs84", "long_wgs84")
  )

  if (!is.null(state)) {
    state_code <- norm_state(state)
    out <- out %>% dplyr::filter(.data$state == state_code)
  }
  
  out
}

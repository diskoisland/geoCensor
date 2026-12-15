#' Attach sample metadata to chemistry records
#'
#' Joins columns from the sample metadata (such as state and coordinates) onto
#' chemistry records by `lab_id`. [join_sed_main()] does the same and exists
#' so sediment code reads naturally.
#'
#' @param elem_df Chemistry records with a `lab_id` column.
#' @param main_df Sample metadata, from [read_clean_main()].
#' @param extra_cols Metadata columns to bring across. Columns that aren't in
#'   `main_df` are skipped.
#'
#' @return The chemistry records with the metadata columns added, in the
#'   original order. A `join_audit` attribute counts matched, unmatched and
#'   repeated chemistry rows.
#' @details
#' `lab_id` values are compared as text with surrounding spaces removed.
#'
#' Missing, blank or repeated `lab_id` values in the metadata are errors,
#' because a repeated ID would duplicate chemistry records in the join.
#' Chemistry records with no matching metadata are kept (with missing
#' metadata) and reported in a warning. Repeated `lab_id` values in the
#' chemistry are also kept, with a warning to check that they really are
#' separate samples.
#' @examples
#' chemistry <- data.frame(lab_id = c("0002", "0001"),
#'                         detected_val = c(0.2, 0.1))
#' metadata <- data.frame(
#'   lab_id = c("0001", "0002"), state = c("NV", "UT"),
#'   lat_wgs84 = c(38.5, 39.0), long_wgs84 = c(-116, -111)
#' )
#' joined <- join_soil_main(chemistry, metadata,
#'   extra_cols = c("state", "lat_wgs84", "long_wgs84"))
#' joined  # The chemistry row order is preserved.
#' attr(joined, "join_audit")
#' @export
join_soil_main <- function(elem_df,
                           main_df,
                           extra_cols = c(
                             "state", "country",
                             "lat_wgs84", "long_wgs84",
                             "depth_num", "depth_unit"
                           )) {
  for (x in list(elem_df, main_df)) {
    if (!"lab_id" %in% names(x)) stop("Both tables must contain lab_id")
  }
  elem_df$lab_id <- trimws(as.character(elem_df$lab_id))
  main_df$lab_id <- trimws(as.character(main_df$lab_id))
  missing_main <- is.na(main_df$lab_id) | main_df$lab_id == ""
  if (any(missing_main)) stop("Metadata lab_id values must not be missing or blank")
  if (anyDuplicated(main_df$lab_id)) {
    stop("Duplicate metadata lab_id values would multiply observations; resolve duplicates before joining")
  }
  unmatched <- is.na(elem_df$lab_id) | elem_df$lab_id == "" |
    !elem_df$lab_id %in% main_df$lab_id
  if (any(unmatched)) {
    warning(sum(unmatched), " chemistry rows have no matching metadata", call. = FALSE)
  }
  duplicate_rows <- sum(duplicated(elem_df$lab_id[!is.na(elem_df$lab_id) & elem_df$lab_id != ""]))
  if (duplicate_rows > 0L) {
    warning(duplicate_rows, " repeated chemistry lab_id rows retained; verify sample independence", call. = FALSE)
  }
  main_keep <- main_df %>%
    dplyr::select(dplyr::any_of(c("lab_id", extra_cols)))
  out <- dplyr::left_join(elem_df, main_keep, by = "lab_id", na_matches = "never")
  attr(out, "join_audit") <- tibble::tibble(
    n_chemistry = nrow(elem_df), n_matched = sum(!unmatched),
    n_unmatched = sum(unmatched), n_repeated_chemistry = duplicate_rows
  )
  out
}

#' Attach sample metadata to sediment chemistry records
#'
#' Identical to [join_soil_main()].
#'
#' @inheritParams join_soil_main
#'
#' @return The chemistry records with the metadata columns added and a
#'   `join_audit` attribute.
#' @examples
#' chemistry <- data.frame(lab_id = c("S01", "S02"),
#'                         qvalue = c("0.08", "-0.1"))
#' metadata <- data.frame(
#'   lab_id = c("S01", "S02"), state = c("WA", "OR"),
#'   lat_wgs84 = c(45.8, 44.2), long_wgs84 = c(-122, -121)
#' )
#' joined <- join_sed_main(chemistry, metadata,
#'   extra_cols = c("state", "lat_wgs84", "long_wgs84"))
#' joined  # Joining metadata does not replace the original reporting codes.
#' attr(joined, "join_audit")
#' @export
join_sed_main <- function(elem_df,
                          main_df,
                          extra_cols = c(
                            "state", "country",
                            "lat_wgs84", "long_wgs84",
                            "depth_num", "depth_unit"
                          )) {
  join_soil_main(elem_df, main_df, extra_cols = extra_cols)
}

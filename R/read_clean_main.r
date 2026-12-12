#' Read and tidy the NGDB sample metadata table
#'
#' Reads a soil or sediment `main.csv` (one row per sample) and tidies the
#' fields used elsewhere in the package.
#'
#' @param main_csv Path to the `main.csv` file.
#'
#' @return A data frame with these changes:
#'   * `state` converted to two-letter codes with [norm_state()];
#'     unrecognised names become `NA`.
#'   * `country` with surrounding spaces removed.
#'   * `lat_wgs84` and `long_wgs84` as numbers; values outside the valid range
#'     become `NA`.
#'   * `date_collect` and `date_submitted` read as month/day/year dates;
#'     anything that doesn't parse becomes `NA`.
#'   * New `depth_num`: the number after the dash in a range such as
#'     `"0-5 cm"` (here 5), otherwise the first number in the depth text.
#'   * New `depth_unit`: `"cm"`, `"mm"` or `"m"` when the depth text says so,
#'     otherwise `NA`.
#'
#'   Only the known columns that are present in the file are given fixed
#'   types; any others are read with R's default guessing.
#' @examples
#' metadata_file <- tempfile(fileext = ".csv")
#' metadata <- data.frame(
#'   lab_id = c("0001", "0002"), state = c("nevada", "Utah"),
#'   country = c(" United States ", "United States"),
#'   lat_wgs84 = c(38.5, 39.0), long_wgs84 = c(-116, -111),
#'   date_collect = c("06/01/2020", "07/02/2020"),
#'   date_submitted = c("06/15/2020", "07/15/2020"),
#'   depth = c("0-5 cm", "10 cm")
#' )
#' utils::write.csv(metadata, metadata_file, row.names = FALSE)
#' main <- read_clean_main(metadata_file)
#' main[c("lab_id", "state", "date_collect", "depth_num", "depth_unit")]
#' unlink(metadata_file)
#' @export
read_clean_main <- function(main_csv) {
  ct <- readr::cols(
    lab_id              = readr::col_character(),
    field_id            = readr::col_character(),
    job_id              = readr::col_character(),
    submitter           = readr::col_character(),
    date_collect        = readr::col_character(),
    date_submitted      = readr::col_character(),
    project_name        = readr::col_character(),
    state               = readr::col_character(),
    country             = readr::col_character(),
    lat_wgs84           = readr::col_double(),
    long_wgs84          = readr::col_double(),
    datum_orig          = readr::col_character(),
    lat_orig            = readr::col_double(),
    long_orig           = readr::col_double(),
    coord_prec_est      = readr::col_character(),
    depth               = readr::col_character(),
    locate_desc         = readr::col_character(),
    sample_source       = readr::col_character(),
    method_collected    = readr::col_character(),
    primary_class       = readr::col_character(),
    specific_name       = readr::col_character(),
    addl_attr           = readr::col_character(),
    geologic_age        = readr::col_character(),
    stratigraphy        = readr::col_character(),
    mineralization      = readr::col_character(),
    prep                = readr::col_character(),
    mesh_size           = readr::col_character(),
    collection_protocol = readr::col_character(),
    previous_job_id     = readr::col_character(),
    previous_lab_id     = readr::col_character()
  )

  file_cols <- names(readr::read_csv(
    main_csv,
    n_max = 0,
    na = c("", "NA", "NaN"),
    show_col_types = FALSE
  ))
  ct <- do.call(readr::cols, ct$cols[intersect(names(ct$cols), file_cols)])
  
  main <- readr::read_csv(
    main_csv,
    col_types       = ct,
    na              = c("", "NA", "NaN"),
    show_col_types  = FALSE
  )
  
  main %>%
    dplyr::mutate(
      state   = norm_state(.data$state),
      country = stringr::str_trim(.data$country),
      
      lat_wgs84 = dplyr::if_else(
        is.finite(.data$lat_wgs84) & .data$lat_wgs84 >= -90 & .data$lat_wgs84 <= 90,
        .data$lat_wgs84, NA_real_
      ),
      long_wgs84 = dplyr::if_else(
        is.finite(.data$long_wgs84) & .data$long_wgs84 >= -180 & .data$long_wgs84 <= 180,
        .data$long_wgs84, NA_real_
      ),
      
      date_collect   = suppressWarnings(lubridate::mdy(.data$date_collect)),
      date_submitted = suppressWarnings(lubridate::mdy(.data$date_submitted)),
      
      depth_num = {
        rng_hi <- suppressWarnings(
          readr::parse_number(stringr::str_extract(.data$depth, "(?<=-)[0-9.]+"))
        )
        one <- suppressWarnings(readr::parse_number(.data$depth))
        dplyr::coalesce(rng_hi, one)
      },
      depth_unit = dplyr::case_when(
        stringr::str_detect(stringr::str_to_lower(.data$depth), "cm") ~ "cm",
        stringr::str_detect(stringr::str_to_lower(.data$depth), "mm") ~ "mm",
        stringr::str_detect(stringr::str_to_lower(.data$depth), "\\bm\\b") ~ "m",
        TRUE ~ NA_character_
      )
    )
}

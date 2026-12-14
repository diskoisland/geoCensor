#' Read a USGS chemistry CSV with every column as text
#'
#' Reads the whole file without letting R guess column types, so identifiers,
#' reported values, qualifiers and methods arrive exactly as written. Pass the
#' result to [build_element()] to turn values into censoring fields.
#'
#' @param chem_csv Path to a local chemistry CSV.
#' @return A tibble with every column as character, in the original row and
#'   column order. Empty fields and the literal text `NA` become missing; all
#'   other text, including spaces and the number of decimal places, is kept.
#' @details
#' The file must have `lab_id`, `species`, `qvalue` and `unit` columns.
#' Duplicate or empty column names, malformed CSV records and missing required
#' columns are errors. Individual values and qualifiers are checked later, by
#' [build_element()] and [parse_usgs_q()]; nothing is guessed, repaired or
#' replaced here.
#'
#' Why text? Type guessing looks at the first rows only. A rare qualifier such
#' as `G` (a value above the upper limit) can then be lost if it first appears
#' late in a large file, and identifiers with leading zeros or many digits get
#' mangled as numbers. Reading as text avoids both.
#'
#' This function only reads. It doesn't select results, reconcile methods,
#' interpret dates or judge analytical quality.
#' @seealso [read_usgs_chemistry_select()] to read only some species,
#'   [export_usgs_chemistry()], [build_ag_from_csv()], [analyze_elements()]
#' @references
#' Archive context (record the version and encoding rules of the actual
#' source export separately):
#' Granitto, M.; Goldman, M. A.; Labay, K.; San Juan, C. A.; Azain, J. S.;
#' Rozinek, T. R. *Geochemical Data for Rock, Sediment, Soil, and Mineral
#' Samples, United States and Territories, 1962 to 2023*;
#' U.S. Geological Survey data release, 2026. \doi{10.5066/P1FXE9GK}
#' @examples
#' chemistry_file <- tempfile(fileext = ".csv")
#' writeLines(c(
#'   "lab_id,species,qvalue,unit,qualifier",
#'   "0001,Ag,0.1200,ppm,",
#'   "0002,Ag,0.50,ppm,L"
#' ), chemistry_file)
#' chemistry <- read_usgs_chemistry(chemistry_file)
#' str(chemistry)  # Every column is text, including IDs and reported values.
#' chemistry
#' unlink(chemistry_file)
#' @export
read_usgs_chemistry <- function(chem_csv) {
  if (!is.character(chem_csv) || length(chem_csv) != 1L || is.na(chem_csv) ||
      !nzchar(trimws(chem_csv)) || !file.exists(chem_csv) || dir.exists(chem_csv)) {
    stop("chem_csv must be a readable local CSV file")
  }
  data <- readr::read_csv(chem_csv,
    col_types = readr::cols(.default = readr::col_character()),
    na = c("", "NA"), trim_ws = FALSE, name_repair = "check_unique",
    show_col_types = FALSE, progress = FALSE)
  problems <- readr::problems(data)
  if (nrow(problems)) {
    stop("Chemistry CSV parsing problems at file rows: ",
      paste(utils::head(unique(problems$row), 10L), collapse = ", "),
      ". Resolve malformed records before analysis.", call. = FALSE)
  }
  required <- c("lab_id", "species", "qvalue", "unit")
  if (!all(required %in% names(data))) {
    stop("Missing chemistry columns: ", paste(setdiff(required, names(data)), collapse = ", "))
  }
  tibble::as_tibble(as.data.frame(data, stringsAsFactors = FALSE))
}

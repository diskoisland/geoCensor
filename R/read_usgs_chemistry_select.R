#' Read only selected species from a large chemistry CSV
#'
#' Reads the file in batches and keeps only the species you ask for, along with
#' each kept record's position in the file. Use this when the full file is too
#' large to hold in memory; [read_usgs_chemistry()] reads everything at once.
#'
#' @param chem_csv Path to a local chemistry CSV.
#' @param elements Species labels to keep, for example `c("Ag", "Au")`. They
#'   must be unique and non-blank. Matching is exact and case-sensitive.
#' @param chunk_size Number of records parsed per batch. Default 10000.
#' @return A list with:
#'   * `data`: the kept records, every original column as text, in file order.
#'     Empty fields and the text `NA` become missing.
#'   * `source_rows`: the position of each kept record among the file's data
#'     records, counting from 1 and ignoring the header and blank lines. A
#'     quoted field that spans several lines is still one record. These are
#'     not line numbers, sample IDs or site counts.
#'   * `n_input`: how many records the file holds in total.
#'   * `n_chunks`, `max_chunk_rows`: how many batches were read and the largest
#'     one (zero for a header-only file).
#'   * `elements`: the labels you asked for.
#' @details
#' Column requirements and missing-value rules are the same as
#' [read_usgs_chemistry()]. Every batch is parsed and checked, including records
#' that are thrown away, and any problem stops the read with an error rather
#' than returning a partial selection. Values themselves are checked later by
#' [build_element()] and [parse_usgs_q()].
#'
#' No column is added, renamed or overwritten; positions are returned
#' separately, even if the file has its own `source_rows` column. A species
#' that isn't in the file gives an empty table with the original columns.
#' Labels are not trimmed or harmonised.
#'
#' Batching limits the memory needed while parsing, but the kept records still
#' have to fit in memory. Don't change the file while it is being read.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("lab_id,species,qvalue,unit", "001,Ag,2.0000,ppm",
#'              "001,Pb,10.0000,ppm"), path)
#' selected <- read_usgs_chemistry_select(path, "Ag", chunk_size = 1)
#' selected$source_rows
#' build_element(selected$data, element = "Ag")
#' unlink(path)
#' @seealso [read_usgs_chemistry()], [export_usgs_chemistry()], [analyze_elements()]
#' @export
read_usgs_chemistry_select <- function(chem_csv, elements, chunk_size = 10000) {
  if (!is.character(chem_csv) || length(chem_csv) != 1L || is.na(chem_csv) ||
      !nzchar(trimws(chem_csv)) || !file.exists(chem_csv) || dir.exists(chem_csv) ||
      file.access(chem_csv, 4L) != 0L) {
    stop("chem_csv must be a readable local CSV file", call. = FALSE)
  }
  if (!is.character(elements) || !length(elements) || anyNA(elements) ||
      any(!nzchar(trimws(elements))) || anyDuplicated(elements)) {
    stop("elements must contain unique nonmissing, nonblank species labels", call. = FALSE)
  }
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
      !is.finite(chunk_size) || chunk_size < 1 || chunk_size != floor(chunk_size) ||
      chunk_size > .Machine$integer.max) {
    stop("chunk_size must be a positive integer no larger than .Machine$integer.max", call. = FALSE)
  }
  types <- readr::cols(.default = readr::col_character())
  plain <- function(x) tibble::as_tibble(as.data.frame(x, stringsAsFactors = FALSE))
  # The chunked reader can't refuse duplicate column names, so read just the
  # header first and check it. The empty header table is also what we return
  # when none of the requested species is present.
  header <- readr::read_csv(chem_csv, n_max = 0, col_types = types,
    na = c("", "NA"), trim_ws = FALSE, name_repair = "check_unique",
    show_col_types = FALSE, progress = FALSE)
  required <- c("lab_id", "species", "qvalue", "unit")
  if (!all(required %in% names(header))) {
    stop("Missing chemistry columns: ", paste(setdiff(required, names(header)), collapse = ", "), call. = FALSE)
  }
  header <- plain(header)
  pieces <- positions <- list()
  n_input <- 0
  n_chunks <- 0
  max_chunk_rows <- 0L
  callback <- readr::SideEffectChunkCallback$new(function(x, pos) {
    if (!identical(names(x), names(header)) ||
        !all(vapply(x, is.character, logical(1)))) {
      stop("Chemistry CSV chunk schema changed during reading", call. = FALSE)
    }
    if (nrow(readr::problems(x))) {
      stop("Chemistry CSV parsing problems in batch starting at data record ",
        n_input + 1, ". Resolve malformed records before analysis.", call. = FALSE)
    }
    if (!nrow(x)) return(invisible(NULL))
    if (pos != n_input + 1 || nrow(x) > chunk_size) {
      stop("Chemistry CSV parser returned inconsistent record positions or batch size", call. = FALSE)
    }
    keep <- which(x$species %in% elements)
    if (length(keep)) {
      pieces[[length(pieces) + 1L]] <<- plain(x[keep, , drop = FALSE])
      positions[[length(positions) + 1L]] <<- n_input + keep
    }
    n_input <<- n_input + nrow(x)
    n_chunks <<- n_chunks + 1
    max_chunk_rows <<- max(max_chunk_rows, nrow(x))
    invisible(NULL)
  })
  withCallingHandlers(
    readr::read_csv_chunked(chem_csv, callback, chunk_size = chunk_size,
      col_types = types, na = c("", "NA"), trim_ws = FALSE,
      show_col_types = FALSE, progress = FALSE),
    warning = function(w) stop("Chemistry CSV parsing warning: ", conditionMessage(w), call. = FALSE)
  )
  list(data = if (length(pieces)) dplyr::bind_rows(pieces) else header,
    source_rows = as.numeric(unlist(positions, use.names = FALSE)),
    n_input = n_input, n_chunks = n_chunks, max_chunk_rows = max_chunk_rows,
    elements = elements)
}

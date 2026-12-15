#' Check recorded sampling support before pooling samples
#'
#' Before pooling samples into one estimate, check whether they were collected
#' and prepared the same way. This summarises how complete and how varied the
#' recorded support fields are (depth, horizon, size fraction, medium, method
#' and so on). With coordinates, it also finds records at exactly the same
#' position that have different recorded support.
#'
#' @param df One metadata row per sample (or one element's sample table).
#' @param group_cols Optional columns defining analysis domains, such as
#'   `"state"`.
#' @param support_cols Fields to check. `NULL` uses whichever of `depth`,
#'   `horizon`, `mesh_size`, `primary_class`, `sample_source`,
#'   `method_collected`, `collection_protocol` and `amethod` are present; at
#'   least one is needed.
#' @param id_col Sample identifier column. IDs must be non-blank and unique.
#' @param x_col,y_col Optional numeric coordinate columns, both or neither.
#'   Positions are compared exactly, with no rounding.
#' @param include_memberships If `TRUE`, also return per-record position
#'   groups (requires coordinates). Default `FALSE`.
#' @return A list with:
#'   * `fields`: for each field (and domain), how many records have it, how
#'     many are missing, and how many distinct values occur.
#'   * `combinations`: each recorded combination of support values and its
#'     count.
#'   * `locations` (with coordinates): records sharing an exact position, per
#'     domain, with `mixed_recorded_support` and `has_support_gaps` flags.
#'   * `available_fields`: the fields checked.
#'
#'   With `include_memberships = TRUE`, two more tables:
#'   * `memberships`: every input record, in order, with its original columns
#'     plus `recorded_position_group`, `n_records_at_position`,
#'     `position_membership_status` and `review_shared_position`. Records
#'     without coordinates have these missing. These names must not already be
#'     columns of `df`.
#'   * `coordinate_groups`: one row per exact position across all domains, with
#'     the support flags and `n_analysis_domains` (a pooled audit counts as one
#'     domain).
#' @details
#' This describes the records; it doesn't decide that samples are comparable.
#' Support values are trimmed and blanks treated as missing, but spellings and
#' units are not reconciled.
#'
#' At a shared position, `mixed_recorded_support` means some field has more
#' than one recorded value, and `has_support_gaps` means some field is missing.
#' The two are separate because a missing value doesn't show that supports
#' match.
#'
#' Two records at exactly the same coordinates may just have rounded or reused
#' coordinates, not the same physical sample site. Nothing is deleted, merged
#' or weighted, and there is no near-neighbour clustering. Check coordinate
#' quality and analytical methods alongside these tables before defining pooled
#' domains.
#'
#' Position groups span all domains, so a shared position isn't split by a
#' state boundary or other label; `locations` stays per domain. Group labels
#' are stable if the records are reordered but change if records are added or
#' removed, so they are not lasting site IDs. Coordinates must all be in the
#' same coordinate system; none is assumed or converted. Records without
#' coordinates never form a group together. `review_shared_position` is `TRUE`
#' for positions with more than one record and `NA` otherwise; a lone record is
#' not thereby certified independent.
#' @examples
#' # Synthetic metadata: shared coordinates do not establish a shared field site.
#' metadata <- data.frame(
#'   lab_id = c("s001", "s002", "s003", "s004"), state = "NV",
#'   depth = c("0-10 cm", "10-20 cm", "0-10 cm", NA),
#'   mesh_size = c("<75 um", "<150 um", "<75 um", "<75 um"),
#'   x_m = c(0, 0, 20000, NA_real_), y_m = c(0, 0, 10000, NA_real_)
#' )
#' audit <- sampling_support_audit(metadata, group_cols = "state",
#'   x_col = "x_m", y_col = "y_m", include_memberships = TRUE)
#' audit$fields
#' audit$memberships[c("lab_id", "recorded_position_group",
#'                     "n_records_at_position", "review_shared_position")]
#' @export
sampling_support_audit <- function(df, group_cols = character(), support_cols = NULL,
                                    id_col = "lab_id", x_col = NULL, y_col = NULL,
                                    include_memberships = FALSE) {
  if (!is.logical(include_memberships) || length(include_memberships) != 1L || is.na(include_memberships)) {
    stop("include_memberships must be TRUE or FALSE")
  }
  derived <- c("recorded_position_group", "n_records_at_position", "position_membership_status",
               "review_shared_position", "n_analysis_domains")
  if (include_memberships && any(derived %in% names(df))) stop("Optional membership fields already exist; rename original columns")
  if (include_memberships && (is.null(x_col) || is.null(y_col))) stop("include_memberships requires both coordinate columns")
  if (!is.character(id_col) || length(id_col) != 1L || is.na(id_col) || !id_col %in% names(df)) {
    stop("Missing sample identifier column")
  }
  defaults <- c("depth", "horizon", "mesh_size", "primary_class", "sample_source",
                "method_collected", "collection_protocol", "amethod")
  if (is.null(support_cols)) support_cols <- intersect(defaults, names(df))
  valid_names <- function(x) is.character(x) && !anyNA(x) && !anyDuplicated(x) && all(nzchar(x))
  if (!valid_names(group_cols) || !valid_names(support_cols) || !length(support_cols) ||
      !all(c(group_cols, support_cols) %in% names(df))) stop("Missing or invalid audit columns")
  reserved <- c("field", "n_samples", "n_recorded", "n_missing", "n_values",
                "fraction_recorded", "mixed_recorded_support", "has_support_gaps")
  if (length(intersect(group_cols, support_cols)) || any(c(group_cols, support_cols) %in% reserved) ||
      id_col %in% c(group_cols, support_cols)) stop("Audit columns must be distinct from identifiers and output fields")
  ids <- trimws(as.character(df[[id_col]]))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Sample identifiers must be nonblank and unique")
  data <- tibble::as_tibble(df)
  for (column in support_cols) {
    value <- trimws(as.character(data[[column]]))
    value[!is.na(value) & !nzchar(value)] <- NA_character_
    data[[column]] <- value
  }
  grouped <- dplyr::group_by(data, dplyr::across(dplyr::all_of(group_cols)))
  fields <- dplyr::bind_rows(lapply(support_cols, function(column) {
    out <- dplyr::summarise(grouped, n_samples = dplyr::n(),
      n_recorded = sum(!is.na(.data[[column]])), n_missing = sum(is.na(.data[[column]])),
      n_values = dplyr::n_distinct(.data[[column]], na.rm = TRUE), .groups = "drop")
    out$field <- column
    out$fraction_recorded <- ifelse(out$n_samples > 0, out$n_recorded / out$n_samples, NA_real_)
    out
  }))
  combinations <- dplyr::count(data, dplyr::across(dplyr::all_of(c(group_cols, support_cols))), name = "n_samples")
  locations <- tibble::tibble()
  if (xor(is.null(x_col), is.null(y_col))) stop("Supply both coordinate columns")
  if (!is.null(x_col)) {
    if (!valid_names(c(x_col, y_col)) || length(x_col) != 1L || length(y_col) != 1L ||
        !all(c(x_col, y_col) %in% names(data)) ||
        !is.numeric(data[[x_col]]) || !is.numeric(data[[y_col]]) ||
        is.complex(data[[x_col]]) || is.complex(data[[y_col]]) ||
        !is.null(dim(data[[x_col]])) || !is.null(dim(data[[y_col]]))) stop("Coordinates must be distinct numeric columns")
    if (any(c(x_col, y_col) %in% c(group_cols, support_cols, reserved, id_col))) stop("Coordinate columns overlap audit fields")
    finite <- is.finite(data[[x_col]]) & is.finite(data[[y_col]])
    locations <- data[finite, , drop = FALSE] %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(c(group_cols, x_col, y_col)))) %>%
      dplyr::summarise(n_samples = dplyr::n(),
        mixed_recorded_support = any(vapply(dplyr::pick(dplyr::all_of(support_cols)),
          function(z) dplyr::n_distinct(z, na.rm = TRUE) > 1L, logical(1))),
        has_support_gaps = any(is.na(as.matrix(dplyr::pick(dplyr::all_of(support_cols))))),
        .groups = "drop")
  }
  out <- list(fields = fields, combinations = combinations, locations = locations,
              available_fields = support_cols)
  if (include_memberships) {
    pairs <- tibble::tibble(.x = data[[x_col]], .y = data[[y_col]])
    unique_pairs <- dplyr::arrange(dplyr::distinct(pairs[finite, , drop = FALSE]), .data$.x, .data$.y)
    unique_pairs$.index <- seq_len(nrow(unique_pairs))
    index <- dplyr::left_join(pairs, unique_pairs, by = c(".x", ".y"))$.index
    index[!finite] <- NA_integer_
    labels <- sprintf("position_%06d", seq_len(nrow(unique_pairs)))
    counts <- tabulate(index[finite], nbins = nrow(unique_pairs))
    memberships <- tibble::as_tibble(df)
    memberships$recorded_position_group <- labels[index]
    memberships$n_records_at_position <- counts[index]
    memberships$position_membership_status <- ifelse(finite, "recorded_position_group", "unavailable_coordinates")
    memberships$review_shared_position <- rep(NA, nrow(data))
    shared <- which(!is.na(index) & memberships$n_records_at_position > 1L)
    memberships$review_shared_position[shared] <- TRUE

    # Pick a temporary column name that can't clash with any of the user's columns.
    temporary <- "..geocensor_position_index"
    while (temporary %in% names(data)) temporary <- paste0(temporary, "_")
    indexed <- data[finite, unique(c(x_col, y_col, group_cols, support_cols)), drop = FALSE]
    indexed[[temporary]] <- index[finite]
    global <- dplyr::summarise(
      dplyr::group_by(indexed, dplyr::across(dplyr::all_of(c(temporary, x_col, y_col)))),
      n_records_at_position = dplyr::n(),
      mixed_recorded_support = any(vapply(dplyr::pick(dplyr::all_of(support_cols)),
        function(z) dplyr::n_distinct(z, na.rm = TRUE) > 1L, logical(1))),
      has_support_gaps = any(is.na(as.matrix(dplyr::pick(dplyr::all_of(support_cols))))),
      n_analysis_domains = if (length(group_cols)) nrow(dplyr::distinct(dplyr::pick(dplyr::all_of(group_cols)))) else 1L,
      .groups = "drop")
    global$recorded_position_group <- labels[global[[temporary]]]
    global[[temporary]] <- NULL
    global$review_shared_position <- rep(NA, nrow(global))
    global$review_shared_position[global$n_records_at_position > 1L] <- TRUE
    out$memberships <- memberships
    out$coordinate_groups <- global[c("recorded_position_group", x_col, y_col,
      "n_records_at_position", "mixed_recorded_support", "has_support_gaps",
      "n_analysis_domains", "review_shared_position")]
  }
  out
}

#' Convert US state names to two-letter codes
#'
#' Accepts full state names in any capitalisation, or two-letter codes, and
#' returns upper-case postal codes.
#'
#' @param x State names or codes.
#'
#' @return Two-letter codes. Blanks, unrecognised names, and places that
#'   aren't one of the 50 states (DC and territories included) become `NA`.
#' @examples
#' norm_state(c("Nevada", " id ", "new mexico", "", NA, "unknown"))
#' @export
norm_state <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x[x == ""] <- NA_character_
  
  state_map <- stats::setNames(datasets::state.abb, datasets::state.name)
  
  is_two <- !is.na(x) & nchar(x) == 2
  x[is_two] <- toupper(x[is_two])
  
  is_name <- !is_two & !is.na(x)
  if (any(is_name)) {
    full <- stringr::str_to_title(x[is_name])
    mapped <- state_map[full]
    x[is_name] <- mapped
  }
  
  x[!x %in% datasets::state.abb] <- NA_character_
  x
}

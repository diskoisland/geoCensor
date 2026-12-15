# Rendered help text for a topic: from the installed package when the tests
# run against an installed copy, otherwise from the source man/ file (so the
# help checks also work under devtools::test() / testthat::test_local()).
help_text <- function(topic) {
  rd <- tryCatch(tools::Rd_db("geoCensor"), error = function(e) list())
  f <- paste0(topic, ".Rd")
  obj <- if (length(rd) && f %in% names(rd)) rd[[f]] else {
    src <- testthat::test_path("..", "..", "man", f)
    if (file.exists(src)) tools::parse_Rd(src) else NULL
  }
  if (is.null(obj)) return("")
  paste(utils::capture.output(tools::Rd2txt(obj, fragment = FALSE)), collapse = " ")
}

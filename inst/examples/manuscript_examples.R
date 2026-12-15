# Installed entry point: source this file, then call run_manuscript_examples().
# No external data or network access is used unless input is supplied.
run_manuscript_examples <- function(out, input = NULL, draws = NULL,
    n_boot = 1000L, include_au = FALSE) {
  if (!is.character(out) || length(out) != 1L || is.na(out) || !nzchar(out))
    stop("out must name a new output directory", call. = FALSE)
  link <- Sys.readlink(out)
  if (file.exists(out) || (!is.na(link) && nzchar(link)))
    stop("Output already exists; choose a new directory", call. = FALSE)
  if (!dir.exists(dirname(out))) stop("Output parent directory must exist", call. = FALSE)
  if (!is.numeric(n_boot) || length(n_boot) != 1L || !is.finite(n_boot) ||
      n_boot < 0 || n_boot != floor(n_boot) || n_boot > .Machine$integer.max)
    stop("n_boot must be a nonnegative whole number", call. = FALSE)
  if (!is.logical(include_au) || length(include_au) != 1L || is.na(include_au))
    stop("include_au must be TRUE or FALSE", call. = FALSE)
  for (path in list(input, draws)) if (!is.null(path)) {
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !file.exists(path) || dir.exists(path)) stop("Input and draws must be existing files", call. = FALSE)
  }
  if (!is.null(draws) && n_boot == 0) stop("Recorded draws require n_boot > 0", call. = FALSE)
  suppressPackageStartupMessages(library(geoCensor))
  needed <- c("spatial_rank_correlations", "censored_band_bounds", "censored_quantile_bounds", "spatial_cell_weights")
  if (!all(needed %in% getNamespaceExports("geoCensor")))
    stop("Install geoCensor 1.3.0 or later and restart R", call. = FALSE)
  e <- new.env(parent = globalenv())
  sys.source(system.file("examples", "s3_ag_associations.R", package = "geoCensor"), e)
  sys.source(system.file("examples", "ag_empirical_bands.R", package = "geoCensor"), e)
  stopifnot(dir.create(out, showWarnings = FALSE))
  record <- list(package_version = as.character(packageVersion("geoCensor")),
    input_md5 = tools::md5sum(as.character(c(input, draws))), simulated = is.null(input),
    n_boot = n_boot, include_au = include_au, run_status = "running", completed_steps = character())
  save_record <- function() saveRDS(record, file.path(out, "batch_provenance.rds"))
  save_record()
  on.exit(if (record$run_status != "complete") {
    record$run_status <- "incomplete"; save_record()
  }, add = TRUE)
  data_arg <- if (is.null(input)) character() else paste0("--input=", normalizePath(input))
  draw_arg <- if (is.null(draws)) character() else paste0("--draws=", normalizePath(draws))
  message("1. Empirical Ag concentration summaries and Figure S2")
  e$run_ag_bands(c(file.path(out, "S2"), data_arg, "--target=Ag"))
  record$completed_steps <- c(record$completed_steps, "S2"); save_record(); invisible(gc())
  message("2. Ag associations and Figure S3")
  e$run_s3(c(file.path(out, "S3"), data_arg, draw_arg,
    paste0("--n-boot=", n_boot), "--target=Ag"))
  record$completed_steps <- c(record$completed_steps, "S3"); save_record(); invisible(gc())
  if (include_au) {
    message("3. Au associations on the same parent frame and Figure SZ")
    e$run_s3(c(file.path(out, "SZ"), data_arg, draw_arg,
      paste0("--n-boot=", n_boot), "--target=Au"))
    record$completed_steps <- c(record$completed_steps, "SZ"); save_record(); invisible(gc())
  }
  record$run_status <- "complete"; save_record()
  writeLines(c("Native R manuscript examples complete.",
    "S2: empirical band/quantile allocation bounds; no fitted distribution or bootstrap.",
    "S3: numerical-pair associations with exploratory conditional whole-cell intervals.",
    if (include_au) "SZ: Au target on the same Ag-selected frame; not an all-archive Au cohort." else "SZ was not requested.",
    "Input/source identifiers, censoring exclusions, weights, cell draws and sessions remain in the run outputs.",
    "Records are not certified independent field sites; source labels are not independent campaigns.",
    "Use a new output directory for another run."), file.path(out, "README.txt"))
  message("Saved results in ", normalizePath(out))
  invisible(record)
}

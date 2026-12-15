#!/usr/bin/env Rscript
# PMF workflow behind the western-states base-metal (Cd-Ag-Zn) factor figures.
# Run with no input for a small simulated example; give the S3 input (the RDS or
# Parquet folder used by s3_ag_associations.R) to reproduce the real analysis.
# Real-data runs require the number of factors `p` to be supplied explicitly;
# choose it for the input data, for example with pmf_cv(). The simulated
# example defaults to 3 factors. Either run can use an explicit factor count.
#
#   source(system.file("examples", "pmf_basemetal_workflow.R", package = "geoCensor"))
#   # Set n_factors after reviewing model selection for your input data.
#   run_pmf_basemetal_workflow("pmf_result", input = "path/to/data.RDS",
#                              p = n_factors, cores = 2)
#
# Steps:
#   1. Build concentration and uncertainty matrices from the S3 cohort and
#      element pairs: Ag plus the elements with at least 99% exact results in
#      every medium, soil and sediment pooled (pmf_inputs()).
#   2. Weight samples by 20 km cell declustering on their pooled locations
#      (spatial_cell_weights()).
#   3. Drop the major elements and tune each element's error fraction until its
#      scaled residuals have unit spread (pmf_tune_uncertainty()).
#   4. Fit p factors from several random starts (pmf()).
#   5. Resample whole 20 km cells to put intervals on every factor's share of
#      every element (pmf_bootstrap()).
#   6. For each focus element (Ag, Pb), pin it to zero in every factor that
#      carries at least 10% of it and record the rise in Q (pmf_constrained()).
#   7. Write tables, maps (pmf_map()), a README, and workflow_objects.rds with
#      the unrounded fit objects, inputs, record IDs, weights, settings and an
#      MD5 fingerprint of the input.

run_pmf_basemetal_workflow <- function(out, input = NULL, p = NULL,
                                       drop = c("Na", "Ca", "Mg", "Al", "K", "Fe"),
                                       min_exact_fraction = 0.99, alpha = 8, tune_rounds = 3L,
                                       n_starts = 4L, n_boot = 100L, focus = c("Ag", "Pb"),
                                       pin_min_share = 10, cell_size = 20000, borders = TRUE,
                                       max_iter = 3000L, seed = 1L, cores = 1L) {
  if (!requireNamespace("geoCensor", quietly = TRUE) ||
      utils::packageVersion("geoCensor") < "1.3.1")
    stop("Install geoCensor 1.3.1 or later and restart R", call. = FALSE)
  # Some older private builds used 1.3.1 before the PMF functions were added.
  required_exports <- c("pmf_inputs", "spatial_cell_weights", "pmf_tune_uncertainty",
                        "pmf", "pmf_bootstrap", "pmf_constrained", "pmf_map")
  missing_exports <- setdiff(required_exports, getNamespaceExports("geoCensor"))
  if (length(missing_exports))
    stop("The loaded geoCensor build is missing required workflow functions: ",
         paste(missing_exports, collapse = ", "),
         ". Install geoCensor 1.3.1 or later with PMF support and restart R", call. = FALSE)
  if (file.exists(out)) stop("Output folder already exists; choose a new one", call. = FALSE)
  partial <- paste0(out, ".partial")
  if (file.exists(partial)) stop("Remove the unfinished folder ", partial, " first", call. = FALSE)
  simulated <- is.null(input)
  if (!simulated && is.null(p))
    stop("For real data, supply p explicitly; choose the factor count for your input data (see pmf_cv())", call. = FALSE)
  p_rule <- if (is.null(p)) "default for the simulated example" else "set by the caller"
  if (is.null(p)) p <- 3L
  if (!is.numeric(p) || length(p) != 1L || p < 1 || p != round(p)) stop("p must be a whole number", call. = FALSE)
  if (!is.numeric(n_boot) || length(n_boot) != 1L || n_boot < 0 || n_boot != round(n_boot))
    stop("n_boot must be 0 or a positive whole number", call. = FALSE)

  # 1. Inputs, read exactly as the S3 workflow reads them.
  s3 <- new.env(parent = globalenv())
  sys.source(system.file("examples", "s3_ag_associations.R", package = "geoCensor"), s3)
  data <- if (is.null(input)) s3$s3_demo_data() else s3$s3_read_input(input)
  cohort <- data$cohort; pairs <- data$pairs
  if (!all(c("record_id", "medium", "x_m", "y_m") %in% names(cohort)))
    stop("cohort needs record_id, medium, x_m and y_m", call. = FALSE)
  media <- sort(unique(as.character(cohort$medium)))
  by_medium <- lapply(media, function(m) {
    z <- geoCensor::pmf_inputs(cohort, pairs, medium = m, min_exact_fraction = min_exact_fraction)
    setdiff(colnames(z$x), "Ag")
  })
  elements <- Reduce(intersect, by_medium)
  inp <- geoCensor::pmf_inputs(cohort, pairs, elements = elements)
  drop <- intersect(drop, colnames(inp$x))
  m_fit <- ncol(inp$x) - length(drop)
  if (p >= m_fit)
    stop(sprintf("p = %d needs more than %d elements, but %d remain after dropping majors; choose a smaller p",
                 p, p, m_fit), call. = FALSE)
  coords <- cohort[match(rownames(inp$x), cohort$record_id), c("record_id", "x_m", "y_m")]

  # 2. Declustering weights on pooled locations: each occupied cell counts once.
  cw <- geoCensor::spatial_cell_weights(data.frame(record_id = coords$record_id, medium = "pooled",
                                                   x_m = coords$x_m, y_m = coords$y_m),
                                        cell_size = cell_size)$weights
  w <- cw$weight[match(coords$record_id, cw$record_id)]

  # 3. Tune uncertainties on the traces-only model (raise only).
  tuning <- geoCensor::pmf_tune_uncertainty(inp, p = p, n_iter = tune_rounds,
                                            subset = if (length(drop)) drop else NULL,
                                            weights = w, alpha = alpha, n_starts = 2L,
                                            max_iter = max_iter, tol = 1e-7, seed = seed, cores = cores)
  tin <- tuning$inputs

  # 4. Final fit.
  fit <- geoCensor::pmf(tin, p = p, weights = w, alpha = alpha, n_starts = n_starts,
                        max_iter = max_iter, tol = 1e-7, seed = seed, cores = cores)
  lab <- apply(fit$percent_of_element, 1, function(v) paste(names(sort(v, TRUE))[1:min(4, length(v))], collapse = "-"))

  # 5. Cell bootstrap.
  boot <- if (n_boot > 0) geoCensor::pmf_bootstrap(tin, fit, coords, cell_size = cell_size, n_boot = n_boot,
                                                   max_iter = max_iter, tol = 1e-6, seed = seed, cores = cores)

  # 6. Rotation checks: pin each focus element out of each factor carrying much of it.
  focus <- intersect(focus, colnames(tin$x))
  rot_rows <- list(); rot <- list()
  for (e in focus) for (k in rownames(fit$profiles)[fit$percent_of_element[, e] >= pin_min_share]) {
    z <- suppressWarnings(geoCensor::pmf_constrained(tin, fit, stats::setNames(list(e), k),
                                                     max_iter = max_iter, tol = 1e-8))
    rot[[paste(e, k)]] <- z
    mv <- z$moved[z$moved$element == e, ]
    gain <- mv$constrained - mv$control; to <- mv$factor[which.max(gain)]
    rot_rows[[paste(e, k)]] <- data.frame(element = e, pinned_in = k, factor_label = lab[[k]],
      share_before = round(fit$percent_of_element[k, e], 1),
      Q_rise_percent = round(z$dQ_percent, 3),
      own_Q_change_percent = round(z$Q_by_element$change_percent[z$Q_by_element$element == e], 1),
      moved_mostly_to = sprintf("%s (%s)", to, lab[[to]]),
      factors_rebuilt_elsewhere = z$relabelled, stringsAsFactors = FALSE)
  }
  rotation <- if (length(rot_rows)) do.call(rbind, rot_rows) else data.frame()
  rownames(rotation) <- NULL

  # 7. Outputs (written to a temporary folder, then renamed).
  dir.create(partial, recursive = TRUE)
  wcsv <- function(x, f) utils::write.csv(x, file.path(partial, f), row.names = FALSE)
  wcsv(data.frame(factor = names(lab), label = unname(lab), round(fit$percent_of_element, 2),
                  check.names = FALSE), "percent_of_element.csv")
  wcsv(data.frame(factor = names(lab), signif(fit$profiles, 5), check.names = FALSE), "profiles.csv")
  wcsv(data.frame(record_id = rownames(fit$contributions), signif(fit$contributions, 5),
                  check.names = FALSE), "contributions.csv")
  wcsv(data.frame(element = names(tin$error_fraction), error_fraction = round(tin$error_fraction, 4),
                  mdl = signif(tin$mdl, 4)), "uncertainty_settings.csv")
  wcsv(tuning$history, "tuning_history.csv")
  wcsv(fit$starts, "fit_starts.csv")
  if (!is.null(boot)) {
    wcsv(transform(boot$summary, factor_label = lab[boot$summary$factor]), "bootstrap_summary.csv")
    wcsv(boot$mapping, "bootstrap_mapping.csv")
  }
  if (nrow(rotation)) wcsv(rotation, "rotation_checks.csv")
  maps <- list(contributions = geoCensor::pmf_map(fit, coords, cell_size = cell_size, borders = borders))
  for (e in focus) maps[[e]] <- geoCensor::pmf_map(fit, coords, value = "element", element = e,
                                                   cell_size = cell_size, borders = borders)
  for (nm in names(maps)) {
    np <- length(unique(maps[[nm]]$data$factor)); nc <- min(4L, np)
    ggplot2::ggsave(file.path(partial, sprintf("map_%s.png", nm)), maps[[nm]]$plot,
                    width = 3.4 * nc + 1.6, height = 3.9 * ceiling(np / nc) + 1, dpi = 120)
  }
  settings <- list(p = p, p_rule = p_rule, drop = drop, min_exact_fraction = min_exact_fraction,
                   alpha = alpha, tune_rounds = tune_rounds, n_starts = n_starts, n_boot = n_boot,
                   focus = focus, pin_min_share = pin_min_share, cell_size = cell_size,
                   max_iter = max_iter, seed = seed, simulated = simulated)
  fingerprint <- if (simulated) NA_character_ else {
    files <- if (dir.exists(input)) sort(list.files(input, recursive = TRUE, full.names = TRUE)) else input
    stats::setNames(unname(tools::md5sum(files)), basename(files))
  }
  saveRDS(list(fit = fit, tuning = tuning, bootstrap = boot, rotation = rotation, rotation_fits = rot,
               inputs = tin, record_id = rownames(tin$x), weights = w, coords = coords,
               settings = settings, input = input, input_md5 = fingerprint,
               geoCensor_version = as.character(utils::packageVersion("geoCensor")),
               created = format(Sys.time(), tz = "UTC", usetz = TRUE)),
          file.path(partial, "workflow_objects.rds"))
  writeLines(c(
    "PMF base-metal workflow (geoCensor inst/examples/pmf_basemetal_workflow.R)",
    if (simulated) "SIMULATED EXAMPLE DATA: not USGS observations." else "Input: as given to run_pmf_basemetal_workflow().",
    sprintf("Samples: %d (%s); elements: %d after dropping %s.", nrow(tin$x),
            paste(sprintf("%s %d", names(table(inp$medium)), as.vector(table(inp$medium))), collapse = ", "),
            ncol(tin$x), if (length(drop)) paste(drop, collapse = ", ") else "none"),
    sprintf("Element rule: Ag plus elements with >= %.0f%% exact results in every medium.", 100 * min_exact_fraction),
    sprintf("Weights: %s km cell declustering on pooled locations.", format(cell_size / 1000)),
    sprintf("Uncertainties: error fractions tuned (%d rounds, raise only); see uncertainty_settings.csv.", tune_rounds),
    sprintf("Fit: %d factors (%s), robust alpha %g, %d starts (%d converged); Q/Qexp %.2f.", p, p_rule,
            alpha, n_starts, sum(fit$starts$converged), fit$Q_ratio),
    "Unrounded fit objects, inputs, record IDs, weights, settings and input fingerprint: workflow_objects.rds.",
    if (!is.null(boot)) sprintf("Bootstrap: %d whole-cell replicates, %d complete.", n_boot, sum(boot$complete)),
    "Rotation checks: rotation_checks.csv (a rise in Q below about 0.5% means the pinned share is not required;",
    "  factors_rebuilt_elsewhere = TRUE means the refit dodged the constraint by rebuilding the factor in another slot).",
    "Factors:", sprintf("  %s: %s", names(lab), lab),
    "Maps show patterns; how much of an element a factor carries can shift between near-equivalent solutions."),
    file.path(partial, "README.txt"))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(partial, "session_info.txt"))
  file.rename(partial, out)
  invisible(list(fit = fit, tuning = tuning, bootstrap = boot, rotation = rotation,
                 rotation_fits = rot, inputs = tin, weights = w, coords = coords, maps = maps))
}

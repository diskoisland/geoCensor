#!/usr/bin/env Rscript
# Native R S3 workflow. No real manuscript data are distributed with the package.

s3_demo_data <- function() {
  pieces <- lapply(c("soil", "sediment"), function(m) {
    i <- seq_len(640L)
    cell <- c(rep(1:20, each = 20), 21:260)
    true_ag <- exp(-2 + .35 * sin(cell / 8) + .2 * cos(i * sqrt(2)) +
                     .7 * (cell <= 20))
    ag <- round(true_ag, 4)
    state <- rep("exact", length(i))
    if (m == "sediment") {
      state[ag < .1] <- "left"
      ag[state == "left"] <- .1
    }
    c <- data.frame(record_id = paste(m, i, sep = "_"), medium = m,
      source = ifelse(cell %% 3 == 0, "Simulated survey A", "Simulated survey B"),
      x_m = ((cell - 1) %% 20) * 26000 + (i %% 5) * 300,
      y_m = floor((cell - 1) / 20) * 26000 + (i %% 7) * 250 +
        if (m == "sediment") 3000 else 0,
      target = ag, target_status = state, stringsAsFactors = FALSE)
    values <- list(Au = .02 * true_ag^.3 * exp(.5 * sin(i * sqrt(11))),
      Cd = .7 * true_ag^.8 * exp(.3 * cos(i)),
      Sb = 1.5 * true_ag^.65 * exp(.4 * sin(i)),
      As = 25 * true_ag^.7 * exp(.4 * cos(i * sqrt(3))),
      Pb = 35 * true_ag^.4 * exp(.7 * sin(i * sqrt(5))),
      Cu = 15 * true_ag^.2 * exp(.8 * cos(i * sqrt(7))))
    p <- do.call(rbind, lapply(names(values), function(e) {
      value <- round(values[[e]], 4)
      st <- ifelse(e == "Cd" & value < .12, "left", "exact")
      value[st == "left"] <- .12
      data.frame(record_id = c$record_id, element = e, value = value,
        status = st, qualifier = ifelse(st == "left", "<", ""),
        method = "Simulated illustration", stringsAsFactors = FALSE)
    }))
    list(cohort = c, pairs = p)
  })
  list(cohort = do.call(rbind, lapply(pieces, `[[`, "cohort")),
    pairs = do.call(rbind, lapply(pieces, `[[`, "pairs")),
    provenance = list(data_kind = "simulated", target = "Ag",
      description = "Deterministic simulated concentrations and projected positions; not USGS observations."))
}

s3_select_target <- function(data, target = NULL) {
  current <- if (is.null(data$provenance$target)) "Ag" else data$provenance$target
  if (is.null(target) || identical(target, current)) return(data)
  if (!is.null(data$provenance$retargeting))
    stop("Start each target change from the original reviewed input", call. = FALSE)
  p <- data$pairs
  rows <- p$element == target
  if (!any(rows)) stop("Requested target is absent from the companion ledger: ", target, call. = FALSE)
  chosen <- p[rows, , drop = FALSE]
  if (anyDuplicated(chosen$record_id)) stop("Target requires unique reviewed record matches", call. = FALSE)
  if (any(p$element == current)) stop("Current target already occurs as a companion; reconcile self-pairs first", call. = FALSE)
  cohort <- data$cohort
  j <- match(cohort$record_id, chosen$record_id)
  # Keep the parent sampling footprint and original source fields unchanged.
  cohort$anchor_target <- cohort$target
  cohort$anchor_target_status <- cohort$target_status
  cohort$target <- chosen$value[j]
  cohort$target_status <- chosen$status[j]
  cohort$target_status[is.na(j)] <- "missing"
  cohort$association_target <- target
  for (name in intersect(c("metal_source_row", "metal_method", "metal_qualifier"), names(chosen)))
    cohort[[paste0("association_target_", name)]] <- chosen[[name]][j]
  former <- p[rep(NA_integer_, nrow(cohort)), , drop = FALSE]
  former$record_id <- cohort$record_id; former$element <- current
  former$value <- cohort$anchor_target; former$status <- cohort$anchor_target_status
  mapping <- c(Ag_source_row = "source_chem_row", state = "state", medium = "medium",
    Ag_kind = "kind", Ag_value_or_bound_mgkg = "value_or_actual_bound_mgkg",
    metal_source_row = "source_chem_row", metal_method = "method", metal_kind = "kind",
    metal_value_or_bound_mgkg = "value_or_actual_bound_mgkg", metal_qualifier = "source_qualifier",
    metal_original_units = "source_units", metal_original_qualified_value = "source_qualified_value",
    metal_original_native_lower_bound = "original_reporting_lower_bound",
    metal_original_native_upper_bound = "original_reporting_upper_bound")
  for (name in intersect(names(mapping), names(former)))
    if (mapping[[name]] %in% names(cohort)) former[[name]] <- cohort[[mapping[[name]]]]
  for (name in intersect(c("candidate_count", "preferred_count"), names(former))) former[[name]] <- 1L
  if ("pair_status" %in% names(former)) former$pair_status <- "selected_unique"
  if ("Ag_context_unambiguous" %in% names(former)) former$Ag_context_unambiguous <- TRUE
  data$cohort <- cohort
  data$pairs <- rbind(p[!rows, , drop = FALSE], former)
  data$provenance$target <- target
  data$provenance$retargeting <- list(from = current, to = target,
    rule = "Unique reviewed companion match; preserve censor/missing states and the unchanged parent geometry/weights. Add former target as companion and remove new-target self pairs.",
    scope = "Target change is conditional on the original source frame; no new archive-wide cohort or duplicate curation is inferred.")
  data
}

# One mapping function is shared by both readers and can be tested without Arrow.
# Every original source column remains in the returned data frames.
s3_map_reviewed_ledger <- function(cohort, pairs, provenance = NULL) {
  if (!is.data.frame(cohort) || !is.data.frame(pairs))
    stop("Reviewed source ledgers must be data frames", call. = FALSE)
  if (!is.null(provenance) && !is.list(provenance))
    stop("Source provenance must be a list", call. = FALSE)
  if (any(c("record_id", "source", "target", "target_status") %in% names(cohort)) ||
      any(c("record_id", "value", "status") %in% names(pairs)))
    stop("Canonical column names already occur in the source ledger; prepare an explicit RDS mapping to preserve them", call. = FALSE)
  required <- c("source_chem_row", "medium", "project_label", "x_m", "y_m",
                "value_or_actual_bound_mgkg", "kind")
  if (!all(required %in% names(cohort)) ||
      !all(c("Ag_source_row", "element", "metal_value_or_bound_mgkg", "metal_kind", "pair_status") %in% names(pairs)))
    stop("Source frames do not have the reviewed S3 ledger schema", call. = FALSE)
  cohort$record_id <- as.character(cohort$source_chem_row)
  cohort$source <- as.character(cohort$project_label)
  cohort$target <- cohort$value_or_actual_bound_mgkg
  decode <- function(k) {
    s <- rep("unresolved", length(k))
    s[!is.na(k) & k == 0] <- "exact"
    s[!is.na(k) & k == 1] <- "left"
    s[!is.na(k) & k == 2] <- "right"
    s
  }
  cohort$target_status <- decode(cohort$kind)
  in_cohort <- as.character(pairs$Ag_source_row) %in% cohort$record_id
  excluded_rows <- sum(!in_cohort)
  pairs <- pairs[in_cohort, , drop = FALSE]
  if ("Ag_context_unambiguous" %in% names(pairs) &&
      anyNA(pairs$Ag_context_unambiguous)) stop("Unresolved Ag context in input ledger", call. = FALSE)
  if ("Ag_context_unambiguous" %in% names(pairs) && !all(pairs$Ag_context_unambiguous))
    stop("Review ambiguous Ag contexts before running this example", call. = FALSE)
  pairs$record_id <- as.character(pairs$Ag_source_row)
  pairs$value <- pairs$metal_value_or_bound_mgkg
  pairs$status <- decode(pairs$metal_kind)
  selected <- !is.na(pairs$pair_status) & pairs$pair_status == "selected_unique"
  pairs$status[!selected] <- "ambiguous"
  if ("candidate_count" %in% names(pairs))
    pairs$status[!selected & !is.na(pairs$candidate_count) & pairs$candidate_count == 0] <- "missing"
  list(format = "canonical", cohort = cohort, pairs = pairs,
    provenance = list(data_kind = "reviewed_source_ledger",
    target = "Ag", excluded_pair_rows_outside_reconciled_cohort = excluded_rows,
    input_scope = "Previously reviewed analytical methods, censoring interpretation and analytical-duplicate reconciliation; these choices are not inferred by this example.",
    original_columns_retained = TRUE, original_provenance = provenance,
    dataset_citation = provenance$dataset_citation,
    dataset_citation_short = provenance$dataset_citation_short))
}

s3_read_input <- function(path) {
  if (!dir.exists(path)) {
    x <- readRDS(path)
    if (!is.list(x) || !all(c("cohort", "pairs") %in% names(x)))
      stop("Input RDS must contain cohort and pairs", call. = FALSE)
    if (identical(x$format, "reviewed_source_ledger"))
      return(s3_map_reviewed_ledger(x$cohort, x$pairs, x$provenance))
    if (!is.null(x$format) && !identical(x$format, "canonical"))
      stop("RDS format must be canonical or reviewed_source_ledger", call. = FALSE)
    return(x)
  }
  if (!requireNamespace("arrow", quietly = TRUE))
    stop("Install the optional arrow package to read Parquet; an RDS input needs no arrow", call. = FALSE)
  f <- file.path(path, "COMMON_AG_COHORT_AND_20KM_WEIGHTS.parquet")
  p <- file.path(path, "ALL_CONCENTRATIONS_ELEMENT_PAIRS.parquet")
  if (!all(file.exists(c(f, p))))
    stop("Copy both documented S3 Parquet files into one input directory", call. = FALSE)
  s3_map_reviewed_ledger(as.data.frame(arrow::read_parquet(f)),
                       as.data.frame(arrow::read_parquet(p)))
}

s3_reference_weight_check <- function(cohort, calculated,
    reference_column = "weight_20km_common_medium", tolerance = 1e-12) {
  check <- list(status = "not_run", reason = "reference_column_absent",
    reference_column = reference_column, tolerance = tolerance,
    n_records = nrow(cohort), n_compared = 0L,
    max_abs_difference = NA_real_, max_abs_difference_by_medium = NULL)
  if (!reference_column %in% names(cohort)) return(check)
  check$status <- "failed"
  reference <- cohort[[reference_column]]
  if (!is.numeric(reference) || any(!is.finite(reference)) || any(reference < 0)) {
    check$reason <- "reference_not_finite_nonnegative_numeric"
    return(check)
  }
  required <- c("record_id", "weight")
  if (!is.data.frame(calculated) || !all(required %in% names(calculated)) ||
      !is.numeric(calculated$weight) || any(!is.finite(calculated$weight)) ||
      any(calculated$weight < 0) || anyNA(calculated$record_id) ||
      anyDuplicated(calculated$record_id) ||
      nrow(calculated) != nrow(cohort)) {
    check$reason <- "calculated_weights_or_identifiers_invalid"
    return(check)
  }
  j <- match(as.character(cohort$record_id), as.character(calculated$record_id))
  if (anyNA(j)) {
    check$reason <- "reference_and_calculated_identifiers_do_not_match"
    return(check)
  }
  difference <- abs(reference - calculated$weight[j])
  check$n_compared <- length(difference)
  check$max_abs_difference <- max(difference)
  check$max_abs_difference_by_medium <- tapply(difference, cohort$medium, max)
  check$status <- if (check$max_abs_difference <= tolerance) "passed" else "failed"
  check$reason <- if (check$status == "passed") "within_tolerance" else "difference_exceeds_tolerance"
  check
}

s3_weight_check_text <- function(check) {
  paste0("Reference weight check: ", check$status, " (", check$reason,
    if (is.finite(check$max_abs_difference)) paste0("; max absolute difference ",
      format(check$max_abs_difference, scientific = TRUE), "; tolerance ",
      format(check$tolerance, scientific = TRUE)) else "", ").")
}

s3_source_label_policy <- function(cohort, min_sources) {
  nure <- c("RTX TAA NURE Reanalysis", "TAA NURE Reanalysis")
  labels <- unique(as.character(cohort$source))
  shared <- all(nure %in% labels)
  note <- "The source gate counts recorded project/source labels, not independently verified campaigns or archives."
  if (shared) note <- paste(note,
    "RTX TAA NURE Reanalysis and TAA NURE Reanalysis are reanalysis labels for the same NURE archive and count separately under this reporting convention; the gate mainly excludes source-restricted element rows in this cohort.")
  list(minimum_recorded_labels = min_sources, counting_unit = "recorded_source_label",
    independent_campaigns_assessed = FALSE, shared_NURE_archive_labels_present = shared,
    shared_archive_labels = if (shared) nure else character(), note = note)
}

s3_display_policy <- function(result) {
  z <- result$coefficients
  soil <- z$element[z$medium == "soil" & z$display_supported]
  sediment <- z$element[z$medium == "sediment" & z$display_supported]
  list(rule = "Element must meet reporting gates in both soil and sediment to appear in either panel.",
    plot_elements = intersect(soil, sediment),
    supported_in_only_one_medium = setdiff(union(soil, sediment), intersect(soil, sediment)),
    coefficients_retained_for_all_elements_and_media = TRUE)
}

s3_figure_text <- function(result, label, target_label, display, source_policy, figure_id = "S3") {
  settings <- result$settings
  km <- format(settings$cell_size / 1000, scientific = FALSE, trim = TRUE)
  n <- length(display$plot_elements)
  nparts <- max(1L, ceiling(n / 25L))
  panel <- function(k) paste(letters[seq.int(k, 2L * nparts, by = 2L)], collapse = ",")
  count <- function(m) format(sum(result$weights$medium == m), big.mark = ",", trim = TRUE)
  has_interval <- any(is.finite(result$intervals$lower_95) &
    result$intervals$element %in% display$plot_elements)
  interval_text <- if (has_interval) paste0("Whiskers show exploratory pointwise 95% ",
    if (settings$bootstrap_origin == "random") "random-origin" else "fixed-origin",
    " whole-cell bootstrap intervals (", settings$n_boot,
    " resamples; fixed point weights).") else "No bootstrap intervals are shown where unavailable."
  caption <- paste0("Figure ", figure_id, ". ", target_label, " associations in ", label, ": soil (",
    panel(1L), "; ", count("soil"), " records) and sediment (", panel(2L), "; ",
    count("sediment"), " records). Bars show unweighted Spearman r_s; black dots show ",
    km, " km weighted correlations of ordinary average ranks. ", interval_text,
    " Only elements meeting the reporting gates in both soil and sediment are displayed; recorded source labels do not establish independent campaigns.",
    " Cens. (%) is companion censoring among matched numerical/censored results with numerical ",
    target_label, "; censored pairs are excluded without substitution. ",
    "\u2020 marks companion censoring above 50%. Interval coverage is uncalibrated.")
  methods <- c(paste("Figure", figure_id, "full statistical and display methods"), label,
    paste0("Common weights: ", km, " km cells; ", nrow(settings$grid_origins),
      " explicit grid origins; weights normalized within available positive numerical pairs."),
    "Ordinary ranks use average ties. The weighted statistic is the weighted Pearson correlation of those ordinary ranks.",
    paste0("Reporting gates: at least ", settings$min_pairs, " numerical pairs, ",
      settings$min_sources, " recorded source labels, and two distinct values per variable."),
    display$rule, source_policy$note,
    paste0("Coefficient tables retain rows omitted from the figure; Figure_", figure_id, "_display_policy.rds records the plotted and one-medium-only element sets."),
    paste0("Bootstrap: ", settings$bootstrap_origin, " origin mode; ", settings$n_boot,
      " resamples; a random origin is uniform over the weighting-origin set when random mode is selected."),
    "Resample C occupied parent-cohort cells with replacement and equal probability; retain all selected-cell records and multiplicities. The parent footprint is not redefined per element.",
    "Keep the common point weights fixed, multiply them by cell multiplicities and renormalize within each available pair set. Recompute ordinary ranks in each resample. Reuse cell draws across elements within medium.",
    paste0("Intervals: type-7 2.5th/97.5th replicate percentiles, requiring at least ",
      settings$min_cells, " occupied pair-support cells on every allowed bootstrap origin and ",
      settings$min_valid_boot, " finite replicates. Missing intervals retain their interval_status."),
    "Cens. (%) = 100 Nc/(n+Nc), conditional on a positive numerical target and an interpretable matched numerical or censored companion. Missing/ambiguous companions, unresolved bounds and censored targets are excluded from that denominator and reported separately.",
    "No censor substitution, concentration cutoff, distribution fit or analytical-repeat averaging is performed. Input records do not certify independent field sites.",
    "These pointwise intervals combine conditional cell-resampling and selected-origin variation. Population coverage remains uncalibrated; no tests against zero or causal source attribution are supplied.")
  list(caption = caption, methods = methods,
    weighted_legend = paste0(km, " km weighted", if (has_interval) " + 95% interval" else " (no interval)"),
    negative_legend = "Unweighted (\u2212)", panel_titles = c(soil = "Soil", sediment = "Sediment"))
}

s3_plot <- function(result, out, label, target_label = "Ag", source_policy = NULL, figure_id = "S3") {
  if (!is.character(figure_id) || length(figure_id) != 1L || is.na(figure_id) ||
      !grepl("^[A-Z][A-Za-z0-9]{0,20}$", figure_id)) stop("Invalid figure label", call. = FALSE)
  prefix <- paste0("Figure_", figure_id)
  z <- merge(result$coefficients, result$intervals, by = c("element", "medium"), sort = FALSE)
  media <- c("soil", "sediment")
  display <- s3_display_policy(result)
  if (is.null(source_policy)) source_policy <- list(note =
    "Recorded source labels do not establish independent campaigns; archive independence has not been assessed.")
  figure_text <- s3_figure_text(result, label, target_label, display, source_policy, figure_id)
  saveRDS(display, file.path(out, paste0(prefix, "_display_policy.rds")))
  writeLines(figure_text$caption, file.path(out, paste0(prefix, "_caption.txt")))
  writeLines(figure_text$methods, file.path(out, paste0(prefix, "_methods.txt")))
  supported <- display$plot_elements
  if (!length(supported)) {
    writeLines("No element satisfies the display gates in both media; see coefficients.csv.",
               file.path(out, "figure_unavailable.txt"))
    return(invisible(NULL))
  }
  soil <- z[z$medium == "soil" & z$element %in% supported, ]
  elements <- soil$element[order(-soil$weighted_rs, soil$element)]
  parts <- split(elements, ceiling(seq_along(elements) / 25))
  positive <- "#C96B5F"; negative <- "#6599B1"
  fmtc <- function(x) ifelse(is.na(x), "NA", ifelse(x == 0, "0",
    ifelse(x < .005, "<0.01", sprintf("%.2f", x))))
  draw <- function(es, part) {
    old <- par(mfrow = c(1, 2), mar = c(3.3, 2.2, 2.5, .4),
      oma = c(.2, .1, 3.1, .1), family = "sans", cex = .82, xaxs = "i", yaxs = "i")
    on.exit(par(old))
    for (k in seq_along(media)) {
      m <- media[k]
      q <- z[z$medium == m, ]; q <- q[match(es, q$element), ]
      ys <- rev(seq_along(es)); n <- length(es)
      plot.new(); plot.window(c(-1, 2.15), c(.35, n + 1.85))
      for (v in seq(-1, 1, .5)) segments(v, .5, v, n + .5,
        col = if (v == 0) "#9A9A9A" else "#E8E8E8", lwd = .7)
      for (j in seq_along(es)) {
        v <- q$unweighted_rs[j]
        rect(min(0, v), ys[j] - .30, max(0, v), ys[j] + .30,
             col = if (v >= 0) positive else negative, border = NA)
        if (is.finite(q$lower_95[j]) && is.finite(q$upper_95[j])) {
          segments(q$lower_95[j], ys[j], q$upper_95[j], ys[j], lwd = .8)
          segments(c(q$lower_95[j], q$upper_95[j]), ys[j] - .1,
                   c(q$lower_95[j], q$upper_95[j]), ys[j] + .1, lwd = .75)
        }
        points(q$weighted_rs[j], ys[j], pch = 19, cex = .57)
        text(1.50, ys[j], format(q$n_pairs[j], big.mark = ",", trim = TRUE), adj = 1, cex = .80)
        text(2.15, ys[j], fmtc(q$companion_censored_percent[j]), adj = 1, cex = .79)
      }
      labs <- ifelse(q$companion_censored_percent > 50, paste0(es, "\u2020"), es)
      text(-1.07, ys, labs, adj = 1, xpd = NA, cex = .92)
      header <- n + .95
      text(c(1.50, 2.15), header, c("Pairs (n)", "Cens. (%)"), adj = 1, cex = .80, font = 2)
      segments(-1, .5, 1, .5, lwd = .7)
      axis(1, at = seq(-1, 1, .5), pos = .5, tck = -.015, cex.axis = .85, lwd = 0, lwd.ticks = .7)
      mtext(bquote("Rank correlation with " * .(target_label) * " (" * r[s] * ")"),
            side = 1, line = 2.1, cex = .8, at = 0)
      records <- sum(result$weights$medium == m)
      panel <- letters[(part - 1L) * 2L + k]
      title(main = paste(panel, figure_text$panel_titles[[m]], paste0("(", format(records, big.mark = ","), " records)")),
            adj = 0, line = 1, cex.main = 1.02)
    }
    par(oma = c(0, 0, 0, 0), fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), new = TRUE)
    plot.new(); plot.window(c(0, 1), c(0, 1))
    ly <- .95
    rect(.075, ly - .008, .093, ly + .008, col = positive, border = NA)
    text(.102, ly, "Unweighted (+)", adj = 0, cex = .82)
    rect(.338, ly - .008, .356, ly + .008, col = negative, border = NA)
    text(.365, ly, expression("Unweighted (" * symbol("-") * ")"), adj = 0, cex = .82)
    segments(.600, ly, .645, ly); points(.6225, ly, pch = 19, cex = .57)
    text(.660, ly, figure_text$weighted_legend, adj = 0, cex = .82)
    if (identical(label, "Simulated demonstration data"))
      text(.5, .98, "Simulated data", font = 2, cex = .75)
  }
  for (part in seq_along(parts)) {
    stem <- file.path(out, paste0(prefix, "_part", part))
    height <- if (length(parts[[part]]) <= 10L) 4 else 5.85
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(paste0(stem, ".png"), width = 7.2, height = height,
                    units = "in", res = 600, background = "white")
    } else grDevices::png(paste0(stem, ".png"), width = 7.2, height = height,
                            units = "in", res = 300)
    tryCatch(draw(parts[[part]], part), finally = grDevices::dev.off())
    if (capabilities("cairo")) grDevices::cairo_pdf(paste0(stem, ".pdf"), width = 7.2,
      height = height, family = "sans") else
      grDevices::pdf(paste0(stem, ".pdf"), width = 7.2, height = height, encoding = "WinAnsi.enc")
    tryCatch(draw(parts[[part]], part), finally = grDevices::dev.off())
    if (capabilities("cairo")) {
      grDevices::svg(paste0(stem, ".svg"), width = 7.2, height = height)
      tryCatch(draw(parts[[part]], part), finally = grDevices::dev.off())
    }
  }
}

run_s3 <- function(args) {
  usage <- paste("Usage: Rscript s3_ag_associations.R new_output_dir",
    "  [--input=reviewed_inputs.rds_OR_parquet_directory] [--draws=saved_cell_draws.rds]",
    "  [--n-boot=1000] [--seed=20261118] [--origin=random|fixed] [--fixed-origin=1]",
    "  [--target=Ag|Au|another_reviewed_companion] [--figure=S3]",
    "With no input, runs a deterministic simulated example; no real manuscript data are installed.",
    "Canonical RDS: list(cohort, pairs, provenance). Raw reviewed ledgers additionally set format='reviewed_source_ledger'.",
    "Parquet input needs optional arrow and the two documented reviewed S3 ledger files.",
    "Supplied cell draws reproduce a recorded run; the same numeric seed alone does not reproduce another language's RNG.", sep = "\n")
  if (identical(args, "--help")) { cat(usage, "\n"); return(invisible(NULL)) }
  options <- list(input = NULL, draws = NULL, `n-boot` = 1000L, seed = 20261118L,
                  origin = "random", `fixed-origin` = 1L, target = NULL, figure = NULL)
  positional <- seen <- character()
  for (arg in args) {
    if (!startsWith(arg, "--")) { positional <- c(positional, arg); next }
    token <- regmatches(arg, regexec("^--([^=]+)=(.+)$", arg))[[1]]
    if (length(token) != 3L || !token[2] %in% names(options) || token[2] %in% seen)
      stop(usage, call. = FALSE)
    seen <- c(seen, token[2]); options[[token[2]]] <- token[3]
  }
  if (length(positional) != 1L) stop(usage, call. = FALSE)
  integer_option <- function(x, name, minimum) {
    if (!grepl("^[0-9]+$", as.character(x))) stop(name, " must be a whole number", call. = FALSE)
    value <- as.numeric(x)
    if (!is.finite(value) || value < minimum || value > .Machine$integer.max)
      stop(name, " is out of range", call. = FALSE)
    as.integer(value)
  }
  options$`n-boot` <- integer_option(options$`n-boot`, "n-boot", 0)
  options$seed <- integer_option(options$seed, "seed", 0)
  options$`fixed-origin` <- integer_option(options$`fixed-origin`, "fixed-origin", 1)
  if (!options$origin %in% c("random", "fixed")) stop("origin must be random or fixed", call. = FALSE)
  out <- positional[1]
  check_output <- function() {
    link <- Sys.readlink(out)
    if (file.exists(out) || (!is.na(link) && nzchar(link))) stop("Output already exists; choose a new directory", call. = FALSE)
    if (!dir.exists(dirname(out))) stop("Output parent directory must exist", call. = FALSE)
  }
  check_output()
  suppressPackageStartupMessages(library(geoCensor))
  if (!all(c("weighted_rank_correlation", "spatial_rank_correlations") %in% getNamespaceExports("geoCensor")))
    stop("Install a geoCensor build containing the native spatial-rank workflow and restart R", call. = FALSE)
  package_dir <- find.package("geoCensor")
  implementation <- file.path(package_dir, c("NAMESPACE", "R/geoCensor.rdb",
    "R/geoCensor.rdx", "examples/s3_ag_associations.R"))
  implementation <- implementation[file.exists(implementation)]
  code_before <- tools::md5sum(implementation)
  files <- if (is.null(options$input)) character() else if (dir.exists(options$input))
    file.path(options$input, c("COMMON_AG_COHORT_AND_20KM_WEIGHTS.parquet", "ALL_CONCENTRATIONS_ELEMENT_PAIRS.parquet")) else options$input
  if (!is.null(options$draws)) files <- c(files, options$draws)
  if (length(files) && any(!file.exists(files) | dir.exists(files))) stop("Input files are missing", call. = FALSE)
  before <- tools::md5sum(files)
  data <- if (is.null(options$input)) s3_demo_data() else s3_read_input(options$input)
  data <- s3_select_target(data, options$target)
  target_label <- if (is.null(data$provenance$target)) "Ag" else as.character(data$provenance$target)[1]
  figure_id <- if (!is.null(options$figure)) options$figure else if (target_label == "Au") "SZ" else "S3"
  if (!grepl("^[A-Z][A-Za-z0-9]{0,20}$", figure_id)) stop("Invalid figure label", call. = FALSE)
  if (!setequal(unique(data$cohort$medium), c("soil", "sediment")))
    stop("This S3 example expects both soil and sediment; the package API also accepts other media", call. = FALSE)
  draws <- if (is.null(options$draws)) NULL else readRDS(options$draws)
  result <- spatial_rank_correlations(data$cohort, data$pairs,
    n_boot = options$`n-boot`, seed = options$seed, bootstrap_origin = options$origin,
    fixed_origin = options$`fixed-origin`, cell_draws = draws, progress = TRUE)
  if (!identical(before, tools::md5sum(files))) stop("Input files changed during analysis", call. = FALSE)
  if (!identical(code_before, tools::md5sum(implementation)))
    stop("Installed implementation changed during analysis; rerun with a stable build", call. = FALSE)
  weight_check <- s3_reference_weight_check(data$cohort, result$weights)
  weight_text <- s3_weight_check_text(weight_check)
  message(weight_text)
  source_policy <- s3_source_label_policy(data$cohort, result$settings$min_sources)
  if (source_policy$shared_NURE_archive_labels_present) message(source_policy$note)
  provenance <- list(package_version = as.character(utils::packageVersion("geoCensor")),
    target = target_label, figure = figure_id,
    inputs = if (length(files)) normalizePath(files) else character(), input_md5 = before,
    data_provenance = data$provenance, settings = result$settings,
    installed_implementation_md5 = code_before,
    example_is_simulated = is.null(options$input) || identical(data$provenance$data_kind, "simulated"),
    reference_weight_check = weight_check, source_label_rule = source_policy,
    figure_display_policy = s3_display_policy(result),
    full_input_frames_preserved = "inputs.rds", script_language = "R only",
    run_status = if (weight_check$status == "failed") "failed_reference_weight_check" else "writing_outputs")
  check_output()
  if (!dir.create(out, showWarnings = FALSE)) stop("Could not create new output directory", call. = FALSE)
  saveRDS(provenance, file.path(out, "provenance.rds"))
  writeLines(weight_text, file.path(out, "weight_check.txt"))
  if (weight_check$status == "failed") {
    writeLines("Run stopped at the reference-weight check. This directory contains an audit record, not accepted analysis results.",
               file.path(out, "README.txt"))
    stop("Reference weight check failed; audit saved in ", file.path(out, "provenance.rds"), call. = FALSE)
  }
  saveRDS(result, file.path(out, "analysis.rds"))
  saveRDS(result$cell_draws, file.path(out, "cell_draws.rds"))
  saveRDS(data, file.path(out, "inputs.rds"))
  for (name in c("coefficients", "intervals", "bootstrap_coefficients", "weights", "source_counts", "origin_audit"))
    if (ncol(result[[name]])) utils::write.csv(result[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "NA")
  simulated <- provenance$example_is_simulated
  support <- unique(result$coefficients[c("medium", "parent_medium_records", "target_censored_records", "target_other_excluded")])
  support$target_numerical_records <- support$parent_medium_records - support$target_censored_records - support$target_other_excluded
  utils::write.csv(support, file.path(out, "target_support.csv"), row.names = FALSE)
  s3_plot(result, out, if (simulated) "Simulated demonstration data" else "the supplied archive cohort",
          target_label, source_policy, figure_id)
  cat("\nTarget support is recorded in target_support.csv; censored and unavailable target results remain outside numerical-pair correlations.\n",
      file = file.path(out, paste0("Figure_", figure_id, "_methods.txt")), append = TRUE)
  if (!is.null(data$provenance$dataset_citation)) {
    writeLines(data$provenance$dataset_citation, file.path(out, "data_sources.txt"))
    cat("\nData source: ", data$provenance$dataset_citation, "\n", sep = "",
        file = file.path(out, paste0("Figure_", figure_id, "_methods.txt")), append = TRUE)
  }
  if (!is.null(data$provenance$dataset_citation_short))
    cat("\nSource: ", data$provenance$dataset_citation_short, "\n", sep = "",
        file = file.path(out, paste0("Figure_", figure_id, "_caption.txt")), append = TRUE)
  provenance$run_status <- "complete"
  saveRDS(provenance, file.path(out, "provenance.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
  writeLines(c(if (simulated) "Simulated S3 demonstration; not USGS observations." else "Supplied S3 cohort; retain its original method and duplicate eligibility documentation.",
    "Analysis and plotting use native R. No Python, network access or new source downloads are required.",
    "inputs.rds retains all supplied source columns and censoring bounds; no numerical substitution or analytical averaging.",
    "cell_draws.rds records origins, keys and all cell multiplicities for exact replay.",
    "Fresh native R draws can differ from draws generated in another language with the same numeric seed.",
    "coefficients.csv retains unsupported elements and explicit reasons; intervals.csv records unavailable intervals.",
    weight_text,
    "Reference-weight checks depend on column availability, not RDS versus Parquet format; a missing reference is reported as not_run.",
    paste0("Figure_", figure_id, "_caption.txt is the short caption; Figure_", figure_id, "_methods.txt holds the full methods and source caveats."),
    "The figure displays only elements passing in both media; all coefficient rows remain in the tables.",
    source_policy$note,
    "No no-data value is converted into zero. Intervals remain experimental and conditional; no population coverage validation or source attribution.",
    "Real datasets are supplied separately; retain their source curation, version and data licensing."),
    file.path(out, "README.txt"))
  outputs <- list.files(out, full.names = TRUE)
  utils::write.csv(data.frame(file = basename(outputs), bytes = file.info(outputs)$size,
    md5 = unname(tools::md5sum(outputs))), file.path(out, "output_manifest.csv"), row.names = FALSE)
  print(result)
  invisible(result)
}

if (sys.nframe() == 0L) run_s3(commandArgs(trailingOnly = TRUE))

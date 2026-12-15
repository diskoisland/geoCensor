#!/usr/bin/env Rscript
# Log-ratio (clr) sensitivity check for the S3 Ag associations.
# Source this file, then call run_s3_clr_sensitivity(). Nothing starts
# automatically. No real manuscript data are distributed with the package.

#' Compare S3-style Ag associations with log-ratio and robust versions
#'
#' Rank correlations of raw concentrations share a common dilution (closure)
#' component. This repeats the Ag associations in log-ratio coordinates,
#' classically and robustly, for one fixed set of elements per medium. The
#' main columns use symmetric balances (Kynclova, Hron and Filzmoser 2017):
#' for each element, one coordinate expresses Ag and one expresses the element,
#' each relative to the other parts. Correlations of clr values are also given;
#' with many parts they differ only slightly.
#'
#' @param out New output folder (must not exist yet).
#' @param input Path to the S3 input (an RDS with `cohort` and `pairs`, or a
#'   Parquet folder; see s3_ag_associations.R). `NULL` uses the simulated
#'   S3 demonstration data.
#' @param min_exact_fraction Elements are kept in a medium when at least this
#'   share of their results are exact. Fixed before any analysis. Default 0.99.
#' @param s3_coefficients Optional path to an S3 `coefficients.csv`; its
#'   unweighted and weighted coefficients are added for comparison.
#' @param alpha,seed Passed to geoCensor::pca_coda() for the robust fit.
#' @return Invisibly, the four analysis tables written. Separate
#'   `analysis_audit.rds`, `cohort_audit.csv` and `included_records.csv` files
#'   record input fingerprints, settings, omitted counts and analysed IDs.
# Log-contrast vectors (zero sum, unit length) of the two symmetric balances
# for parts i and j of a D-part composition (Kynclova et al. 2017, Eqs. 7-13).
# Each is the unit bisector of "part vs all others" and "part vs all others
# except the partner".
symmetric_balance_contrasts <- function(D, i, j) {
  if (D < 3L || i == j) stop("Need at least three parts and two different parts", call. = FALSE)
  one <- function(a, b) {
    v1 <- rep(-sqrt((D - 1) / D) / (D - 1), D); v1[a] <- sqrt((D - 1) / D)
    v2 <- rep(-sqrt((D - 2) / (D - 1)) / (D - 2), D); v2[a] <- sqrt((D - 2) / (D - 1)); v2[b] <- 0
    s <- v1 + v2
    s / sqrt(sum(s^2))
  }
  cbind(one(i, j), one(j, i))
}

# Ag against each other part on symmetric balances: Spearman on the balance
# values, plus the robust correlation implied by a robust clr covariance
# fitted to the full composition. MCD is invariant under an invertible change
# of the full ilr basis; a separate two-dimensional MCD fit need not agree.
symmetric_balance_cor <- function(x, target, clr_cov) {
  lx <- log(x); D <- ncol(x); t <- match(target, colnames(x))
  do.call(rbind, lapply(setdiff(seq_len(D), t), function(j) {
    V <- symmetric_balance_contrasts(D, t, j); z <- lx %*% V; S <- t(V) %*% clr_cov %*% V
    data.frame(element = colnames(x)[j],
               sym_spearman = stats::cor(z[, 1], z[, 2], method = "spearman"),
               sym_robust = S[1, 2] / sqrt(S[1, 1] * S[2, 2]))
  }))
}

run_s3_clr_sensitivity <- function(out, input = NULL, min_exact_fraction = 0.99,
                                   s3_coefficients = NULL, alpha = 0.75, seed = 1L) {
  if (!requireNamespace("geoCensor", quietly = TRUE) ||
      utils::packageVersion("geoCensor") < "1.3.1")
    stop("Install geoCensor 1.3.1 or later and restart R", call. = FALSE)
  if (!requireNamespace("robustbase", quietly = TRUE))
    stop("Install the robustbase package for the robust fit", call. = FALSE)
  if (file.exists(out)) stop("Output folder already exists; choose a new one", call. = FALSE)
  if (!is.numeric(min_exact_fraction) || length(min_exact_fraction) != 1L ||
      !is.finite(min_exact_fraction) || min_exact_fraction <= 0 || min_exact_fraction > 1)
    stop("min_exact_fraction must be in (0, 1]", call. = FALSE)

  # Fingerprint the files actually read, rather than an unrelated directory
  # listing. Recheck before writing so the audit describes the analysed input.
  fingerprint_inputs <- function() {
    paths <- if (is.null(input)) character() else if (dir.exists(input))
      file.path(input, c("COMMON_AG_COHORT_AND_20KM_WEIGHTS.parquet",
                         "ALL_CONCENTRATIONS_ELEMENT_PAIRS.parquet")) else input
    roles <- rep("analysis_input", length(paths))
    if (!is.null(s3_coefficients)) {
      paths <- c(paths, s3_coefficients); roles <- c(roles, "s3_coefficients")
    }
    if (!length(paths)) return(data.frame(role = character(), path = character(),
                                          bytes = numeric(), md5 = character()))
    paths <- normalizePath(paths, mustWork = TRUE)
    info <- file.info(paths)
    if (any(info$isdir)) stop("Input fingerprints require files", call. = FALSE)
    hashes <- unname(tools::md5sum(paths))
    if (anyNA(hashes)) stop("Could not fingerprint every input file", call. = FALSE)
    data.frame(role = roles, path = paths, bytes = info$size, md5 = hashes,
               stringsAsFactors = FALSE)
  }
  input_fingerprints <- fingerprint_inputs()

  # Read input exactly as the S3 workflow does.
  s3 <- new.env(parent = globalenv())
  sys.source(system.file("examples", "s3_ag_associations.R", package = "geoCensor"), s3)
  data <- if (is.null(input)) s3$s3_demo_data() else s3$s3_read_input(input)
  cohort <- data$cohort; pairs <- data$pairs
  simulated <- is.null(input)
  if (!is.data.frame(cohort) ||
      !all(c("record_id", "medium", "target", "target_status") %in% names(cohort)) ||
      !is.data.frame(pairs) ||
      !all(c("record_id", "element", "value", "status") %in% names(pairs)))
    stop("Input needs cohort and pairs with the canonical S3 columns", call. = FALSE)
  valid_labels <- function(x) !anyNA(x) && all(nzchar(trimws(as.character(x))))
  if (!valid_labels(cohort$record_id) ||
      anyDuplicated(trimws(as.character(cohort$record_id))))
    stop("cohort record_id values must be unique, non-missing and non-blank", call. = FALSE)
  if (!valid_labels(cohort$medium))
    stop("cohort medium values must be non-missing and non-blank", call. = FALSE)
  if (!valid_labels(pairs$record_id) || !valid_labels(pairs$element))
    stop("pairs record_id and element values must be non-missing and non-blank", call. = FALSE)
  if (any(!as.character(pairs$record_id) %in% as.character(cohort$record_id)))
    stop("Every pairs record_id must belong to cohort", call. = FALSE)
  pair_keys <- data.frame(record_id = trimws(as.character(pairs$record_id)),
                           element = trimws(as.character(pairs$element)))
  if (anyDuplicated(pair_keys))
    stop("Repeated record/element results; select one per sample first", call. = FALSE)

  # Nondetects at half the reporting limit, over-range values at the limit.
  # Count substitutions before and after complete-row filtering.
  value_of <- function(v, s) ifelse(s == "exact", v, ifelse(s == "left", 0.5 * v,
                                    ifelse(s == "right", v, NA_real_)))
  coef_rows <- list(); load_rows <- list(); expl_rows <- list(); rule_rows <- list()
  audit_rows <- list(); included_rows <- list()
  rng_state_before_fits <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  for (medium in sort(unique(cohort$medium))) {
    coh <- cohort[cohort$medium == medium, ]
    pr <- pairs[pairs$record_id %in% coh$record_id, ]
    frac <- tapply(pr$status == "exact", pr$element, mean)
    keep <- sort(names(frac)[frac >= min_exact_fraction])
    rule_rows[[medium]] <- data.frame(medium = medium, element = names(frac),
      exact_fraction = as.numeric(frac), included = names(frac) %in% keep)
    if (length(keep) < 2L) {
      audit_rows[[medium]] <- data.frame(medium = medium, input_records = nrow(coh),
        analysed_records = 0L, omitted_records = nrow(coh), selected_parts = length(keep) + 1L,
        input_substituted_values = NA_integer_, substituted_values = 0L,
        omitted_substituted_values = NA_integer_, status = "fewer_than_two_companions")
      warning(sprintf("%s: fewer than two elements pass the rule; skipped", medium)); next
    }
    pr <- pr[pr$element %in% keep, ]
    dup <- duplicated(pr[, c("record_id", "element")])
    if (any(dup)) stop(sprintf("%s: repeated record/element results; select one per sample first", medium), call. = FALSE)
    wide <- matrix(NA_real_, nrow(coh), length(keep), dimnames = list(coh$record_id, keep))
    wide[cbind(match(pr$record_id, coh$record_id), match(pr$element, keep))] <- value_of(pr$value, pr$status)
    m <- cbind(Ag = value_of(coh$target, coh$target_status), wide)
    input_n_sub <- sum(pr$status %in% c("left", "right")) + sum(coh$target_status %in% c("left", "right"))
    ok <- stats::complete.cases(m) & apply(m > 0, 1, all)
    m <- m[ok, , drop = FALSE]
    retained_pair <- pr$record_id %in% coh$record_id[ok]
    n_sub <- sum(pr$status[retained_pair] %in% c("left", "right")) +
      sum(coh$target_status[ok] %in% c("left", "right"))
    included_rows[[medium]] <- data.frame(medium = medium,
                                           record_id = as.character(coh$record_id[ok]))
    audit_rows[[medium]] <- data.frame(medium = medium, input_records = nrow(coh),
      analysed_records = nrow(m), omitted_records = sum(!ok), selected_parts = ncol(m),
      input_substituted_values = input_n_sub, substituted_values = n_sub,
      omitted_substituted_values = input_n_sub - n_sub, status = "analysed")

    rob <- geoCensor::pca_coda(m, method = "robust", alpha = alpha, seed = seed)
    cla <- geoCensor::pca_coda(m, method = "classical")
    clr_cov <- function(f) f$loadings %*% diag(f$eigenvalues, length(f$eigenvalues)) %*% t(f$loadings)
    implied <- function(C) C["Ag", ] / sqrt(C["Ag", "Ag"] * diag(C))
    clr <- log(m) - rowMeans(log(m))
    el <- setdiff(keep, "Ag")
    sym <- symmetric_balance_cor(m, "Ag", clr_cov(rob))
    sym <- sym[match(el, sym$element), ]
    coef_rows[[medium]] <- data.frame(medium = medium, element = el, n_samples = nrow(m),
      raw_spearman = stats::cor(m, method = "spearman")["Ag", el],
      sym_spearman = sym$sym_spearman, sym_robust = sym$sym_robust,
      clr_spearman = stats::cor(clr, method = "spearman")["Ag", el],
      clr_classical = implied(clr_cov(cla))[el], clr_robust = implied(clr_cov(rob))[el],
      substituted_values = n_sub, row.names = NULL)
    k <- min(4L, ncol(rob$loadings))
    for (f in list(rob, cla))
      load_rows[[paste(medium, f$method)]] <- data.frame(medium = medium, method = f$method,
        element = rownames(f$loadings), f$loadings[, seq_len(k), drop = FALSE], row.names = NULL)
    expl_rows[[medium]] <- data.frame(medium = medium,
      component = names(rob$explained)[seq_len(k)],
      robust = rob$explained[seq_len(k)], classical = cla$explained[seq_len(k)],
      robust_share_beyond_cutoff = mean(rob$outlier), row.names = NULL)
  }
  coefs <- do.call(rbind, coef_rows); rownames(coefs) <- NULL
  if (!is.null(s3_coefficients)) {
    s3c <- utils::read.csv(s3_coefficients)
    i <- match(paste(coefs$medium, coefs$element), paste(s3c$medium, s3c$element))
    coefs$s3_unweighted <- s3c$unweighted_rs[i]; coefs$s3_weighted <- s3c$weighted_rs[i]
  }
  tables <- list(clr_coefficients = coefs, loadings = do.call(rbind, load_rows),
                 explained = do.call(rbind, expl_rows), element_rule = do.call(rbind, rule_rows))
  cohort_audit <- do.call(rbind, audit_rows); rownames(cohort_audit) <- NULL
  included_records <- do.call(rbind, included_rows); rownames(included_records) <- NULL
  audit <- list(format_version = 1L, data_kind = if (simulated) "simulated" else "supplied",
    input_fingerprints = input_fingerprints, input_provenance = data$provenance,
    settings = list(seed = seed, alpha = alpha, min_exact_fraction = min_exact_fraction,
      rng_kind = RNGkind(),
      element_rule = "Companions: exact / all reported results within medium >= min_exact_fraction; always add Ag.",
      row_rule = "Complete positive rows across Ag and all selected companions.",
      substitution_count_scope = "Ag plus selected companions, before and after row filtering.",
      substitution = list(exact = "unchanged", left_limit_factor = 0.5,
                          right_limit_factor = 1, other_status = "missing")),
    package_versions = c(geoCensor = as.character(utils::packageVersion("geoCensor")),
                         robustbase = as.character(utils::packageVersion("robustbase"))),
    rng_state_before_fits = rng_state_before_fits,
    cohort_counts = cohort_audit, included_records = included_records)
  if (!identical(input_fingerprints, fingerprint_inputs()))
    stop("Input files changed during the analysis; no results written", call. = FALSE)

  # Write to a staging folder, then move it into place.
  stage <- paste0(out, ".partial"); if (file.exists(stage)) stop("Remove the stale folder ", stage, call. = FALSE)
  dir.create(stage)
  on.exit(if (dir.exists(stage)) unlink(stage, recursive = TRUE), add = TRUE)
  for (nm in names(tables)) utils::write.csv(tables[[nm]], file.path(stage, paste0(nm, ".csv")), row.names = FALSE)
  saveRDS(audit, file.path(stage, "analysis_audit.rds"))
  utils::write.csv(cohort_audit, file.path(stage, "cohort_audit.csv"), row.names = FALSE)
  utils::write.csv(included_records, file.path(stage, "included_records.csv"), row.names = FALSE)
  writeLines(c(
    "Log-ratio sensitivity check for the S3 Ag associations",
    if (simulated) "DATA: simulated S3 demonstration data, not manuscript results." else paste("Input:", normalizePath(input)),
    sprintf("Element rule: at least %.0f%% exact results in the medium, plus Ag; fixed before analysis.", 100 * min_exact_fraction),
    "Censored values: nondetects at half the reporting limit, over-range values at the limit; substituted_values counts only the retained analysis matrix.",
    "Audit: analysis_audit.rds records input MD5 fingerprints, exact settings and analysed IDs; cohort_audit.csv gives input/omitted record counts and substitutions in the selected parts before/after row filtering.",
    "raw_spearman: Spearman on concentrations, same samples as the clr columns (complete cases for the kept elements).",
    "sym_spearman: Spearman between the symmetric balances of Ag and the element (Kynclova et al. 2017).",
    sprintf("sym_robust: the same correlation implied by the robust (MCD, alpha %.2f) covariance from geoCensor::pca_coda().", alpha),
    "clr_spearman: Spearman on centred log-ratio values (for comparison).",
    sprintf("clr_classical / clr_robust: Ag correlation implied by the classical / robust (MCD, alpha %.2f) clr covariance, from geoCensor::pca_coda().", alpha),
    "Unweighted throughout. Coefficients describe this cohort; no intervals or tests are given.",
    "References: Filzmoser, Hron and Reimann (2009), Environmetrics 20, 621-632;",
    "  Kynclova, Hron and Filzmoser (2017), Mathematical Geosciences 49, 777-796."), file.path(stage, "README.txt"))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(stage, "session_info.txt"))
  if (!file.rename(stage, out)) stop("Could not move results into ", out, call. = FALSE)
  invisible(tables)
}

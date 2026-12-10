s3_clr_test_functions <- function() {
  local <- testthat::test_path("..", "..", "inst", "examples", "s3_clr_sensitivity.R")
  script <- if (file.exists(local)) local else
    system.file("examples", "s3_clr_sensitivity.R", package = "geoCensor")
  e <- new.env(); sys.source(script, e); e
}

s3_clr_test_input <- function() {
  set.seed(29)
  n <- 120L
  cohort <- data.frame(record_id = sprintf("sample_%03d", seq_len(n)), medium = "soil",
    target = exp(rnorm(n)), target_status = "exact", stringsAsFactors = FALSE)
  pairs <- do.call(rbind, lapply(c("As", "Cu", "Zn"), function(element)
    data.frame(record_id = cohort$record_id, element = element,
      value = exp(rnorm(n)), status = "exact", stringsAsFactors = FALSE)))
  list(cohort = cohort, pairs = pairs,
       provenance = list(data_kind = "simulated_fixture", source_marker = "kept"))
}

test_that("the S3 log-ratio sensitivity example runs on the simulated data", {
  skip_if_not_installed("robustbase")
  e <- s3_clr_test_functions()
  out <- file.path(tempfile("clr-"), "result"); dir.create(dirname(out))
  r <- e$run_s3_clr_sensitivity(out)
  expect_true(all(file.exists(file.path(out, c("clr_coefficients.csv", "loadings.csv", "explained.csv",
                                                "element_rule.csv", "README.txt", "session_info.txt",
                                                "analysis_audit.rds", "cohort_audit.csv",
                                                "included_records.csv")))))
  expect_identical(names(r), c("clr_coefficients", "loadings", "explained", "element_rule"))
  expect_false(dir.exists(paste0(out, ".partial")))
  rule <- r$element_rule
  # Cd is 88% exact in the simulated data, so the 99% rule drops it; As is
  # fully exact and is kept
  expect_false(any(rule$included[rule$element == "Cd"]))
  expect_true(all(rule$included[rule$element == "As"]))
  expect_equal(rule$included, rule$exact_fraction >= 0.99)
  co <- r$clr_coefficients
  expect_setequal(co$element[co$medium == "sediment"], rule$element[rule$medium == "sediment" & rule$included])
  num <- c("raw_spearman", "sym_spearman", "sym_robust", "clr_spearman", "clr_classical", "clr_robust")
  expect_false(anyNA(co[, num]))
  expect_true(all(abs(as.matrix(co[, num])) <= 1 + 1e-12))
  expect_true(all(abs(r$explained$robust) <= 1))
  expect_match(readLines(file.path(out, "README.txt"))[2], "simulated")
  expect_error(e$run_s3_clr_sensitivity(out), "already exists")
})

test_that("symmetric balances follow Kynclova et al. (2017)", {
  e <- s3_clr_test_functions()
  for (D in c(3L, 5L, 12L, 44L)) {
    V <- e$symmetric_balance_contrasts(D, 1L, 2L)
    expect_equal(colSums(V), c(0, 0), tolerance = 1e-12)
    expect_equal(colSums(V^2), c(1, 1), tolerance = 1e-12)
    # closed form of their Eq. 13 for z_1^s
    a <- D - 1 + sqrt(D * (D - 2)); k <- sqrt(a / (2 * D))
    eq13 <- c(k, -k / a, rep(-k * (sqrt(D - 2) + sqrt(D)) / (sqrt(D - 2) * a), D - 2))
    expect_equal(V[, 1], eq13, tolerance = 1e-12)
    expect_equal(V[, 2], eq13[c(2, 1, seq_len(D - 2) + 2)], tolerance = 1e-12)
  }
  # the two balances plus pivot coordinates on the remaining parts form an orthonormal basis
  D <- 8L; V <- e$symmetric_balance_contrasts(D, 1L, 2L)
  rest <- sapply(3:(D - 1), function(i) { v <- numeric(D); k <- (i + 1):D
    v[i] <- sqrt((D - i) / (D - i + 1)); v[k] <- -v[i] / (D - i); v })
  B <- cbind(V, rest)
  expect_equal(crossprod(B), diag(D - 1), tolerance = 1e-12)
  # parts in any order give the same result for the same pair
  expect_equal(e$symmetric_balance_contrasts(5L, 4L, 2L)[c(4, 2, 1, 3, 5), ],
               e$symmetric_balance_contrasts(5L, 1L, 2L), tolerance = 1e-12)
  # scale invariance: rescaling samples or parts does not change the correlations
  set.seed(3)
  x <- matrix(exp(rnorm(300 * 6)), 300, dimnames = list(NULL, c("Ag", letters[1:5])))
  x2 <- sweep(x * runif(300, 1, 100), 2, c(1e3, 2, 5, 7, 1, 3), `*`)
  clr <- function(m) log(m) - rowMeans(log(m))
  r1 <- e$symmetric_balance_cor(x, "Ag", stats::cov(clr(x)))
  r2 <- e$symmetric_balance_cor(x2, "Ag", stats::cov(clr(x2)))
  expect_equal(r1, r2, tolerance = 1e-10)
  expect_equal(r1$element, letters[1:5])
  expect_error(e$symmetric_balance_contrasts(2L, 1L, 2L), "three parts")
})

test_that("S3 sensitivity rejects ambiguous identities before matrix matching", {
  skip_if_not_installed("robustbase")
  e <- s3_clr_test_functions()
  root <- tempfile("clr-identities-"); dir.create(root)
  path <- file.path(root, "input.rds")
  cases <- list(
    duplicate_cohort = function(x) { x$cohort$record_id[2] <- x$cohort$record_id[1]; x },
    whitespace_duplicate = function(x) { x$cohort$record_id[2] <- paste0(x$cohort$record_id[1], " "); x },
    missing_cohort = function(x) { x$cohort$record_id[1] <- NA_character_; x },
    blank_cohort = function(x) { x$cohort$record_id[1] <- " \t"; x },
    duplicate_excluded_pair = function(x) {
      p <- x$pairs[1, ]; p$element <- "Cd"; p$status <- "left"
      x$pairs <- rbind(x$pairs, p, p); x
    },
    missing_pair = function(x) { x$pairs$record_id[1] <- NA_character_; x },
    blank_pair = function(x) { x$pairs$record_id[1] <- " "; x },
    unknown_pair = function(x) { x$pairs$record_id[1] <- "not_in_cohort"; x })
  patterns <- c(rep("cohort record_id", 4), "Repeated record/element", rep("pairs record_id", 2),
                "must belong to cohort")
  fixture <- s3_clr_test_input()
  for (i in seq_along(cases)) {
    saveRDS(cases[[i]](fixture), path)
    out <- file.path(root, names(cases)[i])
    expect_error(e$run_s3_clr_sensitivity(out, input = path), patterns[i], info = names(cases)[i])
    expect_false(file.exists(out))
    expect_false(file.exists(paste0(out, ".partial")))
  }
})

test_that("S3 sensitivity audits retained substitutions, identities and exact settings", {
  skip_if_not_installed("robustbase")
  e <- s3_clr_test_functions(); x <- s3_clr_test_input()
  # The first record is omitted because Cu is unresolved, even though Ag and
  # Zn there are substituted. The second record remains with a substituted Ag.
  x$cohort$target_status[1:2] <- "left"
  x$pairs$status[x$pairs$record_id == x$cohort$record_id[1] & x$pairs$element == "Cu"] <- "missing"
  x$pairs$status[x$pairs$record_id == x$cohort$record_id[1] & x$pairs$element == "Zn"] <- "right"
  root <- tempfile("clr-audit-"); dir.create(root)
  path <- file.path(root, "input.rds"); saveRDS(x, path)
  s3c <- data.frame(medium = "soil", element = c("As", "Cu", "Zn"),
                   unweighted_rs = c(.1, .2, .3), weighted_rs = c(.4, .5, .6))
  cpath <- file.path(root, "coefficients.csv"); utils::write.csv(s3c, cpath, row.names = FALSE)
  out <- file.path(root, "result")
  r <- e$run_s3_clr_sensitivity(out, input = path, s3_coefficients = cpath,
                               alpha = 0.75, seed = 17L)
  audit <- readRDS(file.path(out, "analysis_audit.rds"))
  expect_identical(names(r), c("clr_coefficients", "loadings", "explained", "element_rule"))
  expect_true(all(r$clr_coefficients$n_samples == 119L))
  expect_true(all(r$clr_coefficients$substituted_values == 1L))
  expect_equal(audit$cohort_counts$input_records, 120L)
  expect_equal(audit$cohort_counts$analysed_records, 119L)
  expect_equal(audit$cohort_counts$omitted_records, 1L)
  expect_equal(audit$cohort_counts$input_substituted_values, 3L)
  expect_equal(audit$cohort_counts$omitted_substituted_values, 2L)
  expect_identical(audit$included_records$record_id, x$cohort$record_id[-1])
  expect_identical(audit$input_provenance, x$provenance)
  expect_identical(audit$settings$seed, 17L)
  expect_identical(audit$settings$alpha, 0.75)
  expect_identical(audit$settings$min_exact_fraction, 0.99)
  expect_identical(audit$settings$rng_kind, RNGkind())
  expect_identical(audit$rng_state_before_fits, get(".Random.seed", envir = globalenv()))
  expect_identical(audit$settings$substitution$left_limit_factor, 0.5)
  expect_identical(audit$settings$substitution$right_limit_factor, 1)
  expect_identical(unname(audit$package_versions[c("geoCensor", "robustbase")]),
                   vapply(c("geoCensor", "robustbase"), function(p)
                     as.character(utils::packageVersion(p)), character(1), USE.NAMES = FALSE))
  f <- audit$input_fingerprints
  expect_identical(f$role, c("analysis_input", "s3_coefficients"))
  expect_identical(f$path, normalizePath(c(path, cpath)))
  expect_identical(f$md5, unname(tools::md5sum(c(path, cpath))))
  expect_equal(f$bytes, unname(file.info(c(path, cpath))$size))
  expect_equal(utils::read.csv(file.path(out, "cohort_audit.csv")), audit$cohort_counts)
  expect_equal(utils::read.csv(file.path(out, "included_records.csv")), audit$included_records)
  expect_equal(r$clr_coefficients$s3_unweighted,
               s3c$unweighted_rs[match(r$clr_coefficients$element, s3c$element)])
  # Check the raw coefficient on exactly the retained, substituted records.
  ag <- x$cohort$target[-1]; ag[1] <- ag[1] * 0.5
  as_values <- x$pairs$value[x$pairs$element == "As"][-1]
  expect_equal(r$clr_coefficients$raw_spearman[r$clr_coefficients$element == "As"],
               stats::cor(ag, as_values, method = "spearman"))
})

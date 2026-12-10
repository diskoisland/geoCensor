# Regressions for the private re-review of 1.3.1.9004 (1 December 2026).

seed_inputs <- function() {
  set.seed(21)
  n <- 80; G <- cbind(stats::rlnorm(n), stats::rlnorm(n, 0, 0.5))
  F <- rbind(c(10, 5, 1, 2, 8), c(1, 6, 9, 3, 0.5)); x <- G %*% F
  x <- x * exp(matrix(stats::rnorm(length(x), 0, 0.15), n))
  dimnames(x) <- list(sprintf("r%03d", 1:n), paste0("E", 1:5))
  ef <- stats::setNames(rep(0.05, 5), colnames(x))
  structure(list(x = x, s = sweep(x, 2, ef, `*`), status = matrix("exact", n, 5, dimnames = dimnames(x)),
                 mdl = stats::setNames(rep(1e-9, 5), colnames(x)), error_fraction = ef), class = "geocensor_pmf_inputs")
}
tune_small <- function(inp, ...) pmf_tune_uncertainty(inp, p = 2, n_iter = 2, n_starts = 2, robust = FALSE, max_iter = 40, cores = 1, ...)

test_that("F1: omitted seed is recorded as pmf()'s default fixed seed", {
  tu <- tune_small(seed_inputs())
  expect_identical(tu$settings$seed, 1L)
  expect_identical(tu$settings$seed_mode, "default")
  expect_null(tu$settings$initial_rng)
  expect_true(any(grepl("seed 1 (pmf() default)", tu$inputs$rules, fixed = TRUE)))
  expect_equal(tune_small(seed_inputs(), seed = 1L)$fit$contributions, tu$fit$contributions)
})

test_that("F1: an explicit whole-number seed is recorded as given", {
  tu <- tune_small(seed_inputs(), seed = 77L)
  expect_identical(tu$settings$seed, 77L)
  expect_identical(tu$settings$seed_mode, "explicit")
  expect_true(any(grepl("seed 77)", tu$inputs$rules, fixed = TRUE)))
  expect_false(any(grepl("default", tail(tu$inputs$rules, 1), fixed = TRUE)))
})

test_that("F1: explicit seed = NULL is caller-RNG mode, never labelled seed 1, and replays", {
  inp <- seed_inputs()
  set.seed(2024); tu <- tune_small(inp, seed = NULL)
  expect_null(tu$settings$seed)
  expect_true("seed" %in% names(tu$settings))
  expect_identical(tu$settings$seed_mode, "caller_rng")
  rule <- tail(tu$inputs$rules, 1)
  expect_match(rule, "caller RNG (seed = NULL)", fixed = TRUE)
  expect_false(grepl("seed 1", rule, fixed = TRUE))
  # the caller's stream was used: its state advanced, and the result differs from seed 1
  set.seed(2024); before <- .Random.seed; tune_small(inp, seed = NULL)
  expect_false(identical(.Random.seed, before))
  expect_false(isTRUE(all.equal(tu$fit$contributions, tune_small(inp, seed = 1L)$fit$contributions)))
  # restoring the recorded starting state replays the run exactly (cores = 1)
  set.seed(99)                                          # an unrelated current state
  RNGkind(tu$settings$initial_rng$kind[1], tu$settings$initial_rng$kind[2], tu$settings$initial_rng$kind[3])
  assign(".Random.seed", tu$settings$initial_rng$.Random.seed, envir = globalenv())
  replay <- tune_small(inp, seed = NULL)
  expect_identical(replay$fit$contributions, tu$fit$contributions)
  expect_identical(replay$inputs$error_fraction, tu$inputs$error_fraction)
})

test_that("F1: caller-RNG mode records a starting state even in a fresh RNG session", {
  # Re-review of 1.3.1.9005: build the inputs first (seed_inputs() calls
  # set.seed()), then remove the RNG state immediately before tuning, so the
  # tuner's own initialisation is what is exercised.
  inp <- seed_inputs()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  if (had) rm(".Random.seed", envir = globalenv())
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  tu <- tune_small(inp, seed = NULL)
  expect_type(tu$settings$initial_rng$.Random.seed, "integer")
  expect_identical(tu$settings$seed_mode, "caller_rng")
  # the recorded state is the one the tuner created, so restoring it replays the run
  assign(".Random.seed", tu$settings$initial_rng$.Random.seed, envir = globalenv())
  expect_identical(tune_small(inp, seed = NULL)$fit$contributions, tu$fit$contributions)
})

test_that("F2: help no longer attributes elevated Q/Qexp to tails rather than lack of fit", {
  txt <- gsub("\\s+", " ", paste(help_text("pmf_tune_uncertainty"), collapse = " "))
  expect_false(grepl("not lack of fit", txt, fixed = TRUE))
  expect_match(txt, "does not identify the cause of that excess", fixed = TRUE)
  expect_match(txt, "misspecified uncertainties can all contribute", fixed = TRUE)
  expect_match(txt, "relative contributions are not resolved", fixed = TRUE)
  rfile <- testthat::test_path("..", "..", "R", "pmf.R")
  if (file.exists(rfile)) {
    r <- paste(readLines(rfile), collapse = " ")
    expect_false(grepl("not lack of fit", r, fixed = TRUE))
    expect_match(gsub("#'\\s*", "", r), "does not identify the cause of that excess", fixed = TRUE)
  }
})

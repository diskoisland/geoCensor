test_that("the PMF base-metal workflow example runs on the simulated data", {
  local <- testthat::test_path("..", "..", "inst", "examples", "pmf_basemetal_workflow.R")
  script <- if (file.exists(local)) local else
    system.file("examples", "pmf_basemetal_workflow.R", package = "geoCensor")
  e <- new.env(); sys.source(script, e)
  out <- file.path(tempfile("pmfwf-"), "result"); dir.create(dirname(out))
  r <- e$run_pmf_basemetal_workflow(out, p = 2, drop = character(), tune_rounds = 1,
                                    n_starts = 1, n_boot = 4, borders = FALSE, max_iter = 300)
  expect_true(all(file.exists(file.path(out, c("percent_of_element.csv", "profiles.csv", "contributions.csv",
    "uncertainty_settings.csv", "tuning_history.csv", "fit_starts.csv", "bootstrap_summary.csv",
    "bootstrap_mapping.csv", "map_contributions.png", "map_Ag.png", "README.txt", "session_info.txt")))))
  expect_false(dir.exists(paste0(out, ".partial")))
  expect_s3_class(r$fit, "geocensor_pmf")
  expect_s3_class(r$bootstrap, "geocensor_pmf_bootstrap")
  expect_equal(nrow(r$fit$contributions), nrow(r$inputs$x))
  expect_true("Ag" %in% colnames(r$inputs$x))
  expect_equal(mean(r$weights), sum(r$weights) / length(r$weights))
  expect_match(readLines(file.path(out, "README.txt"))[2], "SIMULATED")
  if (nrow(r$rotation)) {
    expect_true(all(c("element", "pinned_in", "Q_rise_percent", "factors_rebuilt_elsewhere") %in% names(r$rotation)))
    expect_true(file.exists(file.path(out, "rotation_checks.csv")))
  }
  expect_error(e$run_pmf_basemetal_workflow(out), "already exists")
})

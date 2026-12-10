pmf_release_exports <- c("pmf_inputs", "spatial_cell_weights", "pmf_tune_uncertainty",
                         "pmf", "pmf_bootstrap", "pmf_constrained", "pmf_map")

pmf_release_workflow <- function(exports = pmf_release_exports, available = TRUE) {
  local <- testthat::test_path("..", "..", "inst", "examples", "pmf_basemetal_workflow.R")
  script <- if (file.exists(local)) local else
    system.file("examples", "pmf_basemetal_workflow.R", package = "geoCensor")
  e <- new.env(parent = globalenv())
  sys.source(script, e)
  e$requireNamespace <- function(package, quietly = FALSE) available
  e$getNamespaceExports <- function(ns) exports
  e$run_pmf_basemetal_workflow
}

test_that("the PMF example accepts the final release version", {
  local_mocked_bindings(packageVersion = function(pkg, lib.loc = NULL) package_version("1.3.1"),
                        .package = "utils")
  # Existing output stops the workflow immediately after the entry guards.
  expect_error(pmf_release_workflow()(tempdir()), "Output folder already exists")
})

test_that("the PMF example accepts later development versions", {
  local_mocked_bindings(packageVersion = function(pkg, lib.loc = NULL) package_version("1.3.1.9006"),
                        .package = "utils")
  expect_error(pmf_release_workflow()(tempdir()), "Output folder already exists")
})

test_that("the PMF example rejects an absent or older package before workflow work", {
  local_mocked_bindings(packageVersion = function(pkg, lib.loc = NULL) package_version("1.3.0"),
                        .package = "utils")
  expect_error(pmf_release_workflow()(tempdir()), "Install geoCensor 1\\.3\\.1 or later and restart R")
  expect_error(pmf_release_workflow(available = FALSE)(tempdir()),
               "Install geoCensor 1\\.3\\.1 or later and restart R")
})

test_that("the PMF example identifies stale same-version builds by their exports", {
  local_mocked_bindings(packageVersion = function(pkg, lib.loc = NULL) package_version("1.3.1"),
                        .package = "utils")
  for (missing in pmf_release_exports) {
    workflow <- pmf_release_workflow(setdiff(pmf_release_exports, missing))
    expect_error(workflow(tempdir()),
                 paste0("missing required workflow functions: ", missing, "\\. Install geoCensor 1\\.3\\.1"))
  }
})

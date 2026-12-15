# 1.3.1.9006: method, package and data citations stay in place.

test_that("help pages cite the methods and packages they rely on", {
  flat <- function(topic) gsub("\\s+", " ", paste(help_text(topic), collapse = " "))
  p <- flat("pmf")
  expect_match(p, "Paatero, P.; Tapper, U.", fixed = TRUE)
  expect_match(p, "Huber, P. J.", fixed = TRUE)
  expect_match(p, "EPA Positive Matrix Factorization (PMF) 5.0", fixed = TRUE)
  expect_match(p, "independent implementation", fixed = TRUE)
  expect_match(p, "uses none of their code", fixed = TRUE)
  expect_match(flat("pca_coda"), "Aitchison, J. (1986)", fixed = TRUE)
  expect_match(flat("pca_coda"), "robustbase", fixed = TRUE)
  expect_match(flat("fit_cen_lognorm"), "Therneau", fixed = TRUE)
  for (topic in c("voronoi_weights", "declustering_sensitivity", "censored_cdf_bounds", "declustering_method_sensitivity"))
    expect_match(flat(topic), "Kish, L. (1965)", fixed = TRUE, info = topic)
})

test_that("citation() gives the package and the USGS data release", {
  cit <- utils::citation("geoCensor")
  expect_length(cit, 2L)
  txt <- paste(format(cit, style = "text"), collapse = " ")
  expect_match(txt, "R package version", fixed = TRUE)
  expect_match(txt, as.character(utils::packageVersion("geoCensor")), fixed = TRUE)
  expect_match(txt, "10.5066/P1FXE9GK", fixed = TRUE)
})

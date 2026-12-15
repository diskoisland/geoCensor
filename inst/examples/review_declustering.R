# Synthetic illustration only: no USGS observations or private study locations.
# Run with Rscript, or source(system.file("examples", "review_declustering.R",
#                                       package = "geoCensor")).
suppressPackageStartupMessages(library(geoCensor))
if (!"project_col" %in% names(formals(declustering_sensitivity))) {
  stop("Install the package version containing declustering information review and restart R")
}
samples <- data.frame(
  lab_id = sprintf("sample_%03d", seq_len(150)),
  x_m = c(rep(0, 50), seq_len(100) * 100000), y_m = 0,
  detected_val = c(seq(0.5, 1.5, length.out = 50), rep(NA_real_, 100)),
  left_cen = c(rep(FALSE, 50), rep(TRUE, 100)),
  left_limit = c(rep(NA_real_, 50), rep(0.5, 100)),
  right_cen = FALSE, right_limit = NA_real_,
  project_name = c(rep("exploration survey", 50), rep("regional survey", 100))
)
# All concentrations above are mg/kg; coordinates are synthetic metres.
review <- declustering_sensitivity(samples, c(5000, 10000, 20000),
  "x_m", "y_m", project_col = "project_name")
print(review[c("cell_size", "unweighted_geomean", "geomean",
  "exact_fraction", "weighted_exact_fraction", "weighted_exact_retention",
  "unweighted_weighted_geomean_ratio", "grid_geomean_ratio",
  "declustering_review_status", "declustering_review_reasons")], width = Inf)

# Several reasons are retained together. All weighted fits can be similar,
# while their gap from the unweighted baseline is substantial. Neither is a
# population bound. No observation, finite estimate or cell width is removed.
# Missing project context is explicit, rather than silently clearing that check:
without_context <- declustering_sensitivity(samples, 20000, "x_m", "y_m")
print(without_context[c("declustering_review_status", "declustering_review_reasons")], width = Inf)

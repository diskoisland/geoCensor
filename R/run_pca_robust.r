# Principal component analysis on log-transformed element concentrations.

#' Principal component analysis of log10 element concentrations
#'
#' Drops elements with too few values, keeps rows complete for the rest, takes
#' log10, drops constant elements, and runs a standard centred and scaled PCA
#' with [stats::prcomp()].
#'
#' @param df Wide table of concentrations, one row per sample.
#' @param metal_cols Element columns to consider.
#' @param min_non_na Keep only elements with at least this many non-missing
#'   values. Default 200.
#' @param min_complete Stop if fewer than this many rows are complete for the
#'   kept elements. Default 50.
#'
#' @return A list with:
#'   * `pca`: the [stats::prcomp()] result.
#'   * `scores`: component scores, with `row_id` giving each score's row in
#'     `df`.
#'   * `used_cols`: the elements used.
#'   * `keep_rows`: logical, which rows of `df` were used.
#' @details
#' Despite the function's name, this is ordinary PCA, not a robust
#' (outlier-resistant) method; the log transform is what reduces the influence
#' of extreme values. A tiny constant (1e-6) is added before taking logs so
#' zeros don't fail. Inputs are usually a table with substituted nondetects
#' (see [build_metals_wide()]), which this function doesn't take into account.
#' At least two non-constant elements are needed.
#' @references
#' Jolliffe, I. T. (2002). *Principal Component Analysis*, 2nd ed.
#' Springer, New York. \doi{10.1007/b98835}
#'
#' R Core Team. `stats::prcomp`: Principal Components Analysis.
#' \url{https://stat.ethz.ch/R-manual/R-release/library/stats/html/prcomp.html}
#' @seealso [pca_coda()] for compositional (log-ratio) PCA with an optional
#'   robust fit.
#' @examples
#' # This function performs ordinary PCA on log10 values, despite its name.
#' set.seed(12)
#' x <- data.frame(
#'   Ag = exp(stats::rnorm(60, -2, 0.5)),
#'   Cu = exp(stats::rnorm(60, 3, 0.6)),
#'   Pb = exp(stats::rnorm(60, 2, 0.4))
#' )
#' x$Cu[1:3] <- NA_real_
#' fit <- run_pca_robust(x, metal_cols = c("Ag", "Cu", "Pb"),
#'                       min_non_na = 40, min_complete = 40)
#' fit$used_cols
#' head(fit$scores)
#' @export
run_pca_robust <- function(df,
                           metal_cols,
                           min_non_na   = 200,
                           min_complete = 50) {
  x <- df %>% dplyr::select(dplyr::all_of(metal_cols))
  
  non_na_counts <- colSums(!is.na(x))
  keep_cols <- names(non_na_counts)[non_na_counts >= min_non_na]
  x <- x %>% dplyr::select(dplyr::all_of(keep_cols))
  
  ok <- stats::complete.cases(x)
  x  <- x[ok, , drop = FALSE]
  
  if (nrow(x) < min_complete) {
    stop("run_pca_robust: Not enough complete rows: ", nrow(x))
  }
  
  eps   <- 1e-6
  x_log <- log10(x + eps)
  
  sds <- apply(x_log, 2, stats::sd, na.rm = TRUE)
  non_const <- names(sds)[sds > 0]
  x_log2    <- x_log[, non_const, drop = FALSE]
  
  if (ncol(x_log2) < 2) {
    stop("run_pca_robust: fewer than 2 non-constant metals.")
  }
  
  pca <- stats::prcomp(x_log2, center = TRUE, scale. = TRUE)
  
  scores <- as.data.frame(pca$x) %>%
    dplyr::mutate(row_id = which(ok))
  
  list(
    pca       = pca,
    scores    = scores,
    used_cols = non_const,
    keep_rows = ok
  )
}
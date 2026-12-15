#' Spearman correlations with silver, with bootstrap intervals
#'
#' A shortcut for [robust_cor_table()] with silver (`Ag_mgkg`) as the target
#' and a lower default `min_pairs`.
#'
#' @param df Wide table with an `Ag_mgkg` column and one column per element,
#'   for example from [build_metals_wide()] joined to the sample metadata.
#' @param metals Columns to correlate with silver.
#' @param target Silver column. Default `"Ag_mgkg"`.
#' @param n_boot Number of bootstrap resamples. Default 1000.
#' @param min_pairs Minimum complete pairs needed for a coefficient. Default 10.
#'
#' @return A tibble with `Element`, `N_pairs`, `Rho`, `CI_low_95` and
#'   `CI_high_95`, sorted from highest to lowest `Rho`.
#' @details
#' Each `Rho` is the ordinary Spearman coefficient on all complete pairs. The
#' bootstrap gives a 95% percentile interval around it but doesn't change the
#' coefficient itself, so `Rho` is exactly as sensitive to outliers and
#' leverage as any Spearman coefficient. Records are resampled individually,
#' ignoring spatial clustering; [spatial_rank_correlations()] provides
#' spatially weighted coefficients and whole-cell intervals.
#'
#' Spearman (1904) describes ordinary rank correlation, and Efron (1979)
#' provides the ordinary-bootstrap foundation. The resampling unit here is
#' one paired record.
#' @seealso [robust_cor_table()], [spatial_rank_correlations()]
#' @references
#' Spearman, C. (1904). The proof and measurement of association between two
#' things. *The American Journal of Psychology* 15(1), 72-101.
#' \doi{10.2307/1412159}
#'
#' Efron, B. (1979). Bootstrap methods: Another look at the jackknife.
#' *The Annals of Statistics* 7(1), 1-26.
#' \doi{10.1214/aos/1176344552}
#' @examples
#' # Synthetic numerical pairs; no censoring replacements are made here.
#' set.seed(42)
#' ag <- exp(stats::rnorm(60, -2, 0.6))
#' x <- data.frame(
#'   Ag_mgkg = ag,
#'   Cu_mgkg = 10 * ag + stats::runif(60, 0, 0.5),
#'   Pb_mgkg = exp(stats::rnorm(60, 1, 0.5))
#' )
#' x$Cu_mgkg[1:2] <- NA_real_
#' # Few resamples keep this illustration quick; rows are resampled individually.
#' robust_corr_vs_Ag(x, metals = c("Cu_mgkg", "Pb_mgkg"),
#'                   n_boot = 49, min_pairs = 50)
#' @export
robust_corr_vs_Ag <- function(df,
                              metals,
                              target    = "Ag_mgkg",
                              n_boot    = 1000,
                              min_pairs = 10) {
  robust_cor_table(
    df        = df,
    target    = target,
    metals    = metals,
    n_boot    = n_boot,
    min_pairs = min_pairs
  )
}

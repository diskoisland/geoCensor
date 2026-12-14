#' Spearman correlations with a target column, with bootstrap intervals
#'
#' For each column in `metals`, computes the ordinary Spearman correlation with
#' `target` over the rows where both are finite, and a 95% percentile interval
#' from resampling those rows with replacement.
#'
#' @param df Wide table, for example from [build_metals_wide()] joined to the
#'   sample metadata.
#' @param target Target column, for example `"Ag_mgkg"`.
#' @param metals Columns to correlate with the target.
#' @param n_boot Number of bootstrap resamples. Default 1000.
#' @param min_pairs Minimum complete pairs needed for a coefficient. Default 50.
#'
#' @return A tibble with `Element`, `N_pairs`, `Rho`, `CI_low_95` and
#'   `CI_high_95`, sorted from highest to lowest `Rho`. `Rho` and the interval
#'   are `NA` when there are too few pairs or no variation.
#' @details
#' `Rho` is the standard Spearman coefficient on all complete pairs; the
#' bootstrap adds only the interval. It resamples individual records, so it
#' treats them as independent and ignores spatial clustering; for
#' spatially weighted correlations with whole-cell resampling, see
#' [spatial_rank_correlations()]. No seed is set, so set one first if you need
#' the same interval twice.
#'
#' The input is usually a table with substituted nondetects (see
#' [build_metals_wide()]); substitution creates ties that affect Spearman ranks.
#'
#' Spearman (1904) describes ordinary rank correlation, and Efron (1979)
#' provides the ordinary-bootstrap foundation. The resampling unit here is
#' one paired record.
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
#' robust_cor_table(x, target = "Ag_mgkg", metals = c("Cu_mgkg", "Pb_mgkg"),
#'                  n_boot = 49, min_pairs = 50)
#' @export
robust_cor_table <- function(df,
                             target,
                             metals,
                             n_boot   = 1000,
                             min_pairs = 50) {
  out_list <- lapply(metals, function(m) {
    x <- df[[target]]
    y <- df[[m]]

    ok <- is.finite(x) & is.finite(y)
    n  <- sum(ok)

    if (n < min_pairs) {
      return(tibble::tibble(
        Element    = m,
        N_pairs    = n,
        Rho        = NA_real_,
        CI_low_95  = NA_real_,
        CI_high_95 = NA_real_
      ))
    }

    rho <- suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))

    if (!is.finite(rho)) {
      return(tibble::tibble(
        Element    = m,
        N_pairs    = n,
        Rho        = NA_real_,
        CI_low_95  = NA_real_,
        CI_high_95 = NA_real_
      ))
    }

    boot_rho <- replicate(n_boot, {
      idx <- sample(which(ok), size = n, replace = TRUE)
      stats::cor(x[idx], y[idx], method = "spearman")
    })

    tibble::tibble(
      Element    = m,
      N_pairs    = n,
      Rho        = rho,
      CI_low_95  = stats::quantile(boot_rho, 0.025, na.rm = TRUE),
      CI_high_95 = stats::quantile(boot_rho, 0.975, na.rm = TRUE)
    )
  })

  dplyr::bind_rows(out_list) %>%
    dplyr::arrange(dplyr::desc(.data$Rho))
}

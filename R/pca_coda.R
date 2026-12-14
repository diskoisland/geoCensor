#' Principal component analysis for compositional data, classical or robust
#'
#' Runs PCA on element concentrations treated as compositions: the data are
#' log-ratio transformed, the covariance is estimated (robustly by default),
#' and loadings are reported for each element on the centred log-ratio (clr)
#' scale. The robust version follows Filzmoser, Hron and Reimann (2009), who
#' developed it for regional geochemical surveys.
#'
#' @param x Numeric matrix or data frame of positive concentrations, one row
#'   per sample and one column per element. Every value must be finite and
#'   positive; deal with nondetects and missing values first (see Details).
#'   Units don't matter, because only ratios between elements are used.
#'   The log-ratios must span all `p - 1` dimensions for `p` elements.
#'   Classical fits need at least `p` samples; robust fits need more than
#'   `2 * (p - 1)` samples.
#' @param method `"robust"` (default) estimates the covariance with the minimum
#'   covariance determinant (MCD) from [robustbase::covMcd()]. `"classical"`
#'   uses the ordinary covariance, for comparison.
#' @param alpha MCD only: the share of samples the robust fit is based on,
#'   between 0.5 and 1. Lower is more resistant to outliers, higher is more
#'   statistically efficient. Default 0.75.
#' @param outlier_quantile Samples whose robust distance exceeds the square
#'   root of this chi-squared quantile are flagged as multivariate outliers.
#'   Default 0.975.
#' @param seed Whole-number seed for the random subsets that
#'   [robustbase::covMcd()] starts from, so the robust fit is reproducible.
#'   Your own random-number state is restored afterwards. `NULL` uses and
#'   advances the current stream. Default 1.
#' @return A list of class `geocensor_pca_coda` with:
#'   * `loadings`: one row per element and one column per component, on the
#'     clr scale. Each column has unit length and is signed so that its
#'     largest loading is positive.
#'   * `eigenvalues` and `explained` (share of total variance) per component.
#'   * `scores`: one row per sample.
#'   * `distance`: each sample's Mahalanobis distance from the centre, using
#'     the covariance chosen by `method`; `outlier` flags distances above
#'     `cutoff`.
#'   * `center`: the estimated centre on the clr scale.
#'   * `method`, `alpha`, `n`, `parts`.
#'
#'   There are one fewer components than elements, because log-ratios of `p`
#'   parts carry `p - 1` dimensions.
#' @details
#' **Why log-ratios.** Concentrations are parts of a whole, so their raw (or
#' log) correlations are distorted by closure: one element rising forces
#' others down. PCA on log-ratios avoids that. The data are first expressed as
#' isometric log-ratios (ilr), which remove the clr zero-sum constraint, and
#' the results are then mapped to clr so each loading
#' belongs to a named element. Because MCD is affine equivariant, the choice of
#' ilr basis doesn't change the clr results. Egozcue et al. (2003) describe
#' the orthonormal log-ratio coordinates; Filzmoser et al. (2009) develop the
#' robust compositional PCA used here.
#'
#' **Why robust.** A few strongly mineralised samples can pull classical
#' components towards themselves. The MCD estimates the centre and covariance
#' from the most consistent `alpha` share of samples (then reweights), so
#' components describe the main population and the outliers stand out in
#' `distance`. With `method = "classical"`, the loadings equal those of
#' ordinary PCA on clr values.
#'
#' **Full-covariance distances.** Both methods require an invertible ilr
#' covariance. Too few samples or exact dependencies between log-ratios
#' prevent the full-covariance Mahalanobis distances from being computed.
#' Such inputs produce an error rather than distances in a reduced space.
#'
#' **What to decide before running it.**
#' * The element list. Compositional PCA describes the subcomposition you
#'   give it, so results change if elements are added or removed. Fix the list
#'   by a stated rule, not after seeing results.
#' * Nondetects. Substituting a fraction of the reporting limit creates stacks
#'   of identical values, which MCD may treat as a tight cluster. Prefer
#'   elements with little censoring, or impute in log-ratio space (for example
#'   with `zCompositions::lrEM()`), and check the effect.
#' * Weights. The analysis is unweighted; MCD has no standard form with
#'   declustering weights. A dense sampling cluster can still dominate what
#'   counts as the "main population".
#'
#' **Outlier flags.** The cutoff assumes that most samples come from one
#' population that is roughly normal on the ilr scale. Regional surveys that
#' span several geological domains don't meet that assumption, and a large
#' share of samples can then exceed the cutoff.
#' In that case treat `distance` as a ranking of how unusual each sample is,
#' or analyse domains separately, rather than relying on `outlier`. A sample
#' with a large distance is unusual relative to the rest, not necessarily wrong
#' or mineralised.
#' @references
#' Filzmoser, P., Hron, K. and Reimann, C. (2009). Principal component analysis
#' for compositional data with outliers. *Environmetrics* 20(6), 621-632.
#' \doi{10.1002/env.966}
#'
#' Rousseeuw, P. J. and Van Driessen, K. (1999). A fast algorithm for the
#' minimum covariance determinant estimator. *Technometrics* 41(3), 212-223.
#' \doi{10.1080/00401706.1999.10485670}
#'
#' Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G. and
#' Barcelo-Vidal, C. (2003). Isometric logratio transformations for
#' compositional data analysis. *Mathematical Geology* 35(3), 279-300.
#' \doi{10.1023/A:1023818214614}
#'
#' Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*.
#' Chapman and Hall, London.
#'
#' Maechler, M., Rousseeuw, P., Croux, C., Todorov, V., Ruckstuhl, A.,
#' Salibian-Barrera, M., Verbeke, T., Koller, M., Conceicao, E. L. T. and
#' di Palma, M. A. robustbase: Basic Robust Statistics. R package, used here
#' for the MCD estimate (`robustbase::covMcd()`).
#' \url{https://CRAN.R-project.org/package=robustbase}
#' @seealso [run_pca_robust()] for ordinary PCA on log10 values.
#' @examples
#' set.seed(12)
#' x <- matrix(exp(rnorm(120 * 4)), ncol = 4,
#'             dimnames = list(NULL, c("Ag", "Cu", "Pb", "Zn")))
#' classical <- pca_coda(x, method = "classical")
#' classical
#' head(classical$scores)
#' if (requireNamespace("robustbase", quietly = TRUE)) {
#'   robust <- pca_coda(x, method = "robust", seed = 1L)
#'   robust
#' } else {
#'   message("Install optional package robustbase to also run the robust PCA example.")
#' }
#' @export
pca_coda <- function(x, method = c("robust", "classical"), alpha = 0.75,
                     outlier_quantile = 0.975, seed = 1L) {
  method <- match.arg(method)
  x <- as.matrix(x)
  if (!is.numeric(x) || ncol(x) < 3L || nrow(x) < 2L)
    stop("x must be a numeric matrix with at least two rows and three columns", call. = FALSE)
  if (any(!is.finite(x)) || any(x <= 0))
    stop("Every value must be finite and positive; handle nondetects and missing values first",
         call. = FALSE)
  parts <- colnames(x)
  if (is.null(parts) || anyNA(parts) || any(!nzchar(parts)) || anyDuplicated(parts))
    stop("x needs unique, non-empty column names", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0.5 || alpha > 1)
    stop("alpha must be between 0.5 and 1", call. = FALSE)
  if (!is.numeric(outlier_quantile) || length(outlier_quantile) != 1L ||
      !is.finite(outlier_quantile) || outlier_quantile <= 0 || outlier_quantile >= 1)
    stop("outlier_quantile must be strictly between 0 and 1", call. = FALSE)
  p <- ncol(x); d <- p - 1L
  if (method == "robust" && nrow(x) <= 2L * d)
    stop("The robust fit needs more than twice as many samples as elements minus one", call. = FALSE)
  if (method == "classical" && nrow(x) <= d)
    stop("The classical fit needs at least as many samples as elements for full-covariance distances",
         call. = FALSE)

  lx <- log(x)
  clr <- lx - rowMeans(lx)
  basis <- .ilr_basis(p)          # p x (p - 1), orthonormal, columns orthogonal to 1
  ilr <- clr %*% basis

  if (method == "robust") {
    if (!requireNamespace("robustbase", quietly = TRUE))
      stop("method = \"robust\" needs the robustbase package", call. = FALSE)
    fit <- .with_seed(seed, robustbase::covMcd(ilr, alpha = alpha))
    center <- fit$center; covariance <- fit$cov
  } else {
    center <- colMeans(ilr); covariance <- stats::cov(ilr)
  }
  eig <- eigen(covariance, symmetric = TRUE)
  vectors <- eig$vectors
  # Fix the arbitrary sign of each component: largest clr loading positive.
  loadings <- basis %*% vectors
  flip <- apply(loadings, 2, function(v) sign(v[which.max(abs(v))]))
  vectors <- sweep(vectors, 2, flip, `*`)
  loadings <- sweep(loadings, 2, flip, `*`)

  comp <- paste0("PC", seq_len(d))
  dimnames(loadings) <- list(parts, comp)
  scores <- sweep(ilr, 2, center) %*% vectors
  colnames(scores) <- comp
  distance <- tryCatch(sqrt(stats::mahalanobis(ilr, center, covariance)),
    error = function(e) stop(paste("The ilr covariance is singular or numerically non-invertible;",
                                  "full-covariance distances require independent log-ratios"),
                             call. = FALSE))
  cutoff <- sqrt(stats::qchisq(outlier_quantile, df = d))
  center_clr <- drop(basis %*% center); names(center_clr) <- parts
  ev <- pmax(eig$values, 0); names(ev) <- comp

  structure(list(loadings = loadings, eigenvalues = ev, explained = ev / sum(ev),
                 scores = scores, distance = distance, outlier = distance > cutoff,
                 cutoff = cutoff, center = center_clr, method = method,
                 alpha = if (method == "robust") alpha else NA_real_,
                 n = nrow(x), parts = parts),
            class = "geocensor_pca_coda")
}

# Evaluate `expr` with a fixed seed, then put the caller's random-number state
# (or its absence) back exactly as it was.
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != round(seed))
    stop("seed must be NULL or a single whole number", call. = FALSE)
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = env, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = env)
          else if (exists(".Random.seed", envir = env, inherits = FALSE))
            rm(".Random.seed", envir = env))
  set.seed(seed)
  expr
}

# Orthonormal basis of the clr hyperplane (normalised Helmert contrasts).
.ilr_basis <- function(p) {
  h <- stats::contr.helmert(p)
  sweep(h, 2, sqrt(colSums(h^2)), `/`)
}

#' @export
print.geocensor_pca_coda <- function(x, ...) {
  cat(sprintf("Compositional PCA (%s), %d samples, %d elements\n",
              x$method, x$n, length(x$parts)))
  k <- min(5L, length(x$explained))
  cat("Variance explained:", paste(sprintf("%s %.1f%%", names(x$explained)[seq_len(k)],
                                           100 * x$explained[seq_len(k)]), collapse = ", "), "\n")
  cat(sprintf("Outliers: %d (%.1f%%) beyond distance %.2f\n",
              sum(x$outlier), 100 * mean(x$outlier), x$cutoff))
  invisible(x)
}

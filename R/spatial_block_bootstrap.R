#' Experimental: block-bootstrap interval for a declustered geometric mean
#'
#' Resamples square blocks of samples with replacement and refits the weighted
#' censored lognormal each time, to see how much the declustered geometric mean
#' moves. This is an experimental sensitivity tool. It has not been validated
#' as a confidence-interval method for NGDB sampling designs.
#'
#' @param df One medium and domain, with the standard censoring columns and
#'   projected coordinates.
#' @param x_col,y_col Projected coordinate columns.
#' @param cell_size Declustering cell width, in coordinate units.
#' @param block_size Resampling block width, in the same units. This is
#'   separate from `cell_size`; choose it with spatial dependence and domain
#'   size in mind.
#' @param n_boot Number of replicates, at least 99. The default of 199 is for
#'   trial runs; use more to judge how stable the interval ends are.
#' @param conf_level Interval probability, between 0 and 1.
#' @param n_offsets Declustering grid origins per axis.
#' @param block_origin Fixed origin of the block grid, as `c(x, y)`.
#' @param min_blocks Minimum number of occupied blocks, at least 2. The
#'   default of 10 keeps the calculation stable; it doesn't show there is
#'   enough spatial replication.
#' @param min_success Minimum share of replicates that must fit successfully,
#'   greater than 0 and at most 1.
#' @param seed Optional non-negative whole-number seed. With a seed your
#'   random-number state is restored afterwards; with `NULL` the current
#'   stream is used and advanced.
#' @return A list of three tibbles:
#'   * `summary`: the declustered point estimate, the experimental interval,
#'     record and block counts, success counts and a status. The interval is
#'     missing when there are too few blocks, the point fit fails or too many
#'     replicates fail. A reported interval always has status
#'     `experimental_interval`; its coverage is not validated.
#'   * `replicates`: one row per replicate.
#'   * `blocks`: the occupied blocks.
#' @details
#' Records with usable chemistry and finite coordinates form the analysis set.
#' Each replicate draws as many blocks as are occupied. Declustering weights are
#' recomputed for the distinct records drawn and then multiplied by how many
#' times each block was drawn. (Without that multiplication, declustering would
#' merge the repeated copies of a block and cancel the resampling.) Interval
#' ends are percentiles (R's type 7) of the successful replicates' log geometric
#' means. Failed replicates are recorded and never replaced by the point
#' estimate.
#'
#' The procedure only resamples blocks that were sampled, so it can't tell you
#' about unsampled ground or fully correct for preferential sampling. Fixed
#' block edges, dependence between blocks, sparse blocks and censoring can all
#' affect coverage. Check it for your sampling design, and try several block
#' sizes and origins, before relying on the interval. This is not the
#' generalised spatial bootstrap of Lahiri and Zhu (2006).
#' @references
#' Lahiri, S. N. and Zhu, J. (2006). Resampling methods for spatial regression
#' models under a class of stochastic designs. Annals of Statistics 34, 1774-1813.
#' \doi{10.1214/009053606000000551}
#' @examples
#' # Independent synthetic responses on an illustrative metre grid.
#' set.seed(6)
#' xy <- expand.grid(x_m = (0:7) * 10000, y_m = (0:7) * 10000)
#' value <- rlnorm(nrow(xy), log(0.1), 0.5)
#' left <- value < 0.06
#' samples <- data.frame(
#'   xy, detected_val = ifelse(left, NA_real_, value), left_cen = left,
#'   left_limit = ifelse(left, 0.06, NA_real_),
#'   right_cen = FALSE, right_limit = NA_real_
#' )
#' trial <- spatial_block_bootstrap(samples, "x_m", "y_m", cell_size = 10000,
#'                                  block_size = 20000, n_boot = 99, n_offsets = 2,
#'                                  min_blocks = 4, seed = 1L)
#' trial$summary
#' # This is a small experimental demonstration, not validated interval coverage.
#' @export
spatial_block_bootstrap <- function(df, x_col, y_col, cell_size, block_size,
                                     n_boot = 199, conf_level = 0.95, n_offsets = 10,
                                     block_origin = c(0, 0), min_blocks = 10,
                                     min_success = 0.9, seed = NULL) {
  whole <- function(x, lower) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= lower && x == floor(x)
  if (!whole(n_boot, 99)) stop("n_boot must be a whole number at least 99")
  if (!whole(min_blocks, 2)) stop("min_blocks must be a whole number at least two")
  if (!is.numeric(block_size) || length(block_size) != 1L ||
      !is.finite(block_size) || block_size <= 0) stop("block_size must be positive")
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) stop("conf_level must be in (0, 1)")
  if (!is.numeric(min_success) || length(min_success) != 1L ||
      !is.finite(min_success) || min_success <= 0 || min_success > 1) stop("min_success must be in (0, 1]")
  if (!is.numeric(block_origin) || length(block_origin) != 2L ||
      any(!is.finite(block_origin))) stop("block_origin must contain two finite numbers")
  if (!is.null(seed) && (!whole(seed, 0) || seed > .Machine$integer.max)) stop("Invalid seed")
  intervals <- .censored_intervals(df, "detected_val", "left_cen", "left_limit",
                                    "right_cen", "right_limit", "spatial_block_bootstrap")
  w <- cell_declustering_weights(df, x_col, y_col, cell_size, n_offsets)
  usable <- intervals$ok & w > 0
  x <- df[usable, , drop = FALSE]
  x$.spatial_boot_weight <- cell_declustering_weights(x, x_col, y_col, cell_size, n_offsets)
  point <- fit_cen_lognorm(x, weight_col = ".spatial_boot_weight")
  bx <- floor((x[[x_col]] - block_origin[1]) / block_size)
  by <- floor((x[[y_col]] - block_origin[2]) / block_size)
  if (any(!is.finite(bx)) || any(!is.finite(by)) || any(abs(bx) > 2^52) || any(abs(by) > 2^52)) {
    stop("block_size is too small relative to coordinates and origin")
  }
  key <- paste(bx, by, sep = ":")
  id <- match(key, unique(key))
  k <- length(unique(id))
  first <- !duplicated(id)
  blocks <- tibble::tibble(block_id = seq_len(k), x_index = bx[first], y_index = by[first],
                           n_observations = tabulate(id, nbins = k))
  replicates <- tibble::tibble(replicate = seq_len(n_boot), geomean = NA_real_,
                               n_selected_blocks = NA_integer_, method = "not_run")
  status <- if (!is.finite(point$geomean)) "point_fit_unavailable" else if (k < min_blocks) "insufficient_blocks" else "experimental_interval"
  if (status == "experimental_interval") {
    if (!is.null(seed)) {
      had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
      on.exit({
        if (had_seed) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
      }, add = TRUE)
      set.seed(seed)
    }
    for (i in seq_len(n_boot)) {
      draws <- tabulate(sample.int(k, k, replace = TRUE), nbins = k)
      weights <- .block_replicate_weights(x, id, draws, x_col, y_col, cell_size, n_offsets)
      replicate_data <- x
      replicate_data$.spatial_boot_weight <- weights
      fit <- fit_cen_lognorm(replicate_data, weight_col = ".spatial_boot_weight")
      replicates$geomean[i] <- fit$geomean
      replicates$method[i] <- fit$method
      replicates$n_selected_blocks[i] <- sum(draws > 0)
    }
  }
  success <- is.finite(replicates$geomean) & replicates$geomean > 0
  n_success <- sum(success)
  limits <- c(NA_real_, NA_real_)
  if (status == "experimental_interval") {
    if (n_success < ceiling(n_boot * min_success)) status <- "insufficient_successful_replicates"
    else limits <- exp(stats::quantile(log(replicates$geomean[success]),
                                       c((1 - conf_level) / 2, (1 + conf_level) / 2), names = FALSE))
  }
  summary <- tibble::tibble(
    geomean = point$geomean, ci_low = limits[1], ci_high = limits[2],
    conf_level = conf_level, cell_size = cell_size, block_size = block_size,
    origin_x = block_origin[1], origin_y = block_origin[2], n_origins = n_offsets^2,
    n_input = nrow(df), n_total = nrow(x), n_excluded = sum(!usable),
    n_left = point$n_left, n_right = point$n_right,
    n_exact = point$n_total - point$n_left - point$n_right,
    n_blocks = k, n_boot = n_boot, n_success = n_success,
    n_failed = sum(replicates$method != "not_run") - n_success,
    status = status, method = "experimental_nonoverlapping_block_percentile"
  )
  list(summary = summary, replicates = replicates, blocks = blocks)
}

.block_replicate_weights <- function(df, id, draws, x_col, y_col, cell_size, n_offsets) {
  selected <- draws[id] > 0
  weights <- numeric(nrow(df))
  weights[selected] <- cell_declustering_weights(df[selected, , drop = FALSE],
                                                  x_col, y_col, cell_size, n_offsets) * draws[id[selected]]
  weights / sum(weights)
}

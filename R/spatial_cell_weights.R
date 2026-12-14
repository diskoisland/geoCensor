#' Cell-declustering weights on a fixed grid, by medium
#'
#' Gives every occupied grid cell the same total weight, shares it equally
#' among the records inside, and averages the result over a set of grid
#' origins. Each sampling medium is weighted separately. This is the weighting
#' used by [spatial_rank_correlations()] and the manuscript examples.
#' @param cohort Data frame with a unique `record_id`, a non-missing `medium`,
#'   and finite projected coordinates `x_m` and `y_m` in metres. No chemistry
#'   columns are needed.
#' @param cell_size Cell width in metres.
#' @param grid_origins Data frame of grid offsets `dx` and `dy`, each unique pair
#'   in `[0, cell_size)`. `NULL` uses 100 origins: 0, 0.1, ..., 0.9 cell widths
#'   along each axis.
#' @return A list with:
#'   * `weights`: `record_id`, `medium` and `weight`, in the original record
#'     order. Weights sum to one within each medium.
#'   * `grid_origins`: the offsets used.
#'   * `origin_audit`: the number of occupied cells for each medium and origin.
#' @details
#' A record falls in cell `floor((x_m - dx) / cell_size)`,
#' `floor((y_m - dy) / cell_size)`. Unlike [cell_declustering_weights()], the
#' grid is not moved to start at the data's minimum coordinates, so adding or
#' removing records never moves the cell edges.
#'
#' The coordinate system, which records are the same site, and how well the
#' samples represent background are all taken as given; none is inferred. Every
#' record in the cohort shapes the grid. If a later step uses only a subset of
#' records, any renormalisation of the weights has to be done explicitly.
#'
#' Deutsch (1989) describes cell declustering. Diggle et al. (2010) give
#' background on preferential sampling; geometric weighting here does not
#' estimate the sampling mechanism or concentrations on unsampled ground.
#' @references
#' Deutsch, C. V. DECLUS: A FORTRAN 77 Program for Determining Optimum Spatial
#' Declustering Weights. *Computers & Geosciences* 1989, 15 (3), 325-332.
#' \doi{10.1016/0098-3004(89)90043-5}
#'
#' Diggle, P. J.; Menezes, R.; Su, T.-L. Geostatistical Inference under
#' Preferential Sampling. *Journal of the Royal Statistical Society: Series C*
#' 2010, 59 (2), 191-232. \doi{10.1111/j.1467-9876.2009.00701.x}
#' @examples
#' x <- data.frame(record_id = letters[1:4], medium = "soil",
#'   x_m = c(0, 1, 2, 30000), y_m = 0)
#' spatial_cell_weights(x, grid_origins = data.frame(dx = 0, dy = 0))$weights
#' @export
spatial_cell_weights <- function(cohort, cell_size = 20000, grid_origins = NULL) {
  required <- c("record_id", "medium", "x_m", "y_m")
  if (!is.data.frame(cohort) || !nrow(cohort) || !all(required %in% names(cohort)))
    stop("cohort requires record_id/medium/x_m/y_m and at least one record", call. = FALSE)
  ids <- as.character(cohort$record_id); medium <- as.character(cohort$medium)
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("record_id must be nonempty and unique", call. = FALSE)
  if (anyNA(medium) || any(!nzchar(trimws(medium))))
    stop("Every record needs an explicit medium", call. = FALSE)
  if (!is.numeric(cohort$x_m) || !is.numeric(cohort$y_m) ||
      any(!is.finite(cohort$x_m)) || any(!is.finite(cohort$y_m)))
    stop("Coordinates must be finite numeric projected metres", call. = FALSE)
  if (!is.numeric(cell_size) || length(cell_size) != 1L ||
      !is.finite(cell_size) || cell_size <= 0)
    stop("cell_size must be one positive number", call. = FALSE)
  origins <- .sr_origins(grid_origins, cell_size)
  weight <- numeric(nrow(cohort)); audits <- list()
  for (m in sort(unique(medium), method = "radix")) {
    group <- which(medium == m)
    geometry <- .sr_geometry(cohort$x_m[group], cohort$y_m[group], cell_size, origins)
    w <- geometry$weight; w <- w / max(w); w <- w / sum(w)
    weight[group] <- w
    audits[[m]] <- data.frame(medium = m, origin_id = seq_len(nrow(origins)),
      origins, occupied_parent_cells = lengths(geometry$cell_keys))
  }
  structure(list(weights = data.frame(record_id = ids, medium = medium,
    weight = weight), grid_origins = origins,
    origin_audit = do.call(rbind, audits)), class = "geocensor_cell_weights")
}

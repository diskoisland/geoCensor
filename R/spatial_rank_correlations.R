#' Weighted rank correlation
#'
#' Ranks `x` and `y` in the ordinary way (ties get their average rank), then
#' computes a weighted Pearson correlation of those ranks. This is the rank
#' correlation used in the spatial silver-association example.
#' @param x,y Finite numeric vectors of the same length.
#' @param weights Non-negative weights, one per pair. `NULL` gives equal
#'   weights, which reproduces the ordinary Spearman coefficient.
#' @return One coefficient. `NA` with fewer than two pairs, zero total weight,
#'   or no variation in the weighted ranks.
#' @details The weights affect the correlation, not the ranking: a pair with
#'   zero weight still takes part in ranking the others. There are several
#'   definitions of a weighted Spearman correlation and they don't all agree;
#'   this is one of them. Censoring isn't interpreted and missing values aren't
#'   dropped, so pass complete, uncensored pairs.
#'
#' Spearman (1904) describes ordinary rank correlation. The weighted
#' coefficient here uses the rank-then-weight definition given above.
#' @seealso [spatial_rank_correlations()]
#' @references
#' Spearman, C. (1904). The proof and measurement of association between two
#' things. *The American Journal of Psychology* 15(1), 72-101.
#' \doi{10.2307/1412159}
#' @examples
#' weighted_rank_correlation(c(1, 1, 3, 5), c(2, 4, 4, 8), c(1, 2, 1, 3))
#' @export
weighted_rank_correlation <- function(x, y, weights = NULL) {
  if (!is.numeric(x) || !is.numeric(y) || !is.null(dim(x)) || !is.null(dim(y)) || length(x) != length(y) ||
      any(!is.finite(x)) || any(!is.finite(y))) {
    stop("x and y must be finite numeric vectors of equal length", call. = FALSE)
  }
  if (is.null(weights)) weights <- rep(1, length(x))
  if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights) != length(x) ||
      any(!is.finite(weights)) || any(weights < 0)) {
    stop("weights must be finite, nonnegative and aligned with x", call. = FALSE)
  }
  .sr_weighted_cor(rank(x, ties.method = "average"),
                   rank(y, ties.method = "average"), weights)
}

.sr_weighted_cor <- function(x, y, w) {
  if (length(x) < 2L || !any(w > 0)) return(NA_real_)
  w <- w / max(w)
  w <- w / sum(w)
  x <- x - sum(w * x)
  y <- y - sum(w * y)
  denominator <- sqrt(sum(w * x * x) * sum(w * y * y))
  if (!is.finite(denominator) || denominator <= 0) return(NA_real_)
  max(-1, min(1, sum(w * x * y) / denominator))
}

.sr_integer <- function(x, name, minimum = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < minimum || x > .Machine$integer.max) {
    stop(name, " must be one whole number >= ", minimum, call. = FALSE)
  }
  as.integer(x)
}

.sr_origins <- function(origins, width) {
  if (is.null(origins)) {
    offsets <- (0:9) * width / 10
    origins <- data.frame(dx = rep(offsets, each = 10L),
                          dy = rep(offsets, times = 10L))
  }
  origins <- as.data.frame(origins)
  if (!all(c("dx", "dy") %in% names(origins)) || !nrow(origins) ||
      !is.numeric(origins$dx) || !is.numeric(origins$dy) ||
      any(!is.finite(origins$dx)) || any(!is.finite(origins$dy)) ||
      any(as.matrix(origins[c("dx", "dy")]) < 0) ||
      any(as.matrix(origins[c("dx", "dy")]) >= width) ||
      anyDuplicated(origins[c("dx", "dy")])) {
    stop("grid_origins must have unique numeric dx/dy offsets in [0, cell_size)",
         call. = FALSE)
  }
  origins[c("dx", "dy")]
}

.sr_geometry <- function(x, y, width, origins) {
  index <- matrix(0L, length(x), nrow(origins))
  keys <- vector("list", nrow(origins))
  weight <- numeric(length(x))
  for (o in seq_len(nrow(origins))) {
    cx <- floor((x - origins$dx[o]) / width)
    cy <- floor((y - origins$dy[o]) / width)
    if (any(abs(cx) >= 2^52) || any(abs(cy) >= 2^52)) {
      stop("cell_size is too small for lossless cell indices", call. = FALSE)
    }
    cell <- paste(sprintf("%.0f", cx), sprintf("%.0f", cy), sep = ":")
    keys[[o]] <- sort(unique(cell), method = "radix")
    j <- match(cell, keys[[o]])
    index[, o] <- j
    count <- tabulate(j, nbins = length(keys[[o]]))
    weight <- weight + 1 / (length(count) * count[j])
  }
  list(index = index, cell_keys = keys, weight = weight / sum(weight))
}

.sr_with_seed <- function(seed, code) {
  if (getRversion() < "3.6.0") stop("Native seeded draws require R >= 3.6.0", call. = FALSE)
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(code)
}

.sr_draw_cells <- function(geometry, origins, n_boot, mode, fixed, record_ids,
                           supplied = NULL) {
  k <- length(geometry$cell_keys)
  if (is.null(supplied)) {
    choice <- if (mode == "random") sample.int(k, n_boot, replace = TRUE) else
      rep.int(fixed, n_boot)
    counts <- vector("list", n_boot)
    for (o in sort(unique(choice))) {
      b <- which(choice == o)
      nc <- length(geometry$cell_keys[[o]])
      draws <- stats::rmultinom(length(b), nc, rep(1 / nc, nc))
      for (j in seq_along(b)) counts[[b[j]]] <- draws[, j]
    }
    return(list(record_id = record_ids, origin_id = choice,
                cell_keys = geometry$cell_keys, counts = counts))
  }
  if (!is.list(supplied) || length(supplied$origin_id) != n_boot ||
      !is.numeric(supplied$origin_id) || anyNA(supplied$origin_id) ||
      any(supplied$origin_id != floor(supplied$origin_id)) ||
      any(supplied$origin_id < 1L | supplied$origin_id > k) ||
      (mode == "fixed" && any(supplied$origin_id != fixed)) ||
      !is.list(supplied$counts) || length(supplied$counts) != n_boot ||
      !is.list(supplied$cell_keys) || length(supplied$cell_keys) != k ||
      length(supplied$record_id) != length(record_ids) ||
      anyDuplicated(supplied$record_id) ||
      !setequal(as.character(supplied$record_id), record_ids)) {
    stop("Supplied cell draws do not match this medium, replicate count or origins",
         call. = FALSE)
  }
  maps <- vector("list", k)
  for (o in seq_len(k)) {
    key <- supplied$cell_keys[[o]]
    if (anyNA(key) || anyDuplicated(key) ||
        length(key) != length(geometry$cell_keys[[o]]) ||
        !setequal(key, geometry$cell_keys[[o]])) {
      stop("Supplied cell keys do not match the current projected grid", call. = FALSE)
    }
    maps[[o]] <- match(geometry$cell_keys[[o]], key)
  }
  counts <- vector("list", n_boot)
  for (b in seq_len(n_boot)) {
    o <- supplied$origin_id[b]
    v <- supplied$counts[[b]]
    nc <- length(geometry$cell_keys[[o]])
    if (!is.numeric(v) || length(v) != nc || any(!is.finite(v)) ||
        any(v < 0 | v != floor(v)) || sum(v) != nc) {
      stop("Supplied cell multiplicities must be nonnegative integers summing to C",
           call. = FALSE)
    }
    counts[[b]] <- as.integer(v[maps[[o]]])
  }
  list(record_id = record_ids, origin_id = as.integer(supplied$origin_id),
       cell_keys = geometry$cell_keys, counts = counts)
}

# Rank scores for records that appear `frequency` times in a bootstrap draw.
# They equal the average ranks you'd get by actually repeating the rows, minus
# 1/2; a constant shift doesn't change a Pearson correlation. Records drawn zero
# times contribute nothing, so rows never need to be physically repeated.
.sr_rank_scores <- function(groups, frequency) {
  mass <- rowsum(frequency, groups, reorder = TRUE)
  cumulative <- matrix(apply(mass, 2L, cumsum), nrow(mass), ncol(mass))
  (cumulative - mass / 2)[groups, , drop = FALSE]
}

.sr_bootstrap <- function(x, y, w, index, draws, batch_size) {
  gx <- match(x, sort(unique(x)))
  gy <- match(y, sort(unique(y)))
  result <- rep(NA_real_, length(draws$origin_id))
  for (first in seq.int(1L, length(result), by = batch_size)) {
    bs <- seq.int(first, min(first + batch_size - 1L, length(result)))
    frequency <- vapply(bs, function(b)
      as.numeric(draws$counts[[b]][index[, draws$origin_id[b]]]), numeric(length(x)))
    rx <- .sr_rank_scores(gx, frequency)
    ry <- .sr_rank_scores(gy, frequency)
    mass <- frequency * w
    total <- colSums(mass)
    rx <- sweep(rx, 2L, colSums(mass * rx) / total, "-")
    ry <- sweep(ry, 2L, colSums(mass * ry) / total, "-")
    denominator <- sqrt(colSums(mass * rx * rx) * colSums(mass * ry * ry))
    value <- colSums(mass * rx * ry) / denominator
    value[!is.finite(value) | total <= 0 | denominator <= 0] <- NA_real_
    if (any(abs(value[is.finite(value)]) > 1 + 1e-10))
      stop("Bootstrap rank correlation exceeded numerical bounds", call. = FALSE)
    result[bs] <- pmax(-1, pmin(1, value))
  }
  result
}

#' Rank correlations between a target element and others, with spatial weighting
#'
#' For each companion element and medium, compares the ordinary Spearman
#' correlation with the target (silver in the manuscript) against a
#' declustered version: a weighted correlation of ordinary ranks, using
#' cell-declustering weights so densely sampled areas don't dominate. Optional
#' bootstrap intervals resample whole grid cells rather than single records,
#' to respect spatial clustering.
#' @param cohort One row per sample, with a unique `record_id`, `medium`,
#'   `source` (project label), projected `x_m` and `y_m`, and the target's
#'   `target` value and `target_status`. Status is one of `exact`, `left`,
#'   `right`, `missing`, `ambiguous` or `unresolved`; for a censored result,
#'   `target` holds the limit.
#' @param pairs Companion results, long format: `record_id`, `element`,
#'   `value` and `status` (same status words). At most one row per record and
#'   element, and every `record_id` must be in `cohort`. Extra columns are
#'   allowed.
#' @param cell_size Cell width in metres. Default 20000. Coordinates must
#'   already be suitably projected; no coordinate system or sample identity is
#'   inferred.
#' @param grid_origins Grid offsets `dx`, `dy`, each unique pair in
#'   `[0, cell_size)`. `NULL` uses 100 origins: 0, 0.1, ..., 0.9 cell widths on
#'   each axis.
#' @param weight_col Optional `cohort` column of non-negative weights to use
#'   instead. `NULL` computes equal-cell weights averaged over `grid_origins`,
#'   separately by medium, as [spatial_cell_weights()] does.
#' @param n_boot Number of bootstrap replicates. 0 gives point estimates only.
#'   Default 1000.
#' @param seed Seed for the bootstrap draws. Your own random-number state and
#'   generator type are restored afterwards.
#' @param bootstrap_origin `"random"` (default) draws a grid origin afresh for
#'   each replicate; `"fixed"` uses one origin throughout, for a separately
#'   labelled reference analysis.
#' @param fixed_origin Which row of `grid_origins` to use in fixed mode.
#' @param cell_draws A `cell_draws` component saved from an earlier run, to
#'   replay exactly the same resamples. Its cells and counts are checked
#'   against the current data first; `seed` is then ignored.
#' @param min_pairs,min_sources Report a correlation only with at least this
#'   many positive exact pairs (default 500) and at least this many distinct
#'   recorded source labels (default 2). These are display thresholds; they
#'   don't establish independent campaigns, representativeness or reliability.
#' @param min_cells Report an interval only if, on every grid origin that could
#'   be drawn, the pairs occupy at least this many cells. Default 20.
#' @param min_valid_boot Minimum number of finite replicates needed for an
#'   interval. `NULL` means 95% of `n_boot`, rounded up. When an interval isn't
#'   reported, `interval_status` says why.
#' @param batch_size Replicates computed together. Larger is faster but uses
#'   more memory. Default 32.
#' @param progress Print progress after each element and medium.
#' @return A `geoCensor_spatial_rank` list with `coefficients`, `intervals`,
#'   `bootstrap_coefficients`, `weights`, `source_counts`, `origin_audit`,
#'   `cell_draws`, `settings` and `input_audit`. The input data and censoring
#'   limits are not changed.
#' @details
#' **Grid.** A record's cell is `floor((x_m - dx) / cell_size)`,
#' `floor((y_m - dy) / cell_size)`, using the coordinates as given. Unlike
#' [cell_declustering_weights()], the grid is not moved to start at the data's
#' minimum, so use these explicit origins to replay a study exactly.
#'
#' **Which pairs count.** Only pairs where both the target and the companion are
#' exact, finite and positive (and the pair occurs once) enter a correlation.
#' Nondetects are never treated as detections or given values. The column
#' `companion_censored_percent` is Nc / (n + Nc), where n is the usable pairs
#' and Nc the pairs with an exact target but a censored companion with a usable
#' positive limit. Other exclusions, and censoring of the target, are counted
#' separately. Check duplicate samples and method eligibility beforehand; this
#' function never averages repeat analyses.
#'
#' **Bootstrap.** For each medium and replicate, an origin is chosen (or fixed)
#' and C cells are drawn with replacement from the C cells that hold any record
#' of that medium. The same draws are reused for every element, so an element
#' with few pairs doesn't change which cells are drawn. Each record's weight is
#' multiplied by how often its cell was drawn, ranks are recomputed, and the
#' weights are renormalised over the pairs. The interval is the 2.5th to 97.5th
#' percentile (R's type 7) of the replicate coefficients.
#'
#' These intervals mix resampling variation with variation from the choice of
#' origin. They are exploratory: they are conditional on this cohort, these
#' weights and this grid, and their coverage has not been calibrated. No test
#' against zero and no attribution to sources is given.
#'
#' **Reproducibility.** R and another language (or another R random-number
#' setup) won't produce the same draws from the same seed. To compare results
#' exactly, supply the same saved `cell_draws`. Seeded draws in R need R 3.6.0
#' or later.
#'
#' Spearman (1904) describes ordinary rank correlation, and Lahiri (2003)
#' provides background on resampling dependent and spatial data. The
#' whole-cell scheme, including random origin selection, is a package-specific
#' exploratory procedure; the cited background does not validate its interval
#' coverage.
#' @seealso [weighted_rank_correlation()], [spatial_cell_weights()]
#' @references
#' Spearman, C. (1904). The proof and measurement of association between two
#' things. *The American Journal of Psychology* 15(1), 72-101.
#' \doi{10.2307/1412159}
#'
#' Lahiri, S. N. (2003). *Resampling Methods for Dependent Data*.
#' Springer, New York. \doi{10.1007/978-1-4757-3803-2}
#' @examples
#' cohort <- data.frame(record_id = letters[1:6], medium = "soil",
#'   source = rep(c("A", "B"), 3), x_m = (1:6)*20000, y_m = 0,
#'   target = c(1, 1, 2, 3, 4, 8), target_status = "exact")
#' pairs <- data.frame(record_id = letters[1:6], element = "Cu",
#'   value = c(2, 4, 3, 6, 7, 9), status = "exact")
#' spatial_rank_correlations(cohort, pairs, n_boot = 0, min_pairs = 3,
#'   min_sources = 2)
#' @export
spatial_rank_correlations <- function(cohort, pairs, cell_size = 20000,
    grid_origins = NULL, weight_col = NULL, n_boot = 1000L, seed = 1L,
    bootstrap_origin = c("random", "fixed"), fixed_origin = 1L,
    cell_draws = NULL, min_pairs = 500L, min_sources = 2L, min_cells = 20L,
    min_valid_boot = NULL, batch_size = 32L, progress = FALSE) {
  needed <- c("record_id", "medium", "source", "x_m", "y_m", "target", "target_status")
  if (!is.data.frame(cohort) || !nrow(cohort) || !all(needed %in% names(cohort)))
    stop("cohort requires record_id/medium/source/x_m/y_m/target/target_status", call. = FALSE)
  if (!is.data.frame(pairs) || !nrow(pairs) ||
      !all(c("record_id", "element", "value", "status") %in% names(pairs)))
    stop("pairs requires record_id/element/value/status and at least one row", call. = FALSE)
  ids <- as.character(cohort$record_id)
  medium <- as.character(cohort$medium)
  pid <- as.character(pairs$record_id)
  elements <- as.character(pairs$element)
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("cohort record_id must be nonempty and unique; reconcile repeats upstream", call. = FALSE)
  if (anyNA(medium) || any(!nzchar(trimws(medium))))
    stop("Every cohort record needs an explicit medium", call. = FALSE)
  if (anyNA(pid) || any(!pid %in% ids))
    stop("All pair record_id values must belong to cohort", call. = FALSE)
  if (anyNA(elements) || any(!nzchar(trimws(elements))))
    stop("Every companion needs an explicit element", call. = FALSE)
  by_element <- split(seq_len(nrow(pairs)), elements)
  if (any(vapply(by_element, function(j) anyDuplicated(pid[j]) > 0L, logical(1))))
    stop("Multiple rows per record/element require analytical reconciliation upstream", call. = FALSE)
  states <- c("exact", "left", "right", "missing", "ambiguous", "unresolved")
  target_status <- as.character(cohort$target_status)
  status <- as.character(pairs$status)
  if (anyNA(target_status) || any(!target_status %in% states) ||
      anyNA(status) || any(!status %in% states))
    stop("Statuses must be explicit: exact/left/right/missing/ambiguous/unresolved", call. = FALSE)
  if (!is.numeric(cohort$target) || !is.numeric(pairs$value) ||
      !is.numeric(cohort$x_m) || !is.numeric(cohort$y_m) ||
      any(!is.finite(cohort$x_m)) || any(!is.finite(cohort$y_m)))
    stop("Concentrations must be numeric and projected coordinates finite numeric metres", call. = FALSE)
  if (!is.numeric(cell_size) || length(cell_size) != 1L ||
      !is.finite(cell_size) || cell_size <= 0)
    stop("cell_size must be one positive number", call. = FALSE)
  origins <- .sr_origins(grid_origins, cell_size)
  n_boot <- .sr_integer(n_boot, "n_boot", 0L)
  seed <- .sr_integer(seed, "seed", 0L)
  min_pairs <- .sr_integer(min_pairs, "min_pairs", 3L)
  min_sources <- .sr_integer(min_sources, "min_sources")
  min_cells <- .sr_integer(min_cells, "min_cells", 2L)
  batch_size <- .sr_integer(batch_size, "batch_size")
  bootstrap_origin <- match.arg(bootstrap_origin)
  fixed_origin <- .sr_integer(fixed_origin, "fixed_origin")
  if (fixed_origin > nrow(origins)) stop("fixed_origin is outside grid_origins", call. = FALSE)
  if (is.null(min_valid_boot)) min_valid_boot <- ceiling(.95 * n_boot)
  min_valid_boot <- .sr_integer(min_valid_boot, "min_valid_boot", as.integer(n_boot > 0))
  if (min_valid_boot > n_boot) stop("min_valid_boot exceeds n_boot", call. = FALSE)
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress))
    stop("progress must be TRUE or FALSE", call. = FALSE)
  if (!is.null(weight_col) && (!is.character(weight_col) || length(weight_col) != 1L ||
      !weight_col %in% names(cohort) || !is.numeric(cohort[[weight_col]]) ||
      any(!is.finite(cohort[[weight_col]])) || any(cohort[[weight_col]] < 0)))
    stop("weight_col must name finite nonnegative numeric cohort weights", call. = FALSE)
  if (!is.null(cell_draws) && (n_boot == 0L || !is.list(cell_draws) ||
      !isTRUE(all.equal(as.matrix(cell_draws$origins), as.matrix(origins), check.attributes = FALSE)) ||
      !identical(as.numeric(cell_draws$cell_size), as.numeric(cell_size)) ||
      !is.list(cell_draws$groups)))
    stop("cell_draws must match grid_origins and cell_size and require n_boot > 0", call. = FALSE)

  work <- function() {
    points <- intervals <- boot <- sources <- audits <- list()
    final_weights <- numeric(nrow(cohort))
    group_draws <- list()
    for (m in sort(unique(medium), method = "radix")) {
      group <- which(medium == m)
      geom <- .sr_geometry(cohort$x_m[group], cohort$y_m[group], cell_size, origins)
      w <- if (is.null(weight_col)) geom$weight else cohort[[weight_col]][group]
      if (!any(w > 0)) stop("Every medium must have positive total weight", call. = FALSE)
      w <- w / max(w); w <- w / sum(w)
      final_weights[group] <- w
      allowed <- if (bootstrap_origin == "random") seq_len(nrow(origins)) else fixed_origin
      if (n_boot > 0L) {
        if (!is.null(cell_draws) && is.null(cell_draws$groups[[m]]))
          stop("Supplied cell draws are missing medium: ", m, call. = FALSE)
        draws <- .sr_draw_cells(geom, origins, n_boot, bootstrap_origin, fixed_origin,
          ids[group], if (is.null(cell_draws)) NULL else cell_draws$groups[[m]])
        group_draws[[m]] <- draws
      }
      audits[[m]] <- data.frame(medium = m, origin_id = seq_len(nrow(origins)), origins,
        occupied_parent_cells = lengths(geom$cell_keys),
        bootstrap_selections = if (n_boot) tabulate(draws$origin_id, nrow(origins)) else 0L)
      for (e in names(by_element)) {
        rows <- by_element[[e]]
        pair <- match(ids[group], pid[rows])
        v <- pairs$value[rows][pair]
        st <- status[rows][pair]
        ag_exact <- target_status[group] == "exact" &
          is.finite(cohort$target[group]) & cohort$target[group] > 0
        good <- ag_exact & !is.na(st) & st == "exact" & is.finite(v) & v > 0
        cens <- ag_exact & !is.na(st) & st %in% c("left", "right") & is.finite(v) & v > 0
        good[is.na(good)] <- FALSE; cens[is.na(cens)] <- FALSE
        ii <- which(good); xx <- cohort$target[group][ii]; yy <- v[ii]; ww <- w[ii]
        n <- length(ii); nc <- sum(cens)
        src <- as.character(cohort$source[group][ii])
        known <- !is.na(src) & nzchar(trimws(src))
        source_counts <- table(src[known])
        ns <- length(source_counts)
        if (ns) sources[[length(sources) + 1L]] <- data.frame(medium = m, element = e,
          source = names(source_counts), n_pairs = as.integer(source_counts))
        distinct_x <- length(unique(xx)); distinct_y <- length(unique(yy))
        computable <- n >= 3L && distinct_x >= 2L && distinct_y >= 2L
        raw <- if (computable) stats::cor(xx, yy, method = "spearman") else NA_real_
        weighted <- if (computable) weighted_rank_correlation(xx, yy, ww) else NA_real_
        reasons <- character()
        if (n < min_pairs) reasons <- c(reasons, "too_few_numerical_pairs")
        if (ns < min_sources) reasons <- c(reasons, "too_few_recorded_sources")
        if (distinct_x < 2L || distinct_y < 2L) reasons <- c(reasons, "insufficient_distinct_values")
        if (computable && !is.finite(weighted)) reasons <- c(reasons, "weighted_variance_unavailable")
        cells <- vapply(allowed, function(o) length(unique(geom$index[ii, o])), integer(1))
        support_min <- min(cells)
        k <- length(points) + 1L
        points[[k]] <- data.frame(element = e, medium = m, n_pairs = n,
          source_labels = ns, unknown_source_pairs = sum(!known),
          companion_censored = nc, companion_censored_percent = if (n + nc) 100 * nc / (n + nc) else NA_real_,
          parent_medium_records = length(group),
          target_censored_records = sum(target_status[group] %in% c("left", "right")),
          target_other_excluded = sum(!ag_exact & !target_status[group] %in% c("left", "right")),
          other_pair_exclusions = sum(ag_exact & !good & !cens),
          distinct_target = distinct_x, distinct_companion = distinct_y,
          unweighted_rs = raw, weighted_rs = weighted,
          minimum_occupied_pair_cells = support_min,
          display_supported = !length(reasons), display_hold_reasons = paste(reasons, collapse = ";"))
        istatus <- if (!n_boot) "not_requested" else if (length(reasons))
          "not_display_supported" else if (support_min < min_cells)
          "insufficient_occupied_cells" else "estimated_exploratory"
        values <- numeric(); lower <- upper <- NA_real_; valid <- 0L
        if (istatus == "estimated_exploratory") {
          values <- .sr_bootstrap(xx, yy, ww, geom$index[ii, , drop = FALSE], draws, batch_size)
          finite <- values[is.finite(values)]; valid <- length(finite)
          if (valid >= min_valid_boot) {
            limits <- stats::quantile(finite, c(.025, .975), type = 7, names = FALSE)
            lower <- limits[1]; upper <- limits[2]
          } else istatus <- "too_few_valid_replicates"
          boot[[k]] <- data.frame(element = e, medium = m,
            replicate = seq_len(n_boot), weighted_rs = values)
        }
        intervals[[k]] <- data.frame(element = e, medium = m,
          lower_95 = lower, upper_95 = upper, valid_replicates = valid,
          requested_replicates = n_boot, interval_status = istatus)
        if (progress) message(m, " / ", e, ": ", n, " pairs; ", istatus,
                              if (length(values)) paste0(" (", valid, " valid draws)") else "")
      }
    }
    bind <- function(x) if (length(x)) do.call(rbind, x) else data.frame()
    result <- list(coefficients = bind(points), intervals = bind(intervals),
      bootstrap_coefficients = bind(boot),
      weights = data.frame(record_id = ids, medium = medium, weight = final_weights),
      source_counts = bind(sources), origin_audit = bind(audits),
      cell_draws = list(cell_size = cell_size, origins = origins, groups = group_draws,
        generation = if (is.null(cell_draws)) "native_R" else "supplied", 
        seed = if (is.null(cell_draws)) seed else cell_draws$seed),
      settings = list(cell_size = cell_size, grid_origins = origins, n_boot = n_boot,
        seed = if (is.null(cell_draws)) seed else NULL, bootstrap_origin = bootstrap_origin,
        fixed_origin = fixed_origin, draws = if (is.null(cell_draws)) "native_R" else "supplied",
        rng_kind = if (is.null(cell_draws) && n_boot) c("Mersenne-Twister", "Inversion", "Rejection") else NULL,
        min_pairs = min_pairs, min_sources = min_sources, min_cells = min_cells,
        min_valid_boot = min_valid_boot, weight_source = if (is.null(weight_col)) "explicit_origin_cell_weights" else weight_col,
        estimator = "weighted_Pearson_of_ordinary_average_ranks",
        interval_interpretation = "Exploratory, pointwise, conditional on cohort, fixed weights and origin/cell resampling; coverage not calibrated.",
        R_version = R.version.string),
      input_audit = list(cohort_records = nrow(cohort), companion_ledger_rows = nrow(pairs),
        mediums = sort(unique(medium)), elements = names(by_element),
        coordinate_rule = "Projected metres; no recentering or CRS inference",
        observation_rule = "Unique analysis records; no claim of independent physical sites"))
    class(result) <- c("geoCensor_spatial_rank", "list")
    result
  }
  if (n_boot > 0L && is.null(cell_draws)) .sr_with_seed(seed, work()) else work()
}

#' @noRd
#' @export
print.geoCensor_spatial_rank <- function(x, ...) {
  cat("Spatial rank correlations\n",
      x$input_audit$cohort_records, " cohort records; ",
      sum(x$coefficients$display_supported), " supported comparisons\n",
      x$settings$n_boot, " replicates; ", x$settings$draws, " cell draws\n",
      "Intervals are exploratory; coverage is not calibrated.\n", sep = "")
  invisible(x)
}

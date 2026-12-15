#' Flag and explain element-specific anomalies from a compositional PCA
#'
#' Takes the residual anomalies of [pca_coda_map()] (samples whose element is
#' at least `ratio_threshold` times its reconstruction from the leading
#' components; a clr-relative ratio, see [pca_coda_map()]) and
#' adds the checks needed before reading any of them as a lead: whether the
#' analytical batch looks responsible, whether nearby samples from other
#' batches agree, how far the sample is from known sites (for example USGS
#' MRDS), and which mapped geological unit it sits in. It also summarises,
#' per element, how strongly anomalies concentrate near known sites and in
#' each geological unit.
#'
#' @param fit A [pca_coda()] result whose input matrix had `record_id` row
#'   names.
#' @param coords Data frame with `record_id`, `x_m` and `y_m` (projected metres)
#'   for the samples in `fit`, plus any column named in `batch`.
#' @param element Element names to report.
#' @param n_components,ratio_threshold As in [pca_coda_map()]. Defaults 3 and 4.
#' @param batch Optional name of a `coords` column identifying the analytical
#'   batch (for example `"job_id"`). Without it the batch checks are skipped.
#' @param neighbour_radius Radius (m) for the support check. Default 5000.
#' @param batch_cell Cell width (m) inside which batches are compared, so that
#'   geology is shared. Default 20000.
#' @param sites Optional data frame of known sites with `x_m`, `y_m` (same
#'   projection as `coords`) and `commodity` (text listing the commodities, e.g.
#'   MRDS `commod1`); optional `name` and logical `producer`.
#' @param site_patterns Named character vector of regular expressions matched
#'   against `sites$commodity`, one per element (e.g. `c(W = "Tungsten")`).
#'   Elements without a pattern use their symbol as a whole word
#'   (`"\\bCo\\b"`), so `"Co"` does not match "Copper" or "Coal"; MRDS
#'   lists commodities by name, so give a pattern for every element. A
#'   warning names elements whose pattern matches no site.
#' @param site_distances Distances (m) at which nearness to sites is
#'   tabulated. Default `c(2000, 5000)`.
#' @param geology Optional `sf` polygon layer; `geology_col` names the
#'   column(s) used as the unit label (pasted with " | ").
#' @param geology_col Column name(s) in `geology`.
#' @param min_unit_samples Units with fewer samples are left out of the
#'   geology summary. A whole number of at least 1; default 30.
#' @param concentration Optional matrix or data frame of raw concentrations
#'   (rows named by `record_id`, columns by element) to compare the residual
#'   with raw concentration as a way of finding known sites.
#' @param crs CRS of `x_m`/`y_m`, used to place samples on `geology`.
#' @param n_perm Permutations for the batch test. Default 50. The p-value is
#'   `(1 + #{permuted >= observed}) / (1 + n_perm)`, so it is never 0.
#' @param seed Seed for the permutations.
#'
#' @return A list of class `geocensor_anomaly_report` with
#'   * `anomalies`: one row per anomalous sample and element with its ratio,
#'     batch, the batch's offset and anomaly count, neighbours from other
#'     batches, distances to sites, geological unit, the flags described in
#'     Details and an overall `status`;
#'   * `elements`: per element, counts by status and nearness to sites for
#'     anomalies and for all samples, with the enrichment ratio and the area
#'     under the ROC curve for finding samples near sites by residual (and by
#'     raw concentration when given);
#'   * `batch_test`: per element, whether the test was assessed, the cells and
#'     samples compared, the share of within-cell residual variance explained
#'     by batch, the share expected if batch did not matter (permuting batches
#'     within cells), a permutation p-value, and how many batches were
#'     assessed for an offset;
#'   * `geology`: per element and unit, samples, anomalies, the anomaly rate and
#'     its ratio to the element's overall rate;
#'   * `residuals` (all samples, for maps) and `settings`, which records every
#'     argument that shapes the result (including `n_perm`, `seed`,
#'     `geology_col`, `min_unit_samples`, the site and geology counts, any
#'     `"source"` attribute on `sites` or `geology`, the PCA method of `fit`
#'     (`pca_method`) and the package version).
#'
#' An element with no anomaly returns zero-row tables and a zero count in
#' `elements`; it does not stop a multi-element report.
#'
#' @details
#' **Flags and status.** Each anomaly gets one status, in this order of
#' precedence:
#' * `possible batch artefact`: its batch runs high against other known
#'   batches in the cells they share (the median over such cells of the
#'   within-cell difference of medians is at least 2x; a batch sharing no cell
#'   with another known batch is not assessed), or it holds at least
#'   4 of the element's anomalies with at least 10% of its own samples
#'   anomalous and at least one sample from another batch lies within
#'   `neighbour_radius`; and no sample from another batch within
#'   `neighbour_radius` is anomalous. A batch that simply sampled a real
#'   cluster, with no other batch nearby to compare, is `unverifiable`, not an
#'   artefact;
#' * `supported`: within `neighbour_radius`, at least one sample from another
#'   batch is also anomalous, or at least two are at least 2x their prediction;
#' * `isolated`: samples from other batches are nearby but do not agree;
#' * `unverifiable`: no sample from another batch is within reach.
#' Without `batch`, support is judged from any neighbour. A missing, blank or
#' whitespace batch ID is unknown: such samples are not pooled into one batch
#' (each is its own batch for the counts), they never count as other-batch
#' support for a neighbour, and an anomaly whose own batch is unknown has no
#' other-batch neighbours, so it is at best `unverifiable`. Spatial agreement
#' from any neighbour, whatever its batch, is reported separately in
#' `neighbours_2x` and `neighbours_anomalous`. A status is a
#' screening label, not a test: an isolated anomaly can be a real, very local
#' source, and a supported one can be shared contamination.
#'
#' **Batch test.** Only cells holding at least two known batches enter the
#' test; with fewer than four such samples, or no residual variance within
#' them, `batch_test$assessed` is `FALSE` and the statistics are `NA`.
#' Permuting batches within cells keeps each cell's batch mix
#' but not where in the cell each batch sampled. Where batches cover different
#' parts of a cell (as field campaigns usually do) and the residual varies
#' within cells, the share explained by batch exceeds the permutation
#' expectation without any batch effect, so a small p-value means "batch or
#' location within the cell", not batch alone.
#'
#' **Sites.** Distances use straight lines. Enrichment compares the share of
#' anomalies within each distance of a matching site with the share of all
#' samples; it shows association, not cause, and depends on how completely the
#' site database records that commodity.
#'
#' **Geology.** Samples are placed in the polygon that contains them. Stream
#' sediments integrate their catchment, so the unit at the sample point is
#' only a proxy for the rocks upstream.
#' @seealso [pca_coda_map()], [write_anomaly_report()]
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   # Synthetic positive concentrations and projected coordinates (metres).
#'   set.seed(12)
#'   n <- 80L
#'   x <- cbind(Ag = rlnorm(n, log(0.1), 0.3), Cu = rlnorm(n, log(20), 0.3),
#'              Pb = rlnorm(n, log(15), 0.3), Zn = rlnorm(n, log(60), 0.3))
#'   rownames(x) <- paste0("demo", seq_len(n))
#'   x[1:3, "Ag"] <- 20 * x[1:3, "Ag"]
#'   coords <- data.frame(record_id = rownames(x), x_m = runif(n, 0, 30000),
#'                        y_m = runif(n, 0, 30000), batch = rep(c("A", "B"), n / 2))
#'   fit <- pca_coda(x, method = "classical")
#'   report <- anomaly_report(fit, coords, element = "Ag", n_components = 0,
#'                             batch = "batch", n_perm = 9, seed = 1L)
#'   report$elements
#'   head(report$anomalies[c("record_id", "element", "status")])
#'   # Screening labels do not identify physical sources or contamination.
#' } else {
#'   message("The optional sf package is needed for spatial screening.")
#' }
#' @export
anomaly_report <- function(fit, coords, element, n_components = 3L, ratio_threshold = 4,
                           batch = NULL, neighbour_radius = 5000, batch_cell = 20000,
                           sites = NULL, site_patterns = NULL, site_distances = c(2000, 5000),
                           geology = NULL, geology_col = NULL, min_unit_samples = 30L,
                           concentration = NULL,
                           crs = paste0("+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 ",
                                        "+lat_2=45.5 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"),
                           n_perm = 50L, seed = 1L) {
  if (!requireNamespace("sf", quietly = TRUE)) stop("anomaly_report() needs the sf package", call. = FALSE)
  if (!inherits(fit, "geocensor_pca_coda")) stop("fit must be a pca_coda() result", call. = FALSE)
  if (is.null(rownames(fit$scores))) stop("fit needs record_id row names", call. = FALSE)
  if (!is.data.frame(coords) || !all(c("record_id", "x_m", "y_m") %in% names(coords)))
    stop("coords needs record_id, x_m and y_m", call. = FALSE)
  if (!is.null(batch) && (!is.character(batch) || length(batch) != 1L || !batch %in% names(coords)))
    stop("batch must name a column of coords", call. = FALSE)
  for (nm in c("neighbour_radius", "batch_cell")) {
    v <- get(nm); if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0)
      stop(nm, " must be a positive number of metres", call. = FALSE)
  }
  if (!is.numeric(site_distances) || !length(site_distances) || any(!is.finite(site_distances)) || any(site_distances <= 0))
    stop("site_distances must be positive numbers of metres", call. = FALSE)
  if (!is.null(sites) && (!is.data.frame(sites) || !all(c("x_m", "y_m", "commodity") %in% names(sites))))
    stop("sites needs x_m, y_m and commodity", call. = FALSE)
  if (!is.null(geology) && (!inherits(geology, "sf") || is.null(geology_col) || !all(geology_col %in% names(geology))))
    stop("geology must be an sf layer and geology_col must name its unit column(s)", call. = FALSE)
  if (!is.numeric(n_perm) || length(n_perm) != 1L || !is.finite(n_perm) || n_perm < 1 || n_perm != round(n_perm))
    stop("n_perm must be a whole number of at least 1", call. = FALSE)
  if (!is.numeric(min_unit_samples) || length(min_unit_samples) != 1L || !is.finite(min_unit_samples) ||
      min_unit_samples < 1 || min_unit_samples != round(min_unit_samples))
    stop("min_unit_samples must be a whole number of at least 1", call. = FALSE)
  min_unit_samples <- as.integer(min_unit_samples)

  m <- pca_coda_map(fit, coords, value = "residual", element = element,
                    n_components = n_components, ratio_threshold = ratio_threshold)
  res <- m$data
  ids <- rownames(fit$scores)
  cc <- coords[match(ids, as.character(coords$record_id)), , drop = FALSE]
  bt <- if (is.null(batch)) rep("all", length(ids)) else trimws(as.character(cc[[batch]]))
  # A blank or whitespace ID is missing, not a batch.
  bt[!is.na(bt) & !nzchar(bt)] <- NA_character_
  known <- !is.na(bt)
  # A missing batch is unknown, not a batch: give each such sample its own label
  # so missing values never form a pseudo-batch.
  bt[!known] <- paste0("<unknown>", which(!known))
  res$batch <- bt[match(res$record_id, ids)]
  thr <- log(ratio_threshold)
  pts <- sf::st_as_sf(data.frame(i = seq_along(ids), x = cc$x_m, y = cc$y_m), coords = c("x", "y"), crs = crs)
  cell <- paste(floor(cc$x_m / batch_cell), floor(cc$y_m / batch_cell))

  # Batch offsets, compared within cells. For a batch, in each cell where it
  # and other batches both have at least `min_cell` samples, take the
  # difference of medians (batch minus others); the batch's offset is the
  # median of those within-cell contrasts, and the number of cells compared is
  # kept. Pooling residuals across cells first would confound the batch with
  # the mix of cells it sampled (a batch that worked a high-background area
  # would look high everywhere), so a batch with no cell shared with another
  # known batch is not assessed (NA) rather than compared.
  min_cell <- 3L
  offsets <- function(r) {
    empty <- list(offset = stats::setNames(numeric(0), character(0)), cells = stats::setNames(integer(0), character(0)))
    if (is.null(batch)) return(empty)
    kb <- which(known)
    by_cell <- split(kb, cell[kb])
    bl <- split(seq_along(r), bt)
    off <- vapply(names(bl), function(b) {
      i <- bl[[b]]
      if (!known[i[1]]) return(c(NA_real_, 0))
      con <- unlist(lapply(unique(cell[i]), function(cl) {
        mine <- i[cell[i] == cl]; others <- setdiff(by_cell[[cl]], i)
        if (length(mine) < min_cell || length(others) < min_cell) NULL
        else stats::median(r[mine]) - stats::median(r[others])
      }))
      if (!length(con)) c(NA_real_, 0) else c(stats::median(con), length(con))
    }, numeric(2))
    list(offset = off[1, ], cells = stats::setNames(as.integer(off[2, ]), names(bl)))
  }
  eta <- function(r, cl, gr) {
    rc <- r - stats::ave(r, cl); rg <- stats::ave(r, paste(cl, gr)) - stats::ave(r, cl)
    sum(rg^2) / sum(rc^2)
  }
  near <- sf::st_is_within_distance(pts, pts, dist = neighbour_radius)

  site_pts <- if (!is.null(sites) && nrow(sites)) sf::st_as_sf(sites, coords = c("x_m", "y_m"), crs = crs, remove = FALSE)
  unit <- NULL
  if (!is.null(geology)) {
    g <- sf::st_make_valid(geology)
    lab <- do.call(paste, c(lapply(geology_col, function(cn) as.character(g[[cn]])), sep = " | "))
    g <- sf::st_sf(unit = lab, geometry = sf::st_geometry(g))
    hit <- sf::st_intersects(sf::st_transform(pts, sf::st_crs(g)), g)
    unit <- vapply(hit, function(h) if (length(h)) g$unit[h[1]] else NA_character_, "")
  }

  out <- list(); el_tab <- list(); bt_tab <- list(); geo_tab <- list()
  for (e in element) {
    # Align by record_id rather than relying on the row order of the map data.
    re <- res[res$element == e, , drop = FALSE]
    r <- re$log_residual[match(ids, re$record_id)]
    an <- which(r >= thr)                       # may be empty: a quiet element
    ofs <- offsets(r); off <- ofs$offset
    n_an_batch <- tapply(r >= thr, bt, sum); frac_an_batch <- tapply(r >= thr, bt, mean)
    rows <- data.frame(element = rep(e, length(an)), record_id = ids[an], x_m = cc$x_m[an], y_m = cc$y_m[an],
                       ratio = exp(r[an]), batch = bt[an], stringsAsFactors = FALSE)
    rows$batch_offset_ratio <- if (length(off)) exp(unname(off[bt[an]])) else rep(NA_real_, length(an))
    rows$batch_offset_cells <- if (length(off)) as.integer(unname(ofs$cells[bt[an]])) else rep(NA_integer_, length(an))
    rows$batch_anomalies <- as.integer(n_an_batch[bt[an]])
    rows$batch_anomalous_share <- round(as.numeric(frac_an_batch[bt[an]]), 3)
    nb <- lapply(an, function(i) setdiff(near[[i]], i))
    # Spatial support from any neighbour, whatever its batch.
    rows$n_neighbours <- lengths(nb)
    rows$neighbours_2x <- vapply(nb, function(j) sum(r[j] >= log(2)), 0L)
    rows$neighbours_anomalous <- vapply(nb, function(j) sum(r[j] >= thr), 0L)
    # Other-batch neighbours: both the anomaly's batch and the neighbour's must
    # be known and differ; an unknown batch on either side cannot show that
    # the anomaly is independent of its batch.
    other <- lapply(seq_along(an), function(k) {
      j <- nb[[k]]
      if (is.null(batch)) j else if (!known[an[k]]) integer(0) else j[known[j] & bt[j] != bt[an[k]]]
    })
    rows$n_other_batch_neighbours <- lengths(other)
    rows$other_batch_neighbours_2x <- vapply(other, function(j) sum(r[j] >= log(2)), 0L)
    rows$other_batch_neighbours_anomalous <- vapply(other, function(j) sum(r[j] >= thr), 0L)
    # The count rule needs something to compare with: at least one sample from
    # another batch nearby. Without one the anomaly is unverifiable, not an
    # artefact (a batch that sampled a real cluster holds many anomalies too).
    rows$batch_flag <- if (is.null(batch)) rep(FALSE, length(an)) else
      (!is.na(rows$batch_offset_ratio) & rows$batch_offset_ratio >= 2) |
      (rows$batch_anomalies >= 4 & rows$batch_anomalous_share >= 0.10 & rows$n_other_batch_neighbours > 0)
    supported <- rows$other_batch_neighbours_anomalous >= 1 | rows$other_batch_neighbours_2x >= 2
    rows$status <- ifelse(rows$batch_flag & rows$other_batch_neighbours_anomalous == 0, "possible batch artefact",
                   ifelse(supported, "supported",
                   ifelse(rows$n_other_batch_neighbours > 0, "isolated", "unverifiable")))
    near_tab <- NULL
    if (!is.null(sites)) {
      pat <- .anomaly_site_pattern(e, site_patterns)
      sel <- grepl(pat, sites$commodity)
      if (!any(sel)) warning(sprintf("no site's commodity matches the pattern for %s (%s); give site_patterns", e, pat),
                             call. = FALSE)
      d_all <- if (any(sel)) as.numeric(sf::st_distance(pts, site_pts[sel, ][sf::st_nearest_feature(pts, site_pts[sel, ]), ], by_element = TRUE)) else rep(Inf, length(ids))
      rows$km_to_matching_site <- round(d_all[an] / 1000, 2)
      rows$matching_site <- if (length(an) && any(sel) && "name" %in% names(sites))
        sites$name[sel][sf::st_nearest_feature(pts[an, ], site_pts[sel, ])] else rep(NA_character_, length(an))
      rows$km_to_any_site <- if (length(an) && nrow(sites)) {
        k_any <- sf::st_nearest_feature(pts[an, ], site_pts)
        round(as.numeric(sf::st_distance(pts[an, ], site_pts[k_any, ], by_element = TRUE)) / 1000, 2)
      } else rep(NA_real_, length(an))
      near_tab <- do.call(cbind, lapply(site_distances, function(dd) {
        a <- if (length(an)) mean(d_all[an] <= dd) else NA_real_; b <- mean(d_all <= dd)
        stats::setNames(data.frame(round(100 * a, 2), round(100 * b, 2), if (b > 0) round(a / b, 1) else NA_real_),
                        paste0(c("pct_anomalies_within_", "pct_all_within_", "enrichment_"), dd / 1000, "km"))
      }))
      # AUCs are computed on one common set of records: finite residual and,
      # when raw concentration is given, finite log concentration too.
      y <- d_all <= max(site_distances)
      rc <- if (!is.null(concentration) && e %in% colnames(concentration))
        log(as.numeric(as.matrix(concentration)[match(ids, rownames(concentration)), e])) else NULL
      elig <- is.finite(r) & (if (is.null(rc)) TRUE else is.finite(rc)) & any(sel)
      can <- any(y[elig]) && !all(y[elig])
      near_tab$auc_residual <- if (can) round(.anomaly_auc(r[elig], y[elig]), 3) else NA_real_
      if (!is.null(rc)) near_tab$auc_raw <- if (can) round(.anomaly_auc(rc[elig], y[elig]), 3) else NA_real_
      near_tab$auc_records <- if (can) sum(elig) else 0L
      near_tab$matching_sites <- sum(sel)
    }
    if (!is.null(unit)) {
      rows$geology_unit <- unit[an]
      ok <- !is.na(unit)
      if (any(ok)) {
        t_all <- table(unit[ok]); t_an <- table(factor(unit[intersect(an, which(ok))], levels = names(t_all)))
        base <- length(intersect(an, which(ok))) / sum(ok)
        gt <- data.frame(element = e, unit = names(t_all), samples = as.integer(t_all), anomalies = as.integer(t_an),
                         stringsAsFactors = FALSE)
        gt$anomaly_rate_pct <- round(100 * gt$anomalies / gt$samples, 2)
        gt$ratio_to_overall <- round(gt$anomalies / gt$samples / base, 2)
        geo_tab[[e]] <- gt[gt$samples >= min_unit_samples, ][order(-gt$ratio_to_overall[gt$samples >= min_unit_samples]), ]
      }
    }
    if (!is.null(batch)) {
      # Only cells holding at least two known batches inform the test; with
      # none, or no residual variance within them, the test is not assessed.
      kb <- known
      cl_ok <- kb & cell %in% names(which(tapply(bt[kb], cell[kb], function(v) length(unique(v))) >= 2))
      ss <- if (any(cl_ok)) sum((r[cl_ok] - stats::ave(r[cl_ok], cell[cl_ok]))^2) else 0
      if (sum(cl_ok) >= 4L && ss > 0) {
        obs <- eta(r[cl_ok], cell[cl_ok], bt[cl_ok])
        perm <- .with_seed(seed, replicate(n_perm, eta(r[cl_ok], cell[cl_ok],
                  stats::ave(seq_len(sum(cl_ok)), cell[cl_ok], FUN = function(i) sample(bt[cl_ok][i])))))
        bt_tab[[e]] <- data.frame(element = e, assessed = TRUE, cells_compared = length(unique(cell[cl_ok])),
                                  samples_compared = sum(cl_ok), share_explained_by_batch = round(obs, 3),
                                  expected_without_batch_effect = round(mean(perm), 3),
                                  excess = round(obs - mean(perm), 3), p_value = (1 + sum(perm >= obs)) / (1 + n_perm),
                                  batches_assessed = sum(!is.na(off)), batches_2x_high = sum(exp(off) >= 2, na.rm = TRUE))
      } else {
        bt_tab[[e]] <- data.frame(element = e, assessed = FALSE, cells_compared = length(unique(cell[cl_ok])),
                                  samples_compared = sum(cl_ok), share_explained_by_batch = NA_real_,
                                  expected_without_batch_effect = NA_real_, excess = NA_real_, p_value = NA_real_,
                                  batches_assessed = sum(!is.na(off)), batches_2x_high = sum(exp(off) >= 2, na.rm = TRUE))
      }
    }
    st <- table(factor(rows$status, c("supported", "isolated", "unverifiable", "possible batch artefact")))
    et <- data.frame(element = e, anomalies = length(an), n_10x = sum(r >= log(10)),
                     supported = st[["supported"]], isolated = st[["isolated"]],
                     unverifiable = st[["unverifiable"]], possible_batch_artefact = st[["possible batch artefact"]])
    el_tab[[e]] <- if (is.null(near_tab)) et else cbind(et, near_tab)
    out[[e]] <- rows
  }
  anomalies <- do.call(rbind, out); rownames(anomalies) <- NULL
  anomalies <- anomalies[order(anomalies$element, -anomalies$ratio), ]
  anomalies$ratio <- signif(anomalies$ratio, 4)
  anomalies$batch_offset_ratio <- signif(anomalies$batch_offset_ratio, 3)
  structure(list(anomalies = anomalies, elements = do.call(rbind, el_tab),
                 batch_test = if (length(bt_tab)) do.call(rbind, bt_tab),
                 geology = if (length(geo_tab)) do.call(rbind, geo_tab),
                 residuals = res, unit = unit,
                 settings = list(element = element, n_components = n_components, ratio_threshold = ratio_threshold,
                                 pca_method = if (is.null(fit$method)) NA_character_ else as.character(fit$method),
                                 batch = batch, neighbour_radius = neighbour_radius, batch_cell = batch_cell,
                                 batch_offset_rule = sprintf("median over cells of (batch median - other known batches' median), cells with >= %d samples on each side", min_cell),
                                 n_perm = n_perm, seed = seed,
                                 site_distances = site_distances, sites = !is.null(sites),
                                 n_sites = if (is.null(sites)) 0L else nrow(sites),
                                 site_source = attr(sites, "source"),
                                 site_patterns = vapply(element, .anomaly_site_pattern, "", site_patterns = site_patterns),
                                 geology = !is.null(geology), geology_col = geology_col,
                                 geology_source = if (is.null(geology)) NULL else attr(geology, "source"),
                                 min_unit_samples = min_unit_samples,
                                 concentration = !is.null(concentration), crs = crs,
                                 geoCensor_version = as.character(utils::packageVersion("geoCensor"))),
                 sites = if (!is.null(sites)) sites),
            class = "geocensor_anomaly_report")
}

# Words for the reconstruction: "PC1-PCk", or "the compositional centre" when
# n_components = 0; and the PCA method actually used, or generic wording.
.anomaly_recon_label <- function(k) if (k >= 1) sprintf("PC1-PC%d", as.integer(k)) else "the compositional centre (no components)"
.anomaly_pca_label <- function(method) {
  if (length(method) == 1L && !is.na(method) && nzchar(method)) sprintf("%s compositional PCA", method) else "compositional PCA"
}

# Commodity pattern for an element: the caller's, or the symbol as a whole word.
.anomaly_site_pattern <- function(e, site_patterns) {
  if (!is.null(site_patterns) && e %in% names(site_patterns)) site_patterns[[e]] else paste0("\\b", e, "\\b")
}

.anomaly_auc <- function(score, y) {
  ok <- is.finite(score); r <- rank(score[ok]); y <- y[ok]
  (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))
}

#' @export
print.geocensor_anomaly_report <- function(x, ...) {
  cat(sprintf("Anomaly report: %s (>= %gx the %s reconstruction, clr-relative)\n", paste(x$settings$element, collapse = ", "),
              x$settings$ratio_threshold, .anomaly_recon_label(x$settings$n_components)))
  e <- x$elements
  cols <- intersect(c("element", "anomalies", "supported", "isolated", "unverifiable", "possible_batch_artefact",
                      grep("^enrichment_", names(e), value = TRUE), "auc_residual", "auc_raw"), names(e))
  print(e[, cols], row.names = FALSE)
  if (!is.null(x$batch_test)) {
    cat("\nBatch effect within cells (a small p means batch or location within the cell):\n")
    print(x$batch_test, row.names = FALSE)
  }
  invisible(x)
}

# Use the same escaping for HTML text and quoted attributes. CSV values and
# map labels retain their original text.
.anomaly_html_escape <- function(x) {
  x <- as.character(x)
  for (pair in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"),
                    c('"', "&quot;"), c("'", "&#39;")))
    x <- gsub(pair[1], pair[2], x, fixed = TRUE)
  x
}

# Keep ordinary element filenames, with one flat, portable name per map.
# Deduplicate without regard to case because reports also run on Windows.
.anomaly_map_files <- function(element) {
  stem <- substr(gsub("[^A-Za-z0-9._-]", "_", enc2utf8(as.character(element))), 1L, 80L)
  stem[is.na(stem) | !nzchar(stem)] <- "element"
  used <- character()
  fold_ascii <- function(x) chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", x)
  vapply(stem, function(x) {
    name <- paste0("map_", x, ".png"); i <- 1L
    while (fold_ascii(name) %in% used) {
      i <- i + 1L
      name <- paste0("map_", x, "_", i, ".png")
    }
    used <<- c(used, fold_ascii(name))
    name
  }, "", USE.NAMES = FALSE)
}

#' Write an anomaly report to a folder
#'
#' Writes the tables of an [anomaly_report()] as CSV files, one map per
#' element (anomalies coloured by status over all samples, with matching sites
#' if given), and `report.html`, a single page summarising everything. Text is
#' HTML-escaped; map filenames are made safe and unique within the folder.
#'
#' @param report An [anomaly_report()] result.
#' @param dir Output folder; created if needed. Existing files of the same
#'   names are overwritten. Existing symbolic links are refused on macOS and
#'   Linux; on Windows, R cannot detect them, so use a fresh output folder.
#' @param title Report title, displayed as plain text.
#' @param borders Draw US state borders on the maps (needs `maps`).
#' @return The paths written, invisibly.
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   # Synthetic positive concentrations and projected coordinates (metres).
#'   set.seed(12)
#'   n <- 80L
#'   x <- cbind(Ag = rlnorm(n, log(0.1), 0.3), Cu = rlnorm(n, log(20), 0.3),
#'              Pb = rlnorm(n, log(15), 0.3), Zn = rlnorm(n, log(60), 0.3))
#'   rownames(x) <- paste0("demo", seq_len(n))
#'   x[1:3, "Ag"] <- 20 * x[1:3, "Ag"]
#'   coords <- data.frame(record_id = rownames(x), x_m = runif(n, 0, 30000),
#'                        y_m = runif(n, 0, 30000), batch = rep(c("A", "B"), n / 2))
#'   fit <- pca_coda(x, method = "classical")
#'   report <- anomaly_report(fit, coords, element = "Ag", n_components = 0,
#'                             batch = "batch", n_perm = 9, seed = 1L)
#'   # Only this newly generated temporary directory is written and removed.
#'   out <- tempfile("geocensor-report-")
#'   paths <- write_anomaly_report(report, out,
#'                                title = "Synthetic screening example", borders = FALSE)
#'   basename(paths)
#'   file.exists(file.path(out, "report.html"))
#'   unlink(out, recursive = TRUE)
#' } else {
#'   message("The optional sf package is needed to create this spatial report.")
#' }
#' @export
write_anomaly_report <- function(report, dir, title = "Element-specific anomaly report", borders = TRUE) {
  if (!inherits(report, "geocensor_anomaly_report")) stop("report must be an anomaly_report() result", call. = FALSE)
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir)) stop("dir must be a folder path", call. = FALSE)
  if (!is.character(title) || length(title) != 1L || is.na(title)) stop("title must be a single string", call. = FALSE)
  return_dir <- dir
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(dir)) stop("dir could not be created", call. = FALSE)
  dir <- normalizePath(dir, winslash = "/", mustWork = TRUE)
  map_names <- .anomaly_map_files(report$settings$element)
  # All output names are flat and generated here. Refuse existing symlinks,
  # including dangling ones, before writing anything through an old report.
  output_names <- c("anomalies.csv", "element_summary.csv", "batch_test.csv",
                    "geology_summary.csv", "report.html", map_names)
  for (name in output_names) {
    f <- file.path(dir, name)
    link <- Sys.readlink(f)
    if ((!is.na(link) && nzchar(link)) || dir.exists(f))
      stop("report output must not be a symbolic link or directory: ", name, call. = FALSE)
  }
  files <- character()
  w <- function(df, name) if (!is.null(df)) { f <- file.path(dir, name); utils::write.csv(df, f, row.names = FALSE); files <<- c(files, f) }
  w(report$anomalies, "anomalies.csv"); w(report$elements, "element_summary.csv")
  w(report$batch_test, "batch_test.csv"); w(report$geology, "geology_summary.csv")
  crs <- report$settings$crs
  status_cols <- c("supported" = "#1b7837", "isolated" = "#f4a259", "unverifiable" = "grey45",
                   "possible batch artefact" = "#b2182b")
  bg <- report$residuals[report$residuals$element == report$settings$element[1], c("x_m", "y_m")]
  states <- if (borders && requireNamespace("maps", quietly = TRUE))
    sf::st_transform(sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)), crs)
  bb <- c(range(bg$x_m), range(bg$y_m)); pad <- 0.02 * max(diff(bb[1:2]), diff(bb[3:4]))
  imgs <- character()
  for (i in seq_along(report$settings$element)) {
    e <- report$settings$element[i]
    a <- report$anomalies[report$anomalies$element == e, ]
    a$status <- factor(a$status, names(status_cols)); a <- a[order(a$ratio), ]
    p <- ggplot2::ggplot()
    if (!is.null(states)) p <- p + ggplot2::geom_sf(data = states, fill = "white", colour = "grey60", linewidth = 0.25)
    p <- p + ggplot2::geom_point(data = bg, ggplot2::aes(.data$x_m, .data$y_m), colour = "grey85", size = 0.05, stroke = 0)
    if (!is.null(report$sites)) {
      s <- report$sites[grepl(report$settings$site_patterns[[e]], report$sites$commodity), ]
      if (nrow(s)) p <- p + ggplot2::geom_point(data = s, ggplot2::aes(.data$x_m, .data$y_m), shape = 2,
                                               colour = "#1d3557", size = 0.7, stroke = 0.3)
    }
    # A quiet element has no anomaly layer and therefore no colour or size
    # scale (an unused manual scale warns under ggplot2 >= 4).
    if (nrow(a)) p <- p + ggplot2::geom_point(data = a, ggplot2::aes(.data$x_m, .data$y_m, colour = .data$status,
                                                        size = pmin(log10(.data$ratio), 2)), alpha = 0.9, stroke = 0) +
      ggplot2::scale_colour_manual(values = status_cols, limits = names(status_cols), drop = FALSE, name = "Status") +
      ggplot2::scale_size_continuous(range = c(0.6, 2.6), limits = c(log10(report$settings$ratio_threshold), 2),
                                     breaks = log10(c(4, 10, 30, 100)), labels = c("4x", "10x", "30x", ">=100x"),
                                     name = "Observed /\nreconstructed")
    p <- p +
      ggplot2::coord_sf(crs = crs, xlim = bb[1:2] + c(-pad, pad), ylim = bb[3:4] + c(-pad, pad), expand = FALSE) +
      ggplot2::labs(title = sprintf("%s anomalies by status", e),
                    subtitle = sprintf("%d samples >= %gx their %s reconstruction%s", nrow(a), report$settings$ratio_threshold,
                                       .anomaly_recon_label(report$settings$n_components), if (!is.null(report$sites)) "; triangles: matching sites" else ""),
                    x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(),
                     panel.border = ggplot2::element_rect(fill = NA, colour = "grey30", linewidth = 0.4))
    f <- file.path(dir, map_names[i])
    ggplot2::ggsave(f, p, width = 7, height = 7.5, dpi = 150, bg = "white")
    files <- c(files, f); imgs <- c(imgs, basename(f))
  }
  tbl <- function(df, n = Inf) {
    if (is.null(df) || !nrow(df)) return("<p><em>Not available.</em></p>")
    df <- utils::head(df, n)
    esc <- .anomaly_html_escape
    paste0("<table><thead><tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr></thead><tbody>",
           paste0(apply(df, 1, function(r) paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>")), collapse = ""),
           "</tbody></table>")
  }
  s <- report$settings
  top <- report$anomalies[order(-report$anomalies$ratio), ]
  keep_cols <- intersect(c("element", "record_id", "ratio", "status", "batch", "batch_anomalies", "n_other_batch_neighbours",
                           "other_batch_neighbours_anomalous", "km_to_matching_site", "matching_site", "geology_unit"), names(top))
  geo <- report$geology
  esc <- .anomaly_html_escape
  html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>", esc(title), "</title><style>",
    "body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#222}",
    "table{border-collapse:collapse;font-size:12px;margin:0.5em 0 1.5em}th,td{border:1px solid #ddd;padding:3px 6px;text-align:right}",
    "th{background:#f3f3f3}td:first-child,th:first-child{text-align:left}img{max-width:48%;margin:0.5%}</style></head><body>",
    "<h1>", esc(title), "</h1>",
    sprintf("<p>Generated %s with geoCensor %s. Anomaly: the element's observed value is at least %gx its reconstruction from %s of the %s. The ratio is relative to the sample's own composition (clr scale), not an independent prediction: the element itself contributes to the component scores. Support radius %g km; batches compared within %g km cells%s.</p>",
            format(Sys.time(), "%Y-%m-%d %H:%M"), as.character(utils::packageVersion("geoCensor")), s$ratio_threshold, esc(.anomaly_recon_label(s$n_components)),
            esc(.anomaly_pca_label(s$pca_method)),
            s$neighbour_radius / 1000, s$batch_cell / 1000, if (is.null(s$batch)) " (no batch column given)" else paste0(", batch column '", esc(s$batch), "'")),
    "<h2>Summary by element</h2>", tbl(report$elements),
    "<p><b>Status</b>: <i>supported</i>, another batch within the radius agrees; <i>isolated</i>, other batches nearby do not; <i>unverifiable</i>, no other batch nearby; <i>possible batch artefact</i>, its batch runs high and nothing nearby agrees. Enrichment: share of anomalies within the distance of a matching site divided by the share of all samples.</p>",
    "<h2>Batch effect</h2>", tbl(report$batch_test),
    "<p>Share of within-cell residual variance explained by batch, against the share expected if batch did not matter (batches shuffled within cells). <b>Caution:</b> shuffling keeps each cell's batch mix but not where in the cell each batch sampled, so where batches cover different parts of a cell and the residual varies within it, the share exceeds the expectation without any batch effect. A small p-value means batch <i>or</i> location within the cell, not batch alone. Batch offsets are medians of within-cell contrasts against other known batches; a batch sharing no cell with another known batch is not assessed.</p>",
    "<h2>Maps</h2>", paste0("<img src='", esc(imgs), "'>", collapse = ""),
    "<h2>Geology</h2>", if (is.null(geo)) "<p><em>No geology layer given.</em></p>" else
      paste(vapply(unique(geo$element), function(e) paste0("<h3>", esc(e), "</h3>", tbl(geo[geo$element == e & geo$anomalies > 0, ], 10)), ""), collapse = ""),
    "<h2>Strongest anomalies</h2>", tbl(top[, keep_cols], 40),
    sprintf("<p>All anomalies are in anomalies.csv. Statuses and enrichments are screening aids: they show association with batches, neighbours, sites and mapped units, not cause. Settings: %d permutations, seed %s; %s; %s.</p>",
            s$n_perm, esc(format(s$seed)), if (s$sites) sprintf("%d sites%s", s$n_sites, if (!is.null(s$site_source)) paste0(" from ", esc(s$site_source)) else "") else "no sites",
            if (s$geology) sprintf("geology column %s, units with >= %d samples%s", esc(paste(s$geology_col, collapse = "+")), s$min_unit_samples,
                                   if (!is.null(s$geology_source)) paste0(", from ", esc(s$geology_source)) else "") else "no geology"),
    "</body></html>")
  f <- file.path(dir, "report.html"); writeLines(html, f); files <- c(files, f)
  invisible(file.path(return_dir, basename(files)))
}

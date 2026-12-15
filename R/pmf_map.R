#' Map PMF factors
#'
#' Draws where each [pmf()] factor is strong, as points or as medians in
#' square cells, with the same layout as [pca_coda_map()]: one panel per
#' factor, optional state borders and state codes.
#'
#' @param fit A [pmf()] fit (or a [pmf_constrained()] result's control or
#'   constrained refit, given as a list with `contributions` and `profiles`).
#' @param coords Data frame with `x_m` and `y_m` (projected metres). If it has
#'   `record_id` and the contributions have row names, samples are matched by
#'   them; otherwise rows must be in the same order as the fit.
#' @param value `"contribution"` (default) maps each factor's contribution
#'   relative to its regional median (1 = typical). `"element"` maps the
#'   concentration of `element` that each factor accounts for (mg/kg, or the
#'   data's units): contribution times the factor's profile value.
#' @param element Element for `value = "element"`, e.g. `"Ag"`.
#' @param factors Factors to show, by name (`"F7"`). Default: all factors for
#'   `"contribution"`; for `"element"`, those carrying at least `min_share`
#'   percent of the element.
#' @param min_share See `factors`. Default 5.
#' @param cell_size Cell width in metres; `NULL` draws points. Default 20000.
#' @param min_records Cells with fewer samples are grey. Default 3.
#' @param limits Colour-scale limits. Defaults: 0.1 to 10 for contributions;
#'   for an element, from the lowest panel's 2nd percentile to the highest
#'   panel's 98th percentile, so that every panel shows its pattern.
#' @param n_labels Elements named in each panel title (largest shares).
#'   Default 3.
#' @param borders,state_labels,frame,panel_spacing,crs As in [pca_coda_map()].
#' @param ncol Number of panel columns. Default: up to 4.
#'
#' @return A list with `data` (one row per sample or cell and factor, with
#'   the mapped `value`) and `plot` (a ggplot object).
#'
#' @details Panel titles give each factor's leading elements with the share
#'   (%) of each element it carries, so a reader can see what the factor is
#'   without the profile table. Cell values are unweighted medians of the
#'   samples in the cell. The maps show where a factor is relatively strong;
#'   as the rotation checks of [pmf_constrained()] show, how much of an element
#'   a factor carries can shift between solutions with almost the same fit, so
#'   read element maps as patterns rather than exact amounts.
#' @seealso [pmf()], [pca_coda_map()], [declustered_cell_map()]
#' @examples
#' set.seed(3)
#' F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
#'            ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
#' n <- 400
#' xy <- data.frame(record_id = sprintf("r%03d", 1:n),
#'                  x_m = runif(n, 0, 3e5), y_m = runif(n, 0, 3e5))
#' east <- xy$x_m / 3e5
#' G <- cbind(rlnorm(n, 0, 0.3), rlnorm(n, -3 + 3 * east, 0.5))
#' x <- G %*% F * exp(rnorm(n * 5, 0, 0.05))
#' rownames(x) <- xy$record_id
#' fit <- pmf(x, 0.1 * x, p = 2, n_starts = 2)
#' pmf_map(fit, xy, cell_size = 30000)$plot
#' pmf_map(fit, xy, value = "element", element = "Ag", cell_size = 30000)$plot
#' @export
pmf_map <- function(fit, coords, value = c("contribution", "element"), element = NULL,
                    factors = NULL, min_share = 5, cell_size = 20000, min_records = 3L,
                    limits = NULL, n_labels = 3L, borders = FALSE, state_labels = borders,
                    frame = TRUE, panel_spacing = 0.6, ncol = NULL,
                    crs = paste0("+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 ",
                                 "+lat_2=45.5 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")) {
  value <- match.arg(value)
  if (!is.list(fit) || !is.matrix(fit$contributions) || !is.matrix(fit$profiles) ||
      ncol(fit$contributions) != nrow(fit$profiles))
    stop("fit must be a pmf() result (contributions and profiles)", call. = FALSE)
  G <- fit$contributions; F <- fit$profiles
  if (is.null(rownames(F))) rownames(F) <- paste0("F", seq_len(nrow(F)))
  colnames(G) <- rownames(F)
  el <- colnames(F)
  w <- if (is.null(fit$weights)) rep(1, nrow(G)) else fit$weights
  share <- if (!is.null(fit$percent_of_element) && identical(dim(fit$percent_of_element), dim(F)))
    fit$percent_of_element else .pmf_share(G, F, w)
  for (nm in c("borders", "state_labels", "frame")) {
    v <- get(nm)
    if (!is.logical(v) || length(v) != 1L || is.na(v)) stop(nm, " must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.numeric(panel_spacing) || length(panel_spacing) != 1L || !is.finite(panel_spacing) || panel_spacing < 0)
    stop("panel_spacing must be a non-negative number of centimetres", call. = FALSE)
  if (!is.null(cell_size) && (!is.numeric(cell_size) || length(cell_size) != 1L ||
                              !is.finite(cell_size) || cell_size <= 0))
    stop("cell_size must be NULL or a positive number of metres", call. = FALSE)
  if (value == "element") {
    if (!is.character(element) || length(element) != 1L || !element %in% el)
      stop("element must be one of the fit's elements", call. = FALSE)
  }
  if (is.null(factors)) {
    factors <- if (value == "element") rownames(F)[share[, element] >= min_share] else rownames(F)
    if (!length(factors)) stop("No factor carries at least min_share percent of ", element, call. = FALSE)
  } else if (!is.character(factors) || !all(factors %in% rownames(F))) {
    stop("factors must be factor names from the fit: ", paste(rownames(F), collapse = ", "), call. = FALSE)
  }
  if (!is.data.frame(coords) || !all(c("x_m", "y_m") %in% names(coords)))
    stop("coords needs x_m and y_m columns", call. = FALSE)
  ids <- rownames(G)
  if ("record_id" %in% names(coords) && !is.null(ids)) {
    # Same contract as pca_coda_map(): both key sets must be non-missing,
    # non-empty and unique before matching, or a duplicated fit ID would map
    # two results to one location.
    if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
      stop("the fit's row names (record_id) must be non-missing, non-empty and unique", call. = FALSE)
    cid <- as.character(coords$record_id)
    if (anyNA(cid) || any(!nzchar(trimws(cid))) || anyDuplicated(cid))
      stop("coords record_id must be non-missing, non-empty and unique", call. = FALSE)
    i <- match(ids, cid)
    if (anyNA(i)) stop(sprintf("%d samples have no matching record_id in coords", sum(is.na(i))), call. = FALSE)
    coords <- coords[i, , drop = FALSE]
  } else if (nrow(coords) != nrow(G)) {
    stop(sprintf("coords has %d rows but the fit has %d samples", nrow(coords), nrow(G)), call. = FALSE)
  }
  if (!is.numeric(coords$x_m) || !is.numeric(coords$y_m) || any(!is.finite(c(coords$x_m, coords$y_m))))
    stop("coordinates must be finite", call. = FALSE)

  title_of <- function(k) {
    v <- sort(share[k, ], decreasing = TRUE)[seq_len(min(n_labels, length(el)))]
    lead <- paste(sprintf("%s %.0f%%", names(v), v), collapse = ", ")
    if (value == "element") sprintf("%s: %.0f%% of %s (%s)", k, share[k, element], element, lead) else
      sprintf("%s: %s", k, lead)
  }
  panels <- vapply(factors, title_of, character(1))
  rows <- lapply(factors, function(k) {
    v <- if (value == "element") G[, k] * F[k, element] else G[, k] / stats::median(G[, k])
    data.frame(factor = k, panel = panels[[k]], x_m = coords$x_m, y_m = coords$y_m, value = v)
  })
  pts <- do.call(rbind, rows)
  pts$panel <- factor(pts$panel, levels = unname(panels))
  if (is.null(cell_size)) {
    data <- pts; shown <- pts[order(pts$value), ]
  } else {
    cx <- floor(pts$x_m / cell_size); cy <- floor(pts$y_m / cell_size)
    key <- interaction(pts$factor, cx, cy, drop = TRUE, lex.order = TRUE)
    data <- data.frame(
      factor = as.character(tapply(pts$factor, key, `[`, 1L)),
      xmin = tapply(cx, key, `[`, 1L) * cell_size, ymin = tapply(cy, key, `[`, 1L) * cell_size,
      n_records = as.integer(tapply(pts$value, key, length)),
      value = as.numeric(tapply(pts$value, key, stats::median)), row.names = NULL)
    data$panel <- factor(panels[data$factor], levels = unname(panels))
    data$xmax <- data$xmin + cell_size; data$ymax <- data$ymin + cell_size
    shown <- data; shown$value[shown$n_records < min_records] <- NA_real_
  }
  ok <- is.finite(shown$value) & shown$value > 0
  if (is.null(limits)) limits <- if (value == "contribution") c(0.1, 10) else if (any(ok)) {
    # span every panel's own 2nd-98th percentile, so no panel saturates
    q <- do.call(rbind, lapply(split(shown$value[ok], shown$factor[ok]), stats::quantile,
                               probs = c(0.02, 0.98), names = FALSE))
    c(min(q[, 1]), max(q[, 2]))
  } else c(1e-3, 1)
  shown$value[!is.na(shown$value) & shown$value <= 0] <- NA_real_
  legend <- if (value == "contribution") "Contribution\n(1 = regional\nmedian)" else
    sprintf("%s from factor%s", element, if (is.null(cell_size)) "" else "\n(cell median)")
  aes_name <- if (is.null(cell_size)) "colour" else "fill"
  p <- ggplot2::ggplot(shown)
  p <- if (is.null(cell_size))
    p + ggplot2::geom_point(ggplot2::aes(.data$x_m, .data$y_m, colour = .data$value), size = 0.4, stroke = 0) else
    p + ggplot2::geom_rect(ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
                                        ymax = .data$ymax, fill = .data$value), colour = NA)
  p <- p + ggplot2::scale_colour_viridis_c(option = "magma", direction = -1, trans = "log10",
                                           limits = limits, oob = .squish, na.value = "grey80",
                                           name = legend, aesthetics = aes_name) +
    ggplot2::facet_wrap(~ panel, ncol = if (is.null(ncol)) min(4L, length(factors)) else ncol,
                        labeller = ggplot2::label_wrap_gen(34)) +
    ggplot2::labs(x = "Easting (m)", y = "Northing (m)",
                  title = if (value == "contribution") "PMF factor contributions" else
                    sprintf("Where each PMF factor puts its %s", element),
                  caption = paste0(sprintf("%d factors, %d samples.", nrow(F), nrow(G)),
                                   if (!is.null(cell_size)) sprintf(" %s km cell medians; grey: fewer than %d samples.",
                                                                     format(cell_size / 1000), min_records))) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.spacing = grid::unit(panel_spacing, "cm"),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.border = if (frame) ggplot2::element_rect(fill = NA, colour = "grey30", linewidth = 0.4) else
                     ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", size = 8.5),
                   plot.caption = ggplot2::element_text(hjust = 0))
  bb <- if (is.null(cell_size)) c(range(pts$x_m), range(pts$y_m)) else
    c(min(data$xmin), max(data$xmax), min(data$ymin), max(data$ymax))
  if (borders || state_labels) {
    if (!requireNamespace("sf", quietly = TRUE) || !requireNamespace("maps", quietly = TRUE))
      stop("State borders or labels need the sf and maps packages", call. = FALSE)
    states <- sf::st_transform(sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)), crs)
    pad <- 0.02 * max(bb[2] - bb[1], bb[4] - bb[3])
    xlim <- c(bb[1] - pad, bb[2] + pad); ylim <- c(bb[3] - pad, bb[4] + pad)
    if (borders) p <- p + ggplot2::geom_sf(data = states, fill = NA, colour = "grey35",
                                           linewidth = 0.25, inherit.aes = FALSE)
    if (state_labels) {
      labels <- .pca_coda_state_labels(states, xlim, ylim)
      if (nrow(labels))
        p <- p + ggplot2::geom_sf_label(data = labels, ggplot2::aes(label = .data$state_code),
          inherit.aes = FALSE, show.legend = FALSE, size = 2.3, fontface = "bold", colour = "grey20",
          fill = "white", alpha = 0.6, label.padding = grid::unit(0.05, "lines"))
    }
    p <- p + ggplot2::coord_sf(crs = crs, xlim = xlim, ylim = ylim, expand = FALSE) +
      ggplot2::labs(x = NULL, y = NULL)
  } else {
    p <- p + ggplot2::coord_equal()
  }
  list(data = data, plot = p)
}

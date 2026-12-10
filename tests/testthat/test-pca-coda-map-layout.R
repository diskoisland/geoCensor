make_map_layout_fixture <- function() {
  set.seed(531)
  xy <- expand.grid(x_m = seq(-2e6, -0.8e6, length.out = 8),
                    y_m = seq(1.5e6, 2.4e6, length.out = 6))
  x <- matrix(exp(rnorm(nrow(xy) * 5)), ncol = 5,
              dimnames = list(NULL, c("Ag", "Cd", "Fe", "Ti", "K")))
  list(fit = pca_coda(x, method = "classical"), xy = xy)
}

map_layout_layers <- function(plot, geom_class) {
  Filter(function(layer) inherits(layer$geom, geom_class), plot$layers)
}

map_layout_grob <- function(plot) {
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  device <- grDevices::dev.cur()
  on.exit({
    if (device %in% grDevices::dev.list()) grDevices::dev.off(device)
    unlink(path)
  }, add = TRUE)
  ggplot2::ggplotGrob(plot)
}

test_that("map frames can be switched without changing the mapped result", {
  s <- make_map_layout_fixture()
  framed <- pca_coda_map(s$fit, s$xy, cell_size = 200000)
  unframed <- pca_coda_map(s$fit, s$xy, cell_size = 200000, frame = FALSE)

  expect_s3_class(framed$plot$theme$panel.border, "element_rect")
  expect_true(is.na(framed$plot$theme$panel.border$fill))
  expect_s3_class(unframed$plot$theme$panel.border, "element_blank")
  expect_identical(framed$data, unframed$data)
  expect_identical(framed$plot$data, unframed$plot$data)
  expect_equal(framed$plot$scales$get_scales("fill")$get_limits(),
               unframed$plot$scales$get_scales("fill")$get_limits())
  expect_silent(map_layout_grob(framed$plot))
  expect_silent(map_layout_grob(unframed$plot))
})

test_that("panel spacing accepts centimetres including zero for multi-panel maps", {
  s <- make_map_layout_fixture()
  fits <- list(soil = s$fit, sediment = s$fit)
  coords <- list(s$xy, s$xy)
  maps <- lapply(c(2, 0, 3.5), function(width) {
    pca_coda_map(fits, coords, panel_spacing = width)
  })
  default <- pca_coda_map(fits, coords)
  expect_equal(as.numeric(default$plot$theme$panel.spacing.x), 2)
  expect_identical(grid::unitType(default$plot$theme$panel.spacing.x), "cm")

  for (i in seq_along(maps)) {
    spacing <- maps[[i]]$plot$theme$panel.spacing.x
    expect_equal(as.numeric(spacing), c(2, 0, 3.5)[i])
    expect_identical(grid::unitType(spacing), "cm")
    expect_identical(maps[[i]]$data, default$data)
    expect_identical(maps[[i]]$plot$data, default$plot$data)
    expect_silent(grob <- map_layout_grob(maps[[i]]$plot))
    panel_names <- grob$layout$name[grepl("^panel-", grob$layout$name)]
    expect_length(panel_names, 2)
  }
})

test_that("map layout settings reject invalid scalar values with clear messages", {
  s <- make_map_layout_fixture()
  for (spacing in list(-1, NA_real_, NaN, Inf, -Inf, "2", NULL,
                       numeric(), c(1, 2), TRUE)) {
    expect_error(pca_coda_map(s$fit, s$xy, panel_spacing = spacing),
                 "panel_spacing must be a non-negative number of centimetres")
  }
  for (setting in c("borders", "frame", "state_labels")) {
    for (bad in list(NA, c(TRUE, FALSE), 1, "TRUE", NULL, logical())) {
      args <- list(fit = s$fit, coords = s$xy)
      args[setting] <- list(bad)
      expect_error(do.call(pca_coda_map, args),
                   paste(setting, "must be TRUE or FALSE"))
    }
  }
})

test_that("state codes can be shown independently of borders and follow their default", {
  skip_if_not_installed("sf")
  skip_if_not_installed("maps")
  s <- make_map_layout_fixture()
  plain <- pca_coda_map(s$fit, s$xy)
  both <- pca_coda_map(s$fit, s$xy, borders = TRUE)
  borders_only <- pca_coda_map(s$fit, s$xy, borders = TRUE, state_labels = FALSE)
  labels_only <- pca_coda_map(s$fit, s$xy, borders = FALSE, state_labels = TRUE)

  expect_length(map_layout_layers(plain$plot, "GeomSf"), 0)
  expect_length(map_layout_layers(plain$plot, "GeomLabel"), 0)
  expect_length(map_layout_layers(both$plot, "GeomSf"), 1)
  expect_length(map_layout_layers(both$plot, "GeomLabel"), 1)
  expect_length(map_layout_layers(borders_only$plot, "GeomSf"), 1)
  expect_length(map_layout_layers(borders_only$plot, "GeomLabel"), 0)
  expect_length(map_layout_layers(labels_only$plot, "GeomSf"), 0)
  expect_length(map_layout_layers(labels_only$plot, "GeomLabel"), 1)

  label_data <- map_layout_layers(both$plot, "GeomLabel")[[1]]$data
  expect_gt(nrow(label_data), 0)
  expect_true(all(label_data$state_code %in% c(datasets::state.abb, "DC")))
  expect_false(anyDuplicated(label_data$state_code) > 0)
  expect_identical(label_data,
                   map_layout_layers(labels_only$plot, "GeomLabel")[[1]]$data)
  expect_identical(both$data, plain$data)
  expect_identical(labels_only$data, plain$data)
  expect_identical(borders_only$data, plain$data)
  expect_identical(both$plot$coordinates$limits,
                   labels_only$plot$coordinates$limits)
  expect_identical(both$plot$coordinates$limits,
                   borders_only$plot$coordinates$limits)

  # Codes must remain inside the common frame, not be clipped at its edges.
  anchors <- sf::st_coordinates(label_data)
  xlim <- both$plot$coordinates$limits$x
  ylim <- both$plot$coordinates$limits$y
  expect_true(all(anchors[, "X"] > min(xlim) & anchors[, "X"] < max(xlim)))
  expect_true(all(anchors[, "Y"] > min(ylim) & anchors[, "Y"] < max(ylim)))
  expect_silent(map_layout_grob(both$plot))
  expect_silent(map_layout_grob(borders_only$plot))
  expect_silent(map_layout_grob(labels_only$plot))
})

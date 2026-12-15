# These writer-only fixtures contain no fitted model or real observations.
security_anomaly_report <- function(element = "Ag", text = "plain") {
  n <- length(element)
  anomalies <- data.frame(element = element, record_id = rep(text, n), x_m = 100,
                          y_m = 100, ratio = 5, status = "supported", batch = rep(text, n),
                          matching_site = rep(text, n), geology_unit = rep(text, n),
                          stringsAsFactors = FALSE)
  elements <- data.frame(element = element, anomalies = 1L, stringsAsFactors = FALSE)
  elements[[text]] <- rep(text, n)
  structure(list(anomalies = anomalies, elements = elements,
    batch_test = data.frame(label = text),
    geology = data.frame(element = element, unit = rep(text, n), anomalies = 1L),
    residuals = data.frame(element = rep(element, each = 2L), x_m = rep(c(0, 1000), n),
                           y_m = rep(c(0, 1000), n)),
    sites = data.frame(x_m = 100, y_m = 100, commodity = "Silver"),
    settings = list(element = element, crs = 5070, n_components = 1L,
      ratio_threshold = 4, pca_method = text, neighbour_radius = 5000,
      batch_cell = 20000, batch = text, n_perm = 9L, seed = text,
      sites = TRUE, n_sites = 1L, site_source = text,
      site_patterns = stats::setNames(rep("Silver", n), element),
      geology = TRUE, geology_col = text, min_unit_samples = 1L,
      geology_source = text)), class = "geocensor_anomaly_report")
}

test_that("the anomaly HTML writer treats all supplied text as text", {
  skip_if_not_installed("sf"); skip_if_not_installed("ggplot2")
  attack <- "'\"&<script>alert(1)</script><img src=x onerror=alert(2)>"
  escaped <- "&#39;&quot;&amp;&lt;script&gt;alert(1)&lt;/script&gt;&lt;img src=x onerror=alert(2)&gt;"
  report <- security_anomaly_report("Ag", attack)
  report$geology$element <- attack
  original <- report
  parent <- tempfile("anomaly-html-"); dir.create(parent)
  previous_dir <- getwd(); setwd(parent)
  on.exit({ setwd(previous_dir); unlink(parent, recursive = TRUE) }, add = TRUE)
  out <- "relative-report"
  files <- write_anomaly_report(report, out, title = attack, borders = FALSE)
  expect_identical(files, file.path(out, basename(files)))
  html <- paste(readLines(file.path(out, "report.html"), warn = FALSE), collapse = "")
  expect_false(grepl(attack, html, fixed = TRUE))
  expect_false(grepl("<script>", html, fixed = TRUE))
  expect_false(grepl("<img src=x", html, fixed = TRUE))
  for (tag in c("title", "h1", "h3", "th", "td"))
    expect_match(html, paste0("<", tag, ">", escaped), fixed = TRUE)
  expect_match(html, paste0("batch column '", escaped, "'"), fixed = TRUE)
  expect_match(html, paste0(escaped, " compositional PCA"), fixed = TRUE)
  expect_match(html, paste0("seed ", escaped), fixed = TRUE)
  expect_match(html, paste0("sites from ", escaped), fixed = TRUE)
  expect_match(html, paste0("geology column ", escaped), fixed = TRUE)
  expect_match(html, paste0(", from ", escaped), fixed = TRUE)
  expect_identical(report, original)
  csv <- utils::read.csv(file.path(out, "anomalies.csv"), check.names = FALSE)
  expect_identical(csv$record_id, attack)
  expect_true(all(file.exists(files)))
})

test_that("map names are flat, unique and contained despite hostile labels", {
  skip_if_not_installed("sf"); skip_if_not_installed("ggplot2")
  labels <- c("Ag", "../'\"&<>/\\Ag", "x/y", "x\\y", "x_y", "ag", "tag' onerror='alert(1)", "I", "i")
  report <- security_anomaly_report(labels)
  out <- tempfile("anomaly-map-"); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  files <- write_anomaly_report(report, out, borders = FALSE)
  maps <- files[grepl("\\.png$", files)]
  expect_length(maps, length(labels))
  expect_length(unique(chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", basename(maps))), length(labels))
  expect_true(all(grepl("^map_[A-Za-z0-9._-]+\\.png$", basename(maps))))
  expect_true(all(dirname(normalizePath(files, winslash = "/")) == normalizePath(out, winslash = "/")))
  expect_identical(basename(maps)[1], "map_Ag.png")
  expect_setequal(list.files(out, recursive = TRUE), basename(files))
  html <- paste(readLines(file.path(out, "report.html"), warn = FALSE), collapse = "")
  refs <- regmatches(html, gregexpr("<img src='[^']+'>", html))[[1]]
  expect_setequal(refs, paste0("<img src='", basename(maps), "'>"))
})

test_that("existing output symlinks cannot redirect report writes", {
  # Sys.readlink() returns "" on Windows, so this guard cannot detect links there.
  skip_on_os("windows")
  report <- security_anomaly_report()
  for (name in c("map_Ag.png", "anomalies.csv", "report.html")) {
    parent <- tempfile("anomaly-symlink-"); dir.create(parent)
    out <- file.path(parent, "report"); dir.create(out)
    sentinel <- file.path(parent, "outside"); writeLines("unchanged", sentinel)
    linked <- suppressWarnings(file.symlink(sentinel, file.path(out, name)))
    if (!linked) { unlink(parent, recursive = TRUE); skip("symbolic links unavailable") }
    expect_error(write_anomaly_report(report, out, borders = FALSE), "symbolic link")
    expect_identical(readLines(sentinel), "unchanged")
    expect_setequal(list.files(out), name)
    unlink(parent, recursive = TRUE)
  }
  parent <- tempfile("anomaly-dangling-"); dir.create(parent)
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  out <- file.path(parent, "report"); dir.create(out)
  absent <- file.path(parent, "not-created")
  expect_true(suppressWarnings(file.symlink(absent, file.path(out, "map_Ag.png"))))
  expect_error(write_anomaly_report(report, out, borders = FALSE), "symbolic link")
  expect_false(file.exists(absent))
})

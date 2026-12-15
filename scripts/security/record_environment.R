# Metadata only: run with Rscript --vanilla; never source project profiles.
# Usage: Rscript --vanilla scripts/security/record_environment.R OUTPUT_DIR [--description DESCRIPTION]
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(1L, 3L)) || (length(args) == 3L && args[[2L]] != "--description"))
  stop("Expected OUTPUT_DIR [--description DESCRIPTION]", call. = FALSE)
output <- args[[1L]]
description <- if (length(args) == 3L) args[[3L]] else "DESCRIPTION"
# Never let a failed rerun leave an earlier upload approval active.
output <- sub("/+$", "", chartr("\\", "/", output))
if (!nzchar(output) || grepl("^[A-Za-z]:$", output)) stop("A dedicated evidence directory is required", call. = FALSE)
link <- Sys.readlink(output)
if (!is.na(link) && nzchar(link)) stop("Refusing symlink evidence directory", call. = FALSE)
marker <- file.path(output, "SECURITY_METADATA_STATUS.json")
marker_link <- Sys.readlink(marker)
if (file.exists(marker) || (!is.na(marker_link) && nzchar(marker_link))) {
  unlink(marker)
  marker_link <- Sys.readlink(marker)
  if (file.exists(marker) || (!is.na(marker_link) && nzchar(marker_link)))
    stop("Cannot invalidate earlier evidence approval", call. = FALSE)
}
if (!file.exists(description)) stop("Root DESCRIPTION is required", call. = FALSE)

safe_text <- function(x) {
  x <- as.character(x)
  bad <- grepl("[a-zA-Z][a-zA-Z+.-]*://[^/[:space:]]*@", x) |
    grepl("(github_pat_|gh[pousr]_)[A-Za-z0-9_]{16,}", x) |
    grepl("(sk-(proj-|svcacct-)?|glpat-|pypi-|npm_|xox[baprs]-)[A-Za-z0-9_-]{20,}", x) |
    grepl("(AKIA|ASIA)[A-Z0-9]{16}", x) |
    grepl("-----BEGIN .*PRIVATE KEY-----", x) |
    grepl("(?i)(bearer|basic)[[:space:]]+[A-Za-z0-9+/=_-]{12,}", x, perl = TRUE) |
    grepl("(?i)(token|password|secret|signature|credential|api[_-]?key)[=:][^[:space:]&]+", x, perl = TRUE)
  if (any(bad, na.rm = TRUE)) stop("Credential-like metadata rejected (values withheld)", call. = FALSE)
  x
}
read_metadata <- function(path) {
  tryCatch(read.dcf(path, all = TRUE)[1L, , drop = FALSE],
           error = function(e) stop("Cannot read package metadata (details withheld)", call. = FALSE))
}
field <- function(d, key) if (key %in% names(d)) as.character(d[[key]][1L]) else ""
deps <- function(value) {
  if (!nzchar(value)) return(character())
  names <- trimws(sub("[[:space:]]*\\(.*$", "", strsplit(value, ",", fixed = TRUE)[[1L]]))
  names <- names[nzchar(names) & names != "R"]
  if (any(!grepl("^[A-Za-z][A-Za-z0-9.]*$", names))) stop("Invalid dependency name", call. = FALSE)
  unique(names)
}
root <- read_metadata(description)
root_name <- field(root, "Package")
if (!grepl("^[A-Za-z][A-Za-z0-9.]*$", root_name)) stop("Invalid root package name", call. = FALSE)

# R_LIB_FOR_PAK is used only as a metadata search location. Its value is not emitted.
libraries <- unique(c(.libPaths(), Sys.getenv("R_LIB_FOR_PAK", unset = "")))
libraries <- libraries[nzchar(libraries) & dir.exists(libraries)]
index <- list()
for (i in seq_along(libraries)) {
  paths <- file.path(list.dirs(libraries[[i]], recursive = FALSE, full.names = TRUE), "DESCRIPTION")
  for (path in paths[file.exists(paths)]) {
    d <- read_metadata(path)
    name <- field(d, "Package")
    if (!grepl("^[A-Za-z][A-Za-z0-9.]*$", name)) stop("Invalid installed package name", call. = FALSE)
    if (is.null(index[[name]])) {
      role <- if (basename(dirname(dirname(path))) == "floor-library") "floor-library" else paste0("library-", i)
      index[[name]] <- list(d = d, role = role)
    }
  }
}
root_kinds <- c("Imports", "Depends", "LinkingTo", "Suggests")
roots <- unique(unlist(lapply(root_kinds, function(k) deps(field(root, k))), use.names = FALSE))
# Include observed check/resolver tooling, but do not manufacture missing tool versions.
tool_names <- c("pak", "rcmdcheck", "pkgload", "digest", "jsonlite", "remotes")
tools_present <- intersect(tool_names, names(index))
queue <- unique(c(roots, tools_present))
seen <- character()
rows <- list()
missing <- list()
edges <- list()
for (kind in root_kinds) for (name in deps(field(root, kind)))
  edges[[length(edges) + 1L]] <- data.frame(from = root_name, to = name, kind = kind)
while (length(queue)) {
  name <- queue[[1L]]
  queue <- queue[-1L]
  if (name %in% seen) next
  seen <- c(seen, name)
  entry <- index[[name]]
  if (is.null(entry)) {
    missing[[length(missing) + 1L]] <- data.frame(package = name, status = "metadata_not_found")
    next
  }
  d <- entry$d
  repository <- field(d, "Repository")
  # Repository labels are metadata assertions, not proof of source authentication.
  repository <- if (repository == "CRAN") "CRAN" else if (grepl("Bioconductor", repository, fixed = TRUE)) "Bioconductor" else "unknown"
  rows[[length(rows) + 1L]] <- data.frame(
    package = name, version = field(d, "Version"), priority = field(d, "Priority"),
    repository = repository, library_role = entry$role,
    built = field(d, "Built"), needs_compilation = field(d, "NeedsCompilation"),
    system_requirements = field(d, "SystemRequirements"),
    root_dependency = name %in% roots, observed_tool = name %in% tools_present,
    stringsAsFactors = FALSE)
  # Optional dependencies of every transitive package are not the requested closure.
  for (kind in c("Imports", "Depends", "LinkingTo")) for (child in deps(field(d, kind))) {
    edges[[length(edges) + 1L]] <- data.frame(from = name, to = child, kind = kind)
    if (!(child %in% seen)) queue <- c(queue, child)
  }
}
# pak may be isolated or absent; make that gap explicit even when it is not a root.
if (!("pak" %in% seen)) missing[[length(missing) + 1L]] <- data.frame(package = "pak", status = "tool_metadata_not_found")
bind <- function(items, columns) if (length(items)) do.call(rbind, items) else as.data.frame(setNames(rep(list(character()), length(columns)), columns))
packages <- bind(rows, c("package", "version", "priority", "repository", "library_role", "built", "needs_compilation", "system_requirements", "root_dependency", "observed_tool"))
missing <- unique(bind(missing, c("package", "status")))
edges <- unique(bind(edges, c("from", "to", "kind")))
runtime <- list(
  record_format = "geoCensor-observed-environment-v1",
  captured_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  r_version = as.character(getRversion()), r_version_string = R.version.string,
  r_platform = R.version$platform, r_arch = R.version$arch,
  r_svn_revision = R.version[["svn rev"]], r_home = R.home(),
  root_package = root_name, root_version = field(root, "Version"),
  closure = "root Imports/Depends/LinkingTo/Suggests plus observed tools; transitive strong dependencies",
  additional_package_code_loaded_by_recorder = "false",
  native_inventory = "partial_base_R_metadata_only; sf/arrow and OS closure not inspected")
for (key in c("sysname", "release", "version", "machine")) runtime[[paste0("os_", key)]] <- unname(Sys.info()[[key]])
for (key in names(extSoftVersion())) runtime[[paste0("native_", key)]] <- unname(extSoftVersion()[[key]])
for (key in names(capabilities())) runtime[[paste0("capability_", key)]] <- as.character(capabilities()[[key]])
allowed_env <- c("GITHUB_REPOSITORY", "GITHUB_SHA", "GITHUB_RUN_ID", "GITHUB_RUN_ATTEMPT", "GITHUB_WORKFLOW", "GITHUB_REF", "RUNNER_OS", "RUNNER_ARCH", "ImageOS", "ImageVersion", "GEOCENSOR_VALIDATION_PROFILE", "GEOCENSOR_VALIDATION_LABEL")
for (key in allowed_env) {
  value <- Sys.getenv(key, unset = "")
  if (nzchar(value)) runtime[[paste0("runner_", key)]] <- value
}
runtime <- data.frame(key = names(runtime), value = vapply(runtime, function(v) paste(v, collapse = "; "), character(1L)), stringsAsFactors = FALSE)
all_tables <- list(packages = packages, missing_dependencies = missing, dependency_edges = edges, runtime = runtime)
for (table in all_tables) for (column in table) safe_text(column)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output)) stop("Cannot create evidence directory", call. = FALSE)
for (name in names(all_tables)) {
  target <- file.path(output, paste0(name, ".csv"))
  link <- Sys.readlink(target)
  if (!is.na(link) && nzchar(link)) stop("Refusing symlink evidence target", call. = FALSE)
  write.csv(all_tables[[name]], target, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
cat("Recorded metadata for", nrow(packages), "packages; missing metadata:", nrow(missing), "\n")

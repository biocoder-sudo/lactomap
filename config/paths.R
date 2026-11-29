## paths.R — centralized path management
## Source this from every script. Reads config/params.yaml; exposes PATHS list.

suppressPackageStartupMessages({
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required. Install via install.packages('yaml').")
  }
})

.project_root <- function() {
  for (d in c(getwd(), normalizePath(".."), normalizePath("../.."))) {
    if (file.exists(file.path(d, "config", "params.yaml"))) return(d)
  }
  stop("Could not locate project root (config/params.yaml not found).")
}

PROJECT_ROOT <- .project_root()
PARAMS       <- yaml::read_yaml(file.path(PROJECT_ROOT, "config", "params.yaml"))

PATHS <- lapply(PARAMS$paths, function(p) file.path(PROJECT_ROOT, p))

ensure_dir <- function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  invisible(p)
}
invisible(lapply(PATHS, ensure_dir))

## artifacts.R — R twin of workflow/scripts/registry.py.
##
## Single source of truth for every pipeline filename is config/paths.yaml.
## This mirrors registry.py's resolution logic exactly (see that file's
## docstring) so Snakemake (via workflow/rules/common.smk -> registry.py),
## Python scripts, and R scripts (via this file) all resolve the same way.
##
## Not meant to be sourced directly by analysis scripts — sourced by
## scripts/utils/snakemake_bootstrap.R, which exposes it through boot$art()/
## boot$IN()/boot$OUT().

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

.lacto_ext_by_format <- list(
  rds  = ".rds",
  tsv  = ".tsv",
  csv  = ".csv",
  xlsx = ".xlsx",
  pdf  = ".pdf",
  png  = ".png",
  json = ".json",
  gmt  = ".gmt",
  maf  = c(".maf", ".maf.gz"),
  html = ".html",
  md   = ".md"
)

.lacto_active_keys <- c("dataset", "cohort", "species", "genome", "version")

## --- registry shaping: flatten grouped artifacts into id -> spec ------------
.lacto_flatten <- function(registry) {
  groups <- registry$groups
  if (is.null(groups)) return(registry$artifacts %||% list())
  flat <- list()
  for (gname in names(groups)) {
    arts <- groups[[gname]]
    if (is.null(arts)) next
    for (aid in names(arts)) {
      if (!is.null(flat[[aid]])) {
        stop(sprintf(
          "duplicate artifact id '%s' in groups '%s' and '%s' — ids must be unique.",
          aid, flat[[aid]]$group, gname
        ))
      }
      spec        <- arts[[aid]]
      spec$group  <- gname
      flat[[aid]] <- spec
    }
  }
  flat
}

## --- pure resolution core (no I/O) ------------------------------------------
.lacto_substitute <- function(template, context, key) {
  result  <- template
  matches <- regmatches(template, gregexpr("\\{[A-Za-z_][A-Za-z0-9_]*\\}", template))[[1]]
  for (ph in unique(matches)) {
    name <- substr(ph, 2, nchar(ph) - 1)
    val  <- context[[name]]
    if (is.null(val) || (is.character(val) && !nzchar(val))) {
      stop(sprintf(
        "artifact '%s': no value for placeholder '%s' in template '%s'. Set it in config/project.yaml or pass it as an override.",
        key, ph, template
      ))
    }
    result <- gsub(ph, as.character(val), result, fixed = TRUE)
  }
  result
}

.lacto_registry_resolve <- function(registry, context, key, ...) {
  overrides <- list(...)
  artifacts <- registry$artifacts
  if (is.null(artifacts[[key]])) {
    stop(sprintf(
      "unknown artifact '%s'. It must be declared in config/paths.yaml.", key
    ))
  }
  spec     <- artifacts[[key]]
  roots    <- registry$roots %||% list()
  root_key <- spec$root
  if (is.null(roots[[root_key]])) {
    stop(sprintf("artifact '%s': unknown root '%s'", key, root_key))
  }

  ctx <- context
  if (!is.null(spec$version)) ctx$version <- spec$version
  for (nm in names(overrides)) {
    if (!is.null(overrides[[nm]])) ctx[[nm]] <- overrides[[nm]]
  }

  root <- .lacto_substitute(roots[[root_key]], ctx, key)
  name <- .lacto_substitute(spec$name, ctx, key)
  file.path(root, name)
}

.lacto_registry_meta <- function(registry, key) {
  artifacts <- registry$artifacts
  if (is.null(artifacts[[key]])) stop(sprintf("unknown artifact '%s'", key))
  artifacts[[key]]
}

.lacto_validate_path <- function(spec, path, must_exist = TRUE) {
  problems <- character(0)
  fmt  <- spec$format
  exts <- .lacto_ext_by_format[[fmt %||% ""]]
  if (!is.null(exts) && !any(endsWith(path, exts))) {
    problems <- c(problems, sprintf(
      "extension mismatch: format '%s' expects %s, got '%s'",
      fmt, paste(exts, collapse = ","), path
    ))
  }
  if (must_exist && !file.exists(path)) {
    problems <- c(problems, sprintf("missing file: %s", path))
  }
  problems
}

.lacto_default_context <- function(project) {
  active <- project$active %||% list()
  ctx    <- list(project = (project$project %||% list())$name)
  for (k in .lacto_active_keys) {
    if (!is.null(active[[k]])) ctx[[k]] <- active[[k]]
  }
  reg <- project$registry %||% list()
  for (k in names(reg)) ctx[[k]] <- reg[[k]]
  ctx[!vapply(ctx, is.null, logical(1))]
}

## --- YAML I/O ----------------------------------------------------------------
.lacto_load_config <- function(config_dir = "config") {
  registry <- yaml::read_yaml(file.path(config_dir, "paths.yaml"))
  project  <- yaml::read_yaml(file.path(config_dir, "project.yaml"))
  registry$artifacts <- .lacto_flatten(registry)
  list(
    registry = registry,
    context  = .lacto_default_context(project),
    project  = project
  )
}

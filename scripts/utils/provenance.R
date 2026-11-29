## provenance.R — R twin of workflow/scripts/provenance.py.
##
## For every generated artifact X.tsv the pipeline writes X.metadata.json
## describing how it was produced: generating rule, pipeline/config versions,
## git commit, timestamp, seed, software versions, config hash and the
## artifact's own checksum. Wired into snakemake_bootstrap.R's boot$finalize()
## so it runs automatically when a script finishes writing its outputs.

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

.lacto_sidecar_path <- function(path) {
  sub("\\.[^.]+$", ".metadata.json", path)
}

.lacto_sha256 <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(digest::digest(file = path, algo = "sha256"), error = function(e) NULL)
}

.lacto_git_commit <- function(root = ".") {
  out <- tryCatch(
    suppressWarnings(system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"),
                              stdout = TRUE, stderr = FALSE)),
    error = function(e) NULL
  )
  if (is.null(out) || length(out) == 0 || !nzchar(out[1])) return(NULL)
  trimws(out[1])
}

.lacto_config_hash <- function(config_dir = "config") {
  files <- file.path(config_dir, c("project.yaml", "paths.yaml", "params.yaml"))
  files <- files[file.exists(files)]
  if (length(files) == 0) return(NULL)
  bytes <- unlist(lapply(files, function(f) readBin(f, "raw", file.info(f)$size)))
  digest::digest(bytes, algo = "sha256", serialize = FALSE)
}

.lacto_software_versions <- function() {
  versions <- list(R = as.character(getRversion()))
  for (pkg in c("DESeq2", "SummarizedExperiment", "org.Hs.eg.db", "yaml", "jsonlite", "digest")) {
    v <- tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NULL)
    if (!is.null(v)) versions[[pkg]] <- v
  }
  versions
}

.lacto_provenance_build_record <- function(artifact_id, path, spec, project, context,
                                            rule = NULL, seed = NULL, root = ".",
                                            config_dir = "config") {
  proj <- project$project %||% list()
  list(
    artifact_id      = artifact_id,
    path             = path,
    format           = spec$format,
    producer_rule    = rule %||% spec$producer,
    description      = spec$description,
    upstream         = spec$upstream %||% list(),
    pipeline_version = proj$version,
    project          = context$project,
    dataset          = context$dataset,
    cohort           = context$cohort,
    genome           = context$genome,
    artifact_version = context$version,
    seed             = seed,
    timestamp_utc    = strftime(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    git_commit       = .lacto_git_commit(root),
    config_sha256    = .lacto_config_hash(config_dir),
    checksum_sha256  = .lacto_sha256(path),
    software         = .lacto_software_versions()
  )
}

.lacto_write_sidecar <- function(path, record) {
  out <- .lacto_sidecar_path(path)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(record, out, auto_unbox = TRUE, pretty = TRUE, null = "null")
  out
}

## Build + write the sidecar for `path`. No-op (returns NULL) if the artifact
## was never actually written — provenance must never fail a run.
.lacto_provenance_stamp <- function(path, artifact_id, spec, project, context, ...) {
  if (!file.exists(path)) return(invisible(NULL))
  record <- .lacto_provenance_build_record(
    artifact_id = artifact_id, path = path, spec = spec,
    project = project, context = context, ...
  )
  .lacto_write_sidecar(path, record)
}

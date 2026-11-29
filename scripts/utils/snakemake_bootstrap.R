## snakemake_bootstrap.R — R twin of workflow/scripts/bootstrap.py.
##
## Launch-agnostic entry point for R analysis scripts: the same API works
## whether the script runs under Snakemake or standalone in debug mode, so
## analysis code never contains a path or a parameter literal.
##
## Header every analysis script uses (paths/params never drift):
##
##   .root <- local({
##     d <- getwd()
##     while (!file.exists(file.path(d, "config", "paths.yaml")) && d != dirname(d))
##       d <- dirname(d)
##     d
##   })
##   source(file.path(.root, "scripts", "utils", "snakemake_bootstrap.R"))
##   boot <- boot_init(if (exists("snakemake", inherits = FALSE)) snakemake else NULL)
##
##   boot$IN("vst_matrix")                      # input path (light-validated)
##   boot$OUT("risk_scores")                    # output path (parent dir ensured)
##   boot$art("geo_expr", geo_acc = "GSE44001") # any artifact + placeholder
##   boot$PAR("survival", "lasso", "nfolds", default = 10)
##   boot$CFG; boot$THREADS; boot$SEED; boot$set_seed()
##   ... at the end of the script:
##   boot$finalize()   # stamps provenance sidecars for everything from OUT(),
##                      # and closes the log redirection if one was opened.

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

.lacto_find_root <- function() {
  d <- getwd()
  repeat {
    if (file.exists(file.path(d, "config", "paths.yaml"))) return(d)
    parent <- dirname(d)
    if (identical(parent, d)) {
      stop("project root (config/paths.yaml) not found above ", getwd())
    }
    d <- parent
  }
}

.lacto_root <- .lacto_find_root()
source(file.path(.lacto_root, "scripts", "utils", "artifacts.R"))
source(file.path(.lacto_root, "scripts", "utils", "provenance.R"))

## Named-element lookup that returns NULL instead of erroring when `key`
## isn't present — mirrors bootstrap.py's `_named()`.
.lacto_named <- function(coll, key) {
  if (is.null(coll)) return(NULL)
  tryCatch(coll[[key]], error = function(e) NULL)
}

## Build a launch-agnostic bootstrap object. `sm` is the `snakemake` S4 object
## when running under Snakemake's `script:` directive, or NULL in standalone
## debug mode.
boot_init <- function(sm = NULL) {
  self <- new.env(parent = emptyenv())

  self$sm   <- sm
  self$root <- .lacto_root

  cfg3          <- .lacto_load_config(file.path(self$root, "config"))
  self$.reg     <- cfg3$registry
  self$.ctx     <- cfg3$context
  self$.project <- cfg3$project

  has_sm_config <- !is.null(sm) && length(sm@config) > 0
  self$CFG <- if (has_sm_config) {
    sm@config
  } else {
    yaml::read_yaml(file.path(self$root, "config", "params.yaml"))
  }

  self$THREADS <- if (!is.null(sm)) as.integer(sm@threads %||% 1L) else 1L
  self$rule    <- if (!is.null(sm)) sm@rule else NULL

  ## --- parameters -------------------------------------------------------
  self$PAR <- function(..., default = NULL) {
    keys <- c(...)
    node <- self$CFG
    for (k in keys) {
      if (!is.list(node) || is.null(node[[k]])) return(default)
      node <- node[[k]]
    }
    node
  }

  self$SEED <- as.integer(self$PAR("project", "seed", default = 42))

  self$set_seed <- function(seed = NULL) {
    seed <- if (is.null(seed)) self$SEED else seed
    set.seed(seed)
    message(sprintf("[bootstrap] seed = %d", seed))
    invisible(seed)
  }

  ## --- artifacts ----------------------------------------------------------
  self$meta <- function(key) .lacto_registry_meta(self$.reg, key)

  self$art <- function(key, ...) {
    p <- .lacto_registry_resolve(self$.reg, self$.ctx, key, ...)
    if (!is.null(self$sm)) p else file.path(self$root, p)
  }

  self$.outputs <- new.env(parent = emptyenv())

  self$IN <- function(key, ..., check = TRUE) {
    overrides <- list(...)
    if (!is.null(self$sm) && length(overrides) == 0) {
      p <- .lacto_named(self$sm@input, key)
      if (is.null(p)) {
        stop(sprintf("rule '%s' declares no input named '%s'", self$rule %||% "?", key))
      }
    } else {
      p <- do.call(self$art, c(list(key), overrides))
    }
    if (check) {
      spec  <- self$meta(key)
      probs <- .lacto_validate_path(spec, p, must_exist = TRUE)
      if (length(probs) > 0) {
        stop(sprintf("artifact '%s': %s", key, paste(probs, collapse = "; ")))
      }
    }
    p
  }

  self$OUT <- function(key, ...) {
    overrides <- list(...)
    if (!is.null(self$sm) && length(overrides) == 0) {
      p <- .lacto_named(self$sm@output, key)
      if (is.null(p)) {
        stop(sprintf("rule '%s' declares no output named '%s'", self$rule %||% "?", key))
      }
    } else {
      p <- do.call(self$art, c(list(key), overrides))
    }
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    assign(key, p, envir = self$.outputs)
    p
  }

  ## Fetch a raw (non-registry) named input/output — for rule inputs that
  ## come from project.yaml's source_data rather than an artifact id (e.g.
  ## expression_dir, clinical_csv). Falls back to a caller-supplied debug path.
  self$IN_raw <- function(key, debug_path) {
    if (!is.null(self$sm)) {
      p <- .lacto_named(self$sm@input, key)
      if (is.null(p)) {
        stop(sprintf("rule '%s' declares no input named '%s'", self$rule %||% "?", key))
      }
      p
    } else {
      debug_path
    }
  }

  ## --- log redirection (matches the original snakemake_bootstrap.R behavior) --
  self$.logcon <- NULL
  if (!is.null(sm) && length(sm@log) > 0 && nzchar(sm@log[[1]])) {
    dir.create(dirname(sm@log[[1]]), recursive = TRUE, showWarnings = FALSE)
    con <- file(sm@log[[1]], open = "wt")
    sink(con, split = FALSE)
    sink(con, type = "message")
    self$.logcon <- con
    message(sprintf("[bootstrap] rule=%s threads=%d", self$rule %||% "?", self$THREADS))
  }

  ## --- reproducibility: auto-stamp provenance + close log on finalize -------
  self$finalize <- function() {
    for (key in ls(self$.outputs)) {
      path <- get(key, envir = self$.outputs)
      tryCatch({
        .lacto_provenance_stamp(
          path, artifact_id = key, spec = self$meta(key),
          project = self$.project, context = self$.ctx,
          rule = self$rule, seed = self$SEED,
          root = self$root, config_dir = file.path(self$root, "config")
        )
      }, error = function(e) {
        message(sprintf("[provenance] warning for %s: %s", key, conditionMessage(e)))
      })
    }
    if (!is.null(self$.logcon)) {
      sink(type = "message")
      sink()
      close(self$.logcon)
      self$.logcon <- NULL
    }
  }

  class(self) <- "lacto_boot"
  self
}

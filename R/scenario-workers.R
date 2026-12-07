# AI-assisted maintenance (2026-11-08); scope and verification: inst/AI_ASSISTANCE.md.
# Worker bootstrap transports values; compatibility is checked in the caller.
# Worker-local state store (keeps worker .GlobalEnv untouched for CRAN compliance).
.cast_worker_env <- new.env(parent = emptyenv())

.cast_compare_worker_identity <- function() {
  ns <- asNamespace("castSDM")
  list(version = as.character(getNamespaceVersion(ns)),
    path = normalizePath(getNamespaceInfo(ns, "path"), winslash = "/", mustWork = TRUE),
    R = as.character(getRversion()),
    code = .cast_code_dependencies(c(".cast_compare_one", ".cast_compare_baseline_block",
      ".cast_attribution_worker_block")))
}

.cast_check_compare_worker <- function(expected, actual, worker) {
  fields <- c("version", "path", "R", "code")
  changed <- fields[!vapply(fields, function(field)
    identical(expected[[field]], actual[[field]]), logical(1))]
  if (!length(changed)) return(invisible(TRUE))
  labels <- c(version = "package version", path = "package path", R = "R version", code = "core scenario code")
  label <- paste(unname(labels[changed]), collapse = ", ")
  cli::cli_abort(c(
    "Scenario worker {worker} differs in {label}.",
    i = "Caller: castSDM {expected$version}, R {expected$R}, {.path {expected$path}}.",
    i = "Worker: castSDM {actual$version}, R {actual$R}, {.path {actual$path}}.",
    i = "Reload the calling session from the intended installed package; in-memory modifications cannot be sent as an installed namespace."))
}

.cast_start_compare_cluster <- function(workers) {
  # Materialize the loaded caller's identity before crossing the socket.
  # Reading an installed DESCRIPTION alone cannot identify a loaded namespace.
  expected <- .cast_compare_worker_identity()
  libraries <- .libPaths()
  cl <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla")
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cl), add = TRUE)
  initialize <- function(libs, package_path) {
    preloaded <- "castSDM" %in% loadedNamespaces()
    is_installed <- file.exists(file.path(package_path, "Meta", "package.rds"))
    if (is_installed) {
      library <- dirname(package_path)
      .libPaths(unique(c(library, libs)))
      ns <- loadNamespace("castSDM", lib.loc = library)
    } else {
      .libPaths(libs)
      if (!requireNamespace("pkgload", quietly = TRUE)) {
        stop("pkgload is required for development-mode parallel workers.")
      }
      pkgload::load_all(package_path, quiet = TRUE, export_all = FALSE)
      ns <- asNamespace("castSDM")
    }
    functions <- c(".cast_code_dependencies", ".cast_compare_one", ".cast_compare_baseline_block",
      ".cast_attribution_worker_block")
    available <- all(vapply(functions, exists, logical(1), envir = ns, inherits = FALSE))
    code <- if (available) get(functions[1L], envir = ns)(functions[-1L]) else NULL
    list(version = as.character(getNamespaceVersion(ns)),
      path = normalizePath(getNamespaceInfo(ns, "path"), winslash = "/", mustWork = TRUE),
      R = as.character(getRversion()), code = code, preloaded = preloaded)
  }
  # Source/bytecode metadata can itself refer to a package namespace. Strip it
  # before serialization so the worker cannot load a default-library copy
  # while deserializing this closure, before .libPaths/lib.loc take effect.
  initialize <- utils::removeSource(initialize)
  environment(initialize) <- baseenv()
  actual <- parallel::clusterCall(cl, initialize, libraries, expected$path)
  for (i in seq_along(actual)) .cast_check_compare_worker(expected, actual[[i]], i)
  ready <- TRUE
  cl
}

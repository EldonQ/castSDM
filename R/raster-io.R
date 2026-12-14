# Shared row-block I/O. Model-specific calculations stay in their callers.
.cast_finite_rows <- function(x) rowSums(!is.finite(as.matrix(x))) == 0L

# Hash callback dependencies rather than unrelated objects in its enclosing
# environment (which can change merely because a caller stores the result).
.cast_callback_identity <- function(fun, depth = 0L) {
  if (depth > 5L) cli::cli_abort("Prediction callback dependencies are recursive; caching cannot fingerprint them.")
  if (is.primitive(fun)) return(fun)
  env <- environment(fun)
  if (isNamespace(env) || identical(env, baseenv())) {
    return(list(code = .cast_code_identity(fun), environment = environmentName(env)))
  }
  globals <- codetools::findGlobals(fun, merge = TRUE)
  values <- lapply(globals, function(name) {
    if (!exists(name, envir = env, inherits = TRUE)) return(NULL)
    value <- get(name, envir = env, inherits = TRUE)
    if (is.function(value)) .cast_callback_identity(value, depth + 1L) else value
  })
  list(code = .cast_code_identity(fun), dependencies = stats::setNames(values, globals))
}

.cast_raster_mask <- function(mask, template) {
  if (is.null(mask)) return(NULL)
  if (!inherits(mask, "SpatRaster")) cli::cli_abort("{.arg mask} must be a SpatRaster.")
  if (terra::nlyr(mask) != 1L) cli::cli_abort("{.arg mask} must have exactly one layer.")
  if (!isTRUE(terra::compareGeom(template, mask, lyrs = FALSE, stopOnError = FALSE))) {
    cli::cli_abort(c("Mask geometry must match the prediction grid.",
      i = "Align the mask explicitly with nearest-neighbour resampling before prediction."))
  }
  mask
}

.cast_raster_block <- function(r, row, nrows, col = 1L, ncols = terra::ncol(r)) {
  notes <- character()
  read <- function(x) withCallingHandlers(
    terra::values(x, row = row, nrows = nrows, col = col, ncols = ncols, mat = TRUE),
    warning = function(w) { notes <<- c(notes, conditionMessage(w)); invokeRestart("muffleWarning") })
  values <- tryCatch(read(r), error = identity)
  if (inherits(values, "error")) {
    original <- conditionMessage(values)
    sources <- lapply(seq_len(terra::nlyr(r)), function(i) terra::sources(r[[i]]))
    backed <- all(vapply(sources, function(x) length(x) && all(nzchar(x)) && all(file.exists(x)), logical(1)))
    reopened <- if (backed) tryCatch(terra::unwrap(terra::wrap(r, proxy = TRUE)), error = identity) else NULL
    if (inherits(reopened, "SpatRaster") && isTRUE(terra::compareGeom(r, reopened,
        lyrs = TRUE, stopOnError = FALSE))) values <- tryCatch(read(reopened), error = identity)
    if (inherits(values, "error")) {
      failed <- vapply(seq_len(terra::nlyr(r)), function(i)
        inherits(tryCatch(read(r[[i]]), error = identity), "error"), logical(1))
      selected <- if (any(failed)) which(failed) else seq_len(terra::nlyr(r))
      detail <- data.frame(variable = names(r)[selected],
        path = vapply(sources[selected], paste, character(1), collapse = ";"), stringsAsFactors = FALSE)
      context <- getOption("castSDM.read_context", "raster read")
      message <- paste0(context, ": rows ", row, "-", row+nrows-1L,
        "; ", paste(utils::head(paste(detail$variable, detail$path, sep = " = "), 3), collapse = "; "),
        if (nrow(detail) > 3L) paste0("; ", nrow(detail), " sources recorded"),
        ". Initial error: ", original, ". Retry: ", conditionMessage(values))
      stop(structure(list(message = message, call = NULL, context = context,
        row = row, nrows = nrows, sources = detail, warnings = unique(notes)),
        class = c("cast_raster_read_error", "error", "condition")))
    }
    cli::cli_warn("Recovered raster read after reopening the same sources once: {getOption('castSDM.read_context', 'raster read')}; rows {row}-{row+nrows-1L}; initial error: {original}.")
  }
  if (length(notes)) cli::cli_warn("Raster read warning: {paste(unique(notes), collapse = '; ')}")
  if (nrow(values) != nrows * ncols) {
    cli::cli_abort("Raster block read returned an unexpected number of cells.")
  }
  as.data.frame(values, check.names = FALSE)
}

# Read only column-tile windows containing requested native cells. Indices are
# block-relative and output retains their exact order, including duplicates.
.cast_raster_cells <- function(r, row, nrows, indices) {
  nc <- terra::ncol(r)
  if (!length(indices)) return(as.data.frame(stats::setNames(rep(list(numeric()), terra::nlyr(r)), names(r))))
  if (any(!is.finite(indices)) || any(indices < 1 | indices > nc*nrows) || any(indices != as.integer(indices)))
    cli::cli_abort("Requested cell indices lie outside the native raster block.")
  rr <- (indices-1L) %/% nc + 1L; cc <- (indices-1L) %% nc + 1L
  tiles <- split(seq_along(indices), (cc-1L) %/% 256L)
  windows <- lapply(tiles, function(at) c(min(rr[at]), max(rr[at]), min(cc[at]), max(cc[at])))
  cells <- sum(vapply(windows, function(w) (w[2L]-w[1L]+1L)*(w[4L]-w[3L]+1L), numeric(1)))
  north <- min(rr); left <- min(cc); height <- max(rr)-north+1L; width <- max(cc)-left+1L
  # Dense windows favour one bulk read over repeated source opens. This I/O
  # crossover never drops cells or changes the scientific analysis domain.
  if (cells >= height*width/2) {
    z <- .cast_raster_block(r, row+north-1L, height, left, width)
    return(z[(rr-north)*width + cc-left+1L, , drop = FALSE])
  }
  out <- matrix(NA_real_, length(indices), terra::nlyr(r), dimnames = list(NULL, names(r)))
  for (i in seq_along(tiles)) {
    at <- tiles[[i]]; w <- windows[[i]]; width <- w[4L]-w[3L]+1L
    z <- .cast_raster_block(r, row+w[1L]-1L, w[2L]-w[1L]+1L, w[3L], width)
    local <- (rr[at]-w[1L])*width + cc[at]-w[3L]+1L
    out[at, ] <- as.matrix(z[local, , drop = FALSE])
  }
  as.data.frame(out, check.names = FALSE)
}

.cast_mask_rows <- function(mask, row, nrows, n) {
  if (is.null(mask)) return(rep(TRUE, n))
  m <- .cast_raster_block(mask, row, nrows)[[1L]]
  if (length(m) != n) cli::cli_abort("Mask block read returned an unexpected number of cells.")
  is.finite(m) & m != 0
}

# Publish only a closed sibling file. Never copy into a visible final path.
# On Windows an existing destination must first move aside; restore it if
# publication fails. This is recoverable replacement, not a multi-file transaction.
.cast_publish_raster <- function(temp, path, overwrite = FALSE) {
  if (!file.exists(temp)) cli::cli_abort("Completed temporary raster is missing.")
  backup <- NULL
  if (file.exists(path)) {
    if (!overwrite) cli::cli_abort("Raster output already exists: {.path {path}}.")
    backup <- tempfile(".cast-backup-", tmpdir = dirname(path), fileext = ".tif")
    if (!file.rename(path, backup)) cli::cli_abort("Cannot replace locked raster: {.path {path}}.")
  }
  if (!file.rename(temp, path)) {
    restored <- is.null(backup) || file.rename(backup, path)
    if (!restored) cli::cli_abort("Raster publication failed; original output retained at {.path {backup}}.")
    cli::cli_abort("Cannot publish completed raster: {.path {path}}.")
  }
  if (!is.null(backup)) unlink(backup)
  invisible(path)
}

.cast_default_compression <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    opt <- getOption("castSDM.raster_compression", NULL)
    if (is.character(opt) && length(opt) == 1L && nzchar(opt)) return(opt)
    ok <- tryCatch({
      r <- terra::rast(nrows = 2L, ncols = 2L, vals = 1:4)
      f <- tempfile(fileext = ".tif")
      on.exit(unlink(f), add = TRUE)
      suppressWarnings(terra::writeRaster(r, f, overwrite = TRUE, datatype = "FLT4S",
        gdal = c("COMPRESS=ZSTD", "ZSTD_LEVEL=1", "TILED=YES")))
      file.exists(f) && file.info(f)$size > 0
    }, error = function(e) FALSE)
    cached <<- if (isTRUE(ok)) "ZSTD" else "LZW"
    cached
  }
})

.cast_raster_writer <- function(template, path, layers, datatype = "FLT4S",
                                 compression = .cast_default_compression(), overwrite = FALSE) {
  if (file.exists(path) && !overwrite) cli::cli_abort("Raster output already exists: {.path {path}}.")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writer <- new.env(parent = emptyenv())
  writer$path <- path
  writer$temp <- tempfile(".cast-raster-", tmpdir = dirname(path), fileext = ".tif")
  writer$raster <- terra::rast(template[[1]], nlyrs = length(layers))
  names(writer$raster) <- layers
  writer$open <- FALSE
  writer$overwrite <- overwrite
  writer$next_row <- 1L
  writer$finite <- numeric(length(layers))
  tryCatch({
    gdal <- c(paste0("COMPRESS=", compression),
      if (identical(compression, "ZSTD")) "ZSTD_LEVEL=1",
      "TILED=YES", "INTERLEAVE=BAND")
    .cast_raster_write_checked(terra::writeStart(writer$raster, writer$temp, overwrite = TRUE,
      wopt = list(datatype = datatype, gdal = gdal)), path)
    writer$open <- TRUE
  }, error = function(e) {
    unlink(writer$temp)
    stop(e)
  })
  writer
}

.cast_writer_block <- function(writer, values, row, nrows) {
  if (row != writer$next_row) cli::cli_abort("Raster output blocks must cover rows in order.")
  success <- .cast_raster_write_checked(terra::writeValues(writer$raster, values, row, nrows), writer$path)
  if (!isTRUE(success)) cli::cli_abort("Raster write failed at row {row}: {.path {writer$path}}.")
  cells <- nrows * terra::ncol(writer$raster)
  writer$finite <- writer$finite + colSums(matrix(is.finite(values), nrow = cells))
  writer$next_row <- row + nrows
  invisible(NULL)
}

.cast_raster_write_checked <- function(expr, path) {
  withCallingHandlers(force(expr), warning = function(w)
    cli::cli_abort("Raster I/O failed for {.path {path}}: {conditionMessage(w)}"))
}

.cast_raster_validate <- function(path, template, layers, expected = NULL, valid_layers = character(), n_valid = NULL) {
  r <- .cast_raster_write_checked(terra::rast(path), path)
  if (!identical(names(r), layers) ||
      !isTRUE(terra::compareGeom(template, r, lyrs = FALSE, stopOnError = FALSE)))
    cli::cli_abort("Raster grid or bands do not match the output contract: {.path {path}}.")
  .cast_raster_write_checked(terra::readStart(r), path)
  on.exit(terra::readStop(r), add = TRUE)
  rows <- max(1L, floor(64e6 / (16 * terra::ncol(r) * terra::nlyr(r))))
  finite <- numeric(length(layers))
  for (row in seq.int(1L, terra::nrow(r), by = rows)) {
    count <- min(rows, terra::nrow(r)-row+1L)
    values <- .cast_raster_write_checked(terra::readValues(r, row = row, nrows = count, mat = TRUE), path)
    if (nrow(values) != count * terra::ncol(r) || ncol(values) != length(layers))
      cli::cli_abort("Raster read-back returned an incomplete block at row {row}: {.path {path}}.")
    finite <- finite + colSums(is.finite(values))
  }
  if ((!is.null(expected) && any(finite != expected)) ||
      (length(valid_layers) && (!all(valid_layers %in% layers) ||
        any(finite[match(valid_layers, layers)] != n_valid))))
    cli::cli_abort("Raster read-back found different valid-cell counts: {.path {path}}.")
  invisible(TRUE)
}

.cast_writer_finish <- function(writer) {
  if (writer$next_row != terra::nrow(writer$raster)+1L)
    cli::cli_abort("Raster output is missing rows: {.path {writer$path}}.")
  template <- terra::rast(writer$raster, nlyrs = 1L)
  layers <- names(writer$raster)
  .cast_raster_write_checked(terra::writeStop(writer$raster), writer$path)
  writer$open <- FALSE
  # Release the temporary dataset before renaming it on Windows.
  writer$raster <- NULL
  if (isTRUE(getOption("castSDM.validate_write_readback", FALSE))) {
    .cast_raster_validate(writer$temp, template, layers, expected = writer$finite)
  } else {
    r <- .cast_raster_write_checked(terra::rast(writer$temp), writer$path)
    if (!identical(names(r), layers) ||
        !isTRUE(terra::compareGeom(template, r, lyrs = FALSE, stopOnError = FALSE)))
      cli::cli_abort("Raster grid or bands do not match the output contract: {.path {writer$path}}.")
    rm(r)
  }
  .cast_publish_raster(writer$temp, writer$path, writer$overwrite)
  invisible(writer$path)
}

.cast_writer_abort <- function(writer) {
  if (isTRUE(writer$open)) try(terra::writeStop(writer$raster), silent = TRUE)
  writer$raster <- NULL
  writer$open <- FALSE
  if (file.exists(writer$temp)) unlink(writer$temp)
  invisible(NULL)
}

# ---- Merged from raster-inputs.R ----

.cast_assert_raster_sources <- function(x, label) {
  if (is.null(x) || !inherits(x, "SpatRaster")) return(invisible(TRUE))
  paths <- unique(as.character(terra::sources(x)))
  paths <- paths[!is.na(paths) & nzchar(paths)]
  # GDAL virtual/subdataset connections are not ordinary filesystem paths.
  virtual <- grepl("^/vsi|^[[:alpha:]][[:alnum:]+.-]*:", paths) &
    !grepl("^[[:alpha:]]:/", chartr("\\", "/", paths))
  missing <- paths[!virtual & !file.exists(paths)]
  if (length(missing)) cli::cli_abort(c(
    "Missing file-backed raster source for {label}.",
    i = "{length(missing)} source file{?s} unavailable; first: {.path {missing[1L]}}.",
    i = "Update input paths after moving data. Keep source files available until comparison finishes."))
  invisible(TRUE)
}

.cast_assert_compare_sources <- function(plan) {
  if (!plan$raster) return(invisible(TRUE))
  .cast_assert_raster_sources(plan$current, "current")
  for (scenario in names(plan$future))
    .cast_assert_raster_sources(plan$future[[scenario]], paste("future scenario", scenario))
  .cast_assert_raster_sources(plan$mask, "mask")
  invisible(TRUE)
}

# Publish a complete block in one rename. An interrupted write never becomes input.
write_checkpoint <- function(value, path) {
  temp <- tempfile(".writing-", tmpdir = dirname(path))
  on.exit(unlink(temp), add = TRUE)
  saveRDS(value, temp, compress = FALSE)
  if (file.exists(path) || !file.rename(temp, path))
    cli::cli_abort("Could not save the checkpoint. Use a separate directory for each run.")
}

open_checkpoint <- function(path, spec, data_fn, engine, settings) {
  if (!rlang::is_string(path) || !nzchar(trimws(path)))
    cli::cli_abort("Supply a directory name for {.arg checkpoint}.")
  if (!is.null(data_fn) || !engine %in% c("bayes_laplace", "cpp_laplace"))
    cli::cli_abort("Checkpoints require built-in simulations with bayes_laplace or cpp_laplace.")
  if (!length(.glmmplanr_source_md5))
    cli::cli_abort("Install the package from source before using checkpoints.")
  key <- validation_key(list(), list(spec = spec, settings = settings,
    build = .glmmplanr_source_md5, platform = R.version$platform, version = R.version.string))
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE))
    cli::cli_abort("Cannot create the checkpoint directory.")
  header <- file.path(path, "settings.rds")
  if (file.exists(header)) {
    if (!identical(readRDS(header), key))
      cli::cli_abort("Checkpoint settings or software differ. Use a new directory for a new run.")
  } else {
    if (length(list.files(path, all.files = TRUE, no.. = TRUE)))
      cli::cli_abort("Choose an empty directory or the checkpoint of the same run.")
    write_checkpoint(key, header)
  }
  key
}

# Retain just the quantities used in the final summary, never the fitted models.
checkpoint_block <- function(path, key, indices, simulate_block, verbose) {
  file <- file.path(path, sprintf("block-%d.rds", indices[1L]))
  stamp <- function(rows) rlang::hash(list(key, indices, rows))
  if (file.exists(file)) {
    block <- readRDS(file)
    if (!identical(block$stamp, stamp(block$rows)) || length(block$rows) != length(indices))
      cli::cli_abort("Checkpoint block does not match this run. Use a new directory.")
    if (verbose) cli::cli_inform("Reusing simulations {indices[1L]} to {max(indices)}.")
    return(block$rows)
  }
  rows <- simulate_block(indices)
  write_checkpoint(list(stamp = stamp(rows), rows = rows), file)
  rows
}

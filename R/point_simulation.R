point_workers <- function(workers, nsim, engine, data_fn) {
  workers <- validate_positive_int(workers, "workers", 1L)
  if (workers > 1L && (!is.null(data_fn) ||
      !engine %in% c("cpp_laplace", "bayes_laplace", "lme4", "lme4_fast")))
    cli::cli_abort("Use {.code workers = 1L} for a custom generator or this engine. Parallel checks support built-in simulations with bayes_laplace, cpp_laplace, lme4 or lme4_fast.")
  chk <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  if (nzchar(chk) && chk != "false") workers <- min(workers, 2L)
  min(workers, nsim)
}

start_point_pool <- function(workers) {
  if (isTRUE(mirai::daemons_set())) return(FALSE)
  if (!start_mirai_pool(workers))
    cli::cli_abort("Cannot start simulation workers. Check the installation or use {.code workers = 1L}.")
  TRUE
}

# Keep only the fields that contribute to the summaries and saved estimates.
point_row <- function(row) {
  fields <- c("est", "se", "prob_est", "prob_se", "converged", "status", "error_reason")
  row$primary <- row$primary[fields]
  if (!is.null(row$reduced)) row$reduced <- row$reduced[fields]
  row
}

simulate_point_group <- function(job) {
  schedule <- generate_design_schedule(job$spec$dgp$design, job$n_subj, job$n_item)
  cache <- if (job$engine %in% c("cpp_laplace", "bayes_laplace"))
    prepare_cpp_schedule_cache(job$spec, schedule)
  lapply(job$streams, function(stream) {
    with_rng_stream(stream, point_row(execute_single_replication(
      spec = job$spec, schedule = schedule, cpp_cache = cache,
      engine_use = job$engine, re_primary = job$re, fast_stage = job$fast,
      do_compare = job$compare, check_trials = NULL
    )))
  })
}

# Report intermediate completions without changing the saved block or its order.
# The caller reports the end of the block, including on a checkpoint hit.
point_progress_batches <- function(indices, workers, simulate, progress) {
  n <- length(indices)
  out <- vector("list", n)
  done <- 0L
  per_worker <- 1L
  while (done < n) {
    batch <- seq.int(done + 1L, min(done + workers * per_worker, n))
    start <- proc.time()[["elapsed"]]
    out[batch] <- simulate(indices[batch])
    done <- done + length(batch)
    if (done == n) break
    elapsed <- proc.time()[["elapsed"]] - start
    progress(indices[done])
    # Aim for half-second updates. Grow gradually when the first fits are fast.
    if (workers > 1L) {
      growth <- min(4, 0.5 / max(elapsed, 0.001))
      per_worker <- max(1, floor(per_worker * growth))
    }
  }
  out
}

# The collector reads in order. Keep only the current block, even when resuming.
point_block_reader <- function(nsim, size, simulate_block, checkpoint, key, verbose) {
  block <- NULL
  function(i) {
    offset <- (i - 1L) %% size
    if (offset == 0L) {
      indices <- seq.int(i, min(i + size - 1, nsim))
      block <<- if (is.null(checkpoint)) simulate_block(indices) else
        checkpoint_block(checkpoint, key, indices, simulate_block, verbose)
    }
    block[[offset + 1L]]
  }
}

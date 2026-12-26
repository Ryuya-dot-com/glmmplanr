# Replication numbers belong to the design point, independently of the task split.
grid_tasks <- function(grid_sub, all_streams, pt_indices, rep_range, workers, verbose) {
  n_rep_sub <- length(rep_range)
  if (length(pt_indices) == 0L || n_rep_sub == 0L) return(list())
  target_tasks <- max(length(pt_indices), workers * 4L, if (isTRUE(verbose)) 16L else 1L)
  chunks_per_pt <- max(1L, min(n_rep_sub, ceiling(target_tasks / length(pt_indices))))
  local_bounds <- split_indices(n_rep_sub, chunks_per_pt)

  out_tasks <- list()
  tid <- 0L
  for (p_i in pt_indices) {
    st_p <- all_streams[[p_i]]
    for (ch in seq_along(local_bounds)) {
      idx_vec <- rep_range[local_bounds[[ch]]]
      tid <- tid + 1L
      out_tasks[[tid]] <- list(
        pt_idx = p_i,
        rep_idx = idx_vec,
        n_subj = grid_sub$n_subj[p_i],
        n_item = grid_sub$n_item[p_i],
        streams = st_p[idx_vec]
      )
    }
  }
  out_tasks
}

# Resolve promises here so that serializing the worker never captures the search
# frame, its streams or the results of other candidates.
grid_worker <- function(spec, engine_use, fast_stage, re_primary, do_cmp) {
  force(spec)
  force(engine_use)
  force(fast_stage)
  force(re_primary)
  force(do_cmp)
  function(tsk) {
    schedule <- generate_design_schedule(
      spec$dgp$design, n_subj = tsk$n_subj, n_item = tsk$n_item
    )
    cpp_cache <- if (engine_use %in% c("cpp_laplace", "bayes_laplace")) {
      prepare_cpp_schedule_cache(spec, schedule)
    } else {
      NULL
    }

    data <- collect_replications(length(tsk$rep_idx), do_cmp, function(k) {
      with_rng_stream(
        tsk$streams[[k]],
        execute_single_replication(
          spec = spec,
          schedule = schedule,
          cpp_cache = cpp_cache,
          engine_use = engine_use,
          re_primary = re_primary,
          fast_stage = fast_stage,
          do_compare = do_cmp
        )
      )
    })
    list(point = tsk$pt_idx, indices = tsk$rep_idx, record = data$record, patterns = data$patterns)
  }
}

# Within each point, tasks cover consecutive, disjoint replication ranges.
# Restore their original order before pooling results from multiple stages.
combine_grid_chunks <- function(chunks, nsim) {
  starts <- vapply(chunks, function(x) x$indices[1L], numeric(1L))
  chunks <- chunks[order(starts)]
  indices <- unlist(lapply(chunks, "[[", "indices"), use.names = FALSE)
  if (length(indices) != nsim || any(indices != seq_len(nsim)))
    cli::cli_abort("Grid results contain missing or duplicated replications.")
  records <- lapply(chunks, "[[", "record")
  r <- records[[1L]]
  if (length(records) > 1L) {
    for (name in names(r)[-1L]) {
      if (!is.null(r[[name]]))
        r[[name]] <- unlist(lapply(records, "[[", name), use.names = FALSE)
    }
  }
  r$nsim <- nsim
  patterns <- Reduce(combine_pattern_totals, lapply(chunks, "[[", "patterns"))
  list(record = r, patterns = patterns)
}

# An interim failure can stop a candidate. A conditional denominator with no
# usable fits remains undecided unless even perfect remaining fits cannot pass.
curtail_grid_point <- function(r, spec, n_subj, n_item, nsim, engine) {
  if (spec$failure_policy == "conditional") {
    valid <- sum(valid_replications(r, spec$scale))
    if ((valid + nsim - r$nsim) / nsim < spec$min_valid_rate - 1e-12) return(TRUE)
    if (valid == 0L) return(FALSE)
  }
  spec$mc_conf_level <- max(0.999, spec$mc_conf_level)
  interim <- summarize_record(r, spec, n_subj, n_item, engine, valid_gate_override = TRUE)
  identical(interim$decision_status, "fail")
}

grid_curtailment <- function(chunks, grid, spec, interim, nsim, engine) {
  stop_early <- vapply(seq_len(nrow(grid)), function(i) {
    r <- combine_grid_chunks(chunks[[i]], interim)$record
    curtail_grid_point(r, spec, grid$n_subj[i], grid$n_item[i], nsim, engine)
  }, logical(1L))
  # Always fully verify the ceiling point if every candidate would stop.
  if (all(stop_early)) stop_early[which.max(grid$n_subj * 1e5 + grid$n_item)] <- FALSE
  stop_early
}

evaluate_grid_batch <- function(
  spec, grid_sub, point_bases, nsim, engine_use, fast_stage, workers,
  parallel_backend, keep_raw = FALSE, allow_curtail = FALSE,
  stage_label = NULL, verbose = FALSE
) {
  n_pts <- nrow(grid_sub)
  points <- seq_len(n_pts)
  re <- if (fast_stage && !is.null(spec$stage1_re)) spec$stage1_re else spec$analysis_re
  compare <- spec$on_singular == "flag_and_compare" && re == "maximal"
  worker <- grid_worker(spec, engine_use, fast_stage, re, compare)
  streams <- lapply(points, function(i) {
    derive_rep_substreams(point_bases[[i]], nsim = nsim, offset = 0L)
  })
  run <- function(selected, reps, label) {
    tasks <- grid_tasks(grid_sub, streams, selected, reps, workers, verbose)
    parts <- run_parallel_tasks(tasks, worker, workers, parallel_backend,
                                stage_label = label, verbose = verbose)
    ids <- vapply(parts, "[[", integer(1L), "point")
    unname(split(parts, factor(ids, levels = points)))
  }

  stopped <- rep(FALSE, n_pts)
  used <- rep(nsim, n_pts)
  if (isTRUE(allow_curtail) && !fast_stage && nsim >= 200L && n_pts >= 2L) {
    interim <- max(100L, min(250L, as.integer(nsim %/% 4L)))
    first <- if (is.null(stage_label)) "Interim Screening" else paste0(stage_label, " (Interim)")
    chunks <- run(points, seq_len(interim), first)
    stopped <- grid_curtailment(chunks, grid_sub, spec, interim, nsim, engine_use)
    used[stopped] <- interim
    remaining <- which(!stopped)
    last <- if (is.null(stage_label)) "Full Verification" else paste0(stage_label, " (Full)")
    extra <- run(remaining, seq.int(interim + 1L, nsim), last)
    for (i in remaining) chunks[[i]] <- c(chunks[[i]], extra[[i]])
  } else {
    chunks <- run(points, seq_len(nsim), stage_label)
  }

  rows <- vector("list", n_pts)
  raw <- if (keep_raw) vector("list", n_pts)
  for (i in points) {
    data <- combine_grid_chunks(chunks[[i]], used[i])
    r <- data$record
    n_subj <- grid_sub$n_subj[i]
    n_item <- grid_sub$n_item[i]
    row <- summarize_record(r, spec, n_subj, n_item, engine_use)
    row[pattern_columns] <- as.list(data$patterns)
    row$curtailed <- stopped[i]
    row <- append_reduced_metrics(row, r, spec, n_subj, n_item, engine_use)
    if (keep_raw) raw[[i]] <- r
    if (!fast_stage) row$replications <- I(list(if (identical(row$decision_status, "indeterminate")) r))
    rows[[i]] <- row
  }
  list(summary = do.call(rbind, rows), raw = raw)
}

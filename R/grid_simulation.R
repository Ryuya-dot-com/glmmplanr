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

    nb <- length(tsk$rep_idx)
    est <- rep(NA_real_, nb)
    se <- rep(NA_real_, nb)
    pest <- rep(NA_real_, nb)
    pse <- rep(NA_real_, nb)
    sing <- rep(NA, nb)
    conv <- rep(FALSE, nb)
    status <- rep("engine_error", nb)
    err <- rep("", nb)
    nobs <- rep(0L, nb)
    patterns <- empty_pattern_totals

    red_est <- rep(NA_real_, nb)
    red_se <- rep(NA_real_, nb)
    red_pest <- rep(NA_real_, nb)
    red_pse <- rep(NA_real_, nb)
    red_conv <- rep(FALSE, nb)
    red_status <- rep("engine_error", nb)

    for (k in seq_len(nb)) {
      ro <- with_rng_stream(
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
      est[k] <- ro$primary$est
      se[k] <- ro$primary$se
      pest[k] <- ro$primary$prob_est
      pse[k] <- ro$primary$prob_se
      sing[k] <- ro$sing_init
      conv[k] <- isTRUE(ro$primary$converged)
      status[k] <- ro$primary$status
      err[k] <- ro$primary$error_reason
      nobs[k] <- ro$nobs
      patterns <- combine_pattern_totals(patterns, ro$patterns)
      if (do_cmp && !is.null(ro$reduced)) {
        red_est[k] <- ro$reduced$est
        red_se[k] <- ro$reduced$se
        red_pest[k] <- ro$reduced$prob_est
        red_pse[k] <- ro$reduced$prob_se
        red_conv[k] <- isTRUE(ro$reduced$converged)
        red_status[k] <- ro$reduced$status
      }
    }
    list(
      pt_idx = tsk$pt_idx,
      rep_idx = tsk$rep_idx,
      est = est, se = se, pest = pest, pse = pse,
      sing = sing, conv = conv, status = status, err = err, nobs = nobs, patterns = patterns,
      red_est = red_est, red_se = red_se, red_pest = red_pest, red_pse = red_pse,
      red_conv = red_conv, red_status = red_status
    )
  }
}

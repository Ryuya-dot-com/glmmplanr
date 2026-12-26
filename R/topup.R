#' Execute Pre-Specified Independent Top-Up Verification on Indeterminate Candidates
#' @noRd
apply_indeterminate_topup <- function(
  verified_df,
  verified_raw,
  grid_df,
  point_base_topup,
  spec,
  nsim_topup,
  topup_policy = "independent",
  workers,
  parallel_backend,
  verbose = TRUE
) {
  verified_df$nsim_initial <- verified_df$nsim
  verified_df$nsim_topup_used <- 0L
  verified_df$decision_initial <- verified_df$decision_status
  verified_df$topup_only_power <- NA_real_

  ind_idx <- which(verified_df$decision_status == "indeterminate")
  if (length(ind_idx) == 0L) {
    return(verified_df)
  }

  if (verbose) {
    cli::cli_inform(
      "Running {nsim_topup} independent replications on {length(ind_idx)} borderline candidate(s) (policy = {.val {topup_policy}})..."
    )
  }

  g_match <- match(
    paste(verified_df$n_subj[ind_idx], verified_df$n_item[ind_idx]),
    paste(grid_df$n_subj, grid_df$n_item)
  )
  sub_grid <- grid_df[g_match, , drop = FALSE]
  top_bases <- point_base_topup[g_match]

  top_out <- evaluate_grid_batch(
    spec = spec,
    grid_sub = sub_grid,
    point_bases = top_bases,
    nsim = nsim_topup,
    engine_use = spec$engine,
    fast_stage = FALSE,
    workers = workers,
    parallel_backend = parallel_backend,
    keep_raw = identical(topup_policy, "pooled"),
    stage_label = "Additional simulations",
    verbose = verbose
  )

  for (j in seq_along(ind_idx)) {
    r_i <- ind_idx[j]
    if (identical(topup_policy, "independent")) {
      fresh <- attach_grid_meta(top_out$summary[j, , drop = FALSE], grid_df)
      fresh$stage <- paste0(verified_df$stage[r_i], "+independent")
      fresh$nsim_initial <- verified_df$nsim_initial[r_i]
      fresh$nsim_topup_used <- fresh$nsim
      fresh$decision_initial <- verified_df$decision_initial[r_i]
      fresh$topup_only_power <- fresh$power
      verified_df[r_i, names(fresh)] <- fresh
    } else {
      raw_init <- verified_raw[[r_i]]
      raw_top <- top_out$raw[[j]]

      pooled <- pool_replications(raw_init, raw_top, spec, verified_df[r_i, , drop = FALSE],
                                  top_out$summary[j, , drop = FALSE])

      pooled <- attach_grid_meta(pooled, grid_df)
      pooled$stage <- paste0(verified_df$stage[r_i], "+topup")
      pooled$nsim_initial <- raw_init$nsim
      pooled$nsim_topup_used <- raw_top$nsim
      pooled$decision_initial <- verified_df$decision_initial[r_i]
      pooled$topup_only_power <- top_out$summary$power[j]

      verified_df[r_i, names(pooled)] <- pooled
    }
  }

  verified_df
}

pool_replications <- function(initial, extra, spec, row, extra_summary) {
  # Version 7 regularized fits had neither ML rank checks nor recovery.
  if (is.null(initial$action)) {
    initial$action <- rep("none", initial$nsim)
    initial$initial_status <- initial$status
    initial$boundary <- initial$final_sing <- rep(NA, initial$nsim)
  }
  r <- Map(c, initial[names(extra)], extra)
  r$nsim <- initial$nsim + extra$nsim
  out <- summarize_record(r, spec, row$n_subj, row$n_item, spec$engine)
  out <- append_reduced_metrics(out, r, spec, row$n_subj, row$n_item, spec$engine)
  out[pattern_columns] <- as.list(pooled_pattern_totals(row, extra_summary))
  out$replications <- I(list(if (identical(out$decision_status, "indeterminate")) r))
  out
}

diagnose_saved_plan_incompatibility <- function(result, old_specs) {
  meta <- result$search_meta
  reasons <- character(0)
  if (is.null(result$robust) && identical(meta$mc_adjustment, "bonferroni") &&
      identical(meta$method, "surrogate_gp") && is.null(meta$mc_family_size) &&
      !isTRUE(meta$n_grid_total <= meta$n_eval_init + meta$n_eval_adapt)) {
    reasons <- c(reasons, "Earlier adaptive searches did not reserve a Bonferroni adjustment for follow-up candidates.")
  }
  if (is.null(meta$simulation_version) &&
      any(vapply(old_specs, function(sp) isTRUE(sp$dgp$design$attrition > 0), logical(1L)))) {
    reasons <- c(reasons, "Earlier versions used a different trial missingness mechanism.")
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 4L) {
    used_old_prob_scale <- vapply(old_specs, function(sp) {
      w <- sp$contrast_weights
      isTRUE(
        sp$scale %in% c("pp", "prob") && length(w) > 0L && all(is.finite(w)) &&
          any(abs(w) > 0) && abs(max(abs(w)) - 1.0) > 1e-12
      )
    }, logical(1L))
    used_old_partial_fastpath <- vapply(old_specs, function(sp) {
      isTRUE(
        !is.null(sp$dgp$design$items_per_subject) &&
          isTRUE(sp$dgp$design$attrition == 0) &&
          isTRUE(dropout_rate(sp$dgp$design) == 0)
      )
    }, logical(1L))
    if (any(used_old_prob_scale)) {
      reasons <- c(
        reasons,
        "Earlier versions computed probability-scale standard errors on unnormalized contrast weights, so saved candidate decisions cannot be combined with updated evaluations."
      )
    }
    if (any(used_old_partial_fastpath)) {
      reasons <- c(
        reasons,
        "When each participant saw only some items and no trials were missing, the earlier analysis skipped a check for estimable cell effects."
      )
    }
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 3L) {
    used_old_scale <- vapply(old_specs, function(sp) {
      isTRUE(sp$prior_tau_sd < 0.5) &&
        (identical(sp$engine, "bayes_laplace") || identical(sp$on_singular, "switch_bayes"))
    }, logical(1L))
    if (any(used_old_scale)) {
      reasons <- c(
        reasons,
        "The previous regularized estimator used 0.5 for `prior_tau_sd` values below 0.5."
      )
    }
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 5L) {
    used_pos_chance <- vapply(old_specs, function(sp) {
      isTRUE(sp$dgp$chance > 0) && !identical(sp$analysis_link, "logit")
    }, logical(1L))
    used_nondefault_assurance <- vapply(old_specs, function(sp) {
      ca <- sp$ci_assurance
      isTRUE(!is.null(ca) && length(ca) == 1L && is.finite(ca) && abs(ca - 0.80) > 1e-12)
    }, logical(1L))
    used_cond_zero_valid <- any(vapply(old_specs, function(sp) {
      identical(sp$failure_policy, "conditional")
    }, logical(1L))) && is.data.frame(result$verified) && ("n_valid" %in% names(result$verified)) &&
      any(result$verified$n_valid == 0L, na.rm = TRUE)
    if (any(used_pos_chance)) {
      reasons <- c(
        reasons,
        "The earlier fit limited the starting intercept and link values for tasks with a guessing floor. This can change the number of valid fits and the decision."
      )
    }
    if (any(used_nondefault_assurance)) {
      reasons <- c(
        reasons,
        "The saved ci_width_q80 used your chosen assurance level. Recompute the plan to obtain the 80th percentile of interval widths."
      )
    }
    if (isTRUE(used_cond_zero_valid)) {
      reasons <- c(
        reasons,
        "The saved plan reports conditional intervals even where no fit was valid. Those intervals are undefined."
      )
    }
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 6L) {
    native <- vapply(old_specs, function(sp)
      isTRUE(sp$engine %in% c("cpp_laplace", "bayes_laplace")) || identical(sp$on_singular, "switch_bayes"),
      logical(1L))
    if (any(native)) reasons <- c(reasons,
      "Earlier native fits did not verify the final fixed-effect score. Do not combine those estimates with fresh fits.")
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 7L) {
    if (any(vapply(old_specs, joint_native_fit, logical(1L)))) reasons <- c(reasons,
      "Earlier fits used different covariance updates and standard errors. Recompute with joint Laplace estimation.")
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 8L) {
    affected <- vapply(old_specs, function(sp)
      isTRUE(engine_supports_singularity(sp$engine)) || identical(sp$laplace_failure, "stan_hmc") ||
        identical(sp$corr_density, "matrix"), logical(1))
    if (any(affected)) reasons <- c(reasons,
      "Recompute to retain the original fit status and any refits separately.")
  }
  if (is.null(meta$simulation_version) || meta$simulation_version < 9L) {
    affected <- vapply(old_specs, function(sp)
      joint_native_fit(sp) && (isTRUE(sp$dgp$chance == 0) || identical(sp$analysis_link, "logit")),
      logical(1L))
    if (any(affected)) reasons <- c(reasons,
      "Recompute joint logit fits with the stable conditional likelihood difference.")
  }
  reasons
}

# A template need not be one of the scenarios that were actually evaluated.
plan_specs <- function(result) {
  if (length(result$robust$specs)) result$robust$specs else list(result$spec)
}

check_plan_targets <- function(result) {
  specs <- plan_specs(result)
  for (i in seq_along(specs)) {
    scenario <- if (length(specs) > 1L) paste0("Scenario '", names(specs)[i], "'. ") else ""
    check_search_target(specs[[i]], paste0(scenario, "Revise this target and rerun optimize_sample_size(). "))
  }
  invisible(TRUE)
}

check_compatible_saved_plan <- function(result, rerank = FALSE) {
  check_plan_targets(result)
  specs <- Filter(Negate(is.null), c(list(result$spec), result$robust$specs))
  for (sp in specs) {
    validate_factor_names_vec(sp$dgp$design$factor_names)
    if (is.null(sp$prob_boot) && sp$scale %in% c("pp", "prob")) {
      cli::cli_abort("Rerun this probability-scale plan with {.fn optimize_sample_size} to verify the target contrast under the current interval method.")
    }
  }
  reasons <- diagnose_saved_plan_incompatibility(result, specs)
  if (!length(reasons)) return(invisible(TRUE))

  # Re-ranking can describe old decisions. Combining draws requires the same method.
  if (rerank) {
    cli::cli_warn(c(
      "This ranking uses the saved decisions.",
      "!" = reasons[1L],
      "i" = "Rerun {.fn optimize_sample_size} before choosing a design."
    ))
  } else {
    cli::cli_abort(c("Rerun this plan with {.fn optimize_sample_size} before adding simulations.", reasons))
  }
  invisible(TRUE)
}

#' Run Additional Independent Top-Up Replications on Borderline Candidates
#'
#' All evaluated scenarios are checked for valid targets before any simulation.
#' Use `update(object, action = "topup", nsim_extra = ...)` to run new
#' simulations for each `"indeterminate"` candidate in a saved search.
#' In a multi-scenario search, only indeterminate candidate-by-scenario
#' rows receive new simulations. With no such rows, the result is unchanged.
#' Each round uses a fresh random number stream.
#'
#' Repeatedly checking candidates until one passes can increase the chance
#' of accepting a design that falls short of the target.
#' By default (`sequential_adjustment = "geometric"`), each independent top-up
#' round \eqn{r = 1, 2, \dots} tightens its Wilson confidence level to
#' \eqn{1 - (1 - \text{mc\_conf\_level}) / (m 2^{r + 1})}. With
#' `mc_adjustment = "bonferroni"`, \eqn{m} is the number of planned
#' verification decisions, including reserved candidates. Otherwise \eqn{m = 1}.
#' This allocates a nominal error budget. Wilson intervals are approximate,
#' so the schedule alone cannot guarantee the false-pass probability.
#' Confirm the chosen design with [validate_design_point()] using a fresh seed.
#'
#' @param object The saved result from [optimize_sample_size()].
#' @param nsim_extra Required. Supply a positive integer number of additional
#'   replications per indeterminate row.
#' @param topup_policy How top-up replications are used to update borderline
#'   candidates:
#'   * `"independent"` (default): Evaluates each `"indeterminate"` candidate
#'     using only the new `nsim_extra` simulations.
#'   * `"pooled"`: Pools prior and new replications (emits a warning and flags
#'     `search_meta$adaptive_pooled = TRUE` because data-adaptive pooling
#'     invalidates nominal fixed-sample Wilson coverage).
#' @param sequential_adjustment Multiplicity adjustment applied across repeated
#'   independent top-up rounds on `"indeterminate"` candidates:
#'   * `"geometric"` (default): Applies geometric alpha-spending
#'     (\eqn{\alpha_r = \alpha / 2^{r+1}}) to round \eqn{r} Wilson intervals.
#'   * `"none"` omits the adjustment across rounds but retains any
#'     Bonferroni adjustment across decisions. A warning reminds you that
#'     repeated checks can increase the overall false-pass rate.
#' @param workers Positive integer. If omitted, the search's worker count
#'   is reused. Set `workers = 1L` to run sequentially.
#' @param parallel_backend Parallel backend (`"auto"`, `"mirai"`, `"multicore"`,
#'   or `"sequential"`).
#' @param verbose Logical; print progress message (default `TRUE`).
#' @return Updated `"glmmplanr_result"` object with refined candidate diagnostics.
#' @examples
#' # Reuse the two allocations from the vocabulary study.
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' # Start with a budget too small to settle the power target.
#' initial <- optimize_sample_size(
#'   spec, allocations = allocations, nsim_final = 5L, seed = 417L,
#'   workers = 1L, verbose = FALSE,
#'   control = plan_control(stage = "search", nsim_sensitivity = 0L)
#' )
#' as.data.frame(initial)[c("n_subj", "n_item", "nsim", "decision_status")]
#' more <- update(initial, action = "topup", nsim_extra = 40L, workers = 1L,
#'                verbose = FALSE)
#' # Each updated row uses the 40 new attempts alone. Check its Wilson level too.
#' more$verified[c("n_subj", "n_item", "nsim", "mc_conf_level_used", "decision_status")]
#' @keywords internal
#' @usage NULL
#' @section Add simulations to a saved plan:
#' ```r
#' update(plan, action = "topup", nsim_extra = 5L, workers = 1L,
#'        topup_policy = "independent", sequential_adjustment = "geometric")
#' ```
#' Five simulations illustrate the call. Choose a simulation budget that
#' can resolve the target before making a study decision.
topup_verification <- function(
  result,
  nsim_extra = 1000L,
  topup_policy = c("independent", "pooled"),
  sequential_adjustment = c("geometric", "none"),
  workers = result$search_meta$workers,
  parallel_backend = "auto",
  verbose = TRUE
) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("topup_verification", environment(), match.call()))
  }
  if (!inherits(result, "glmmplanr_result")) {
    cli::cli_abort("{.arg result} must be a {.cls glmmplanr_result} object.")
  }
  topup_policy <- match.arg(topup_policy)
  sequential_adjustment <- match.arg(sequential_adjustment)
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  nsim_extra <- validate_positive_int(nsim_extra, "nsim_extra", 1L)
  workers <- validate_positive_int(workers, "workers", 1L)

  check_compatible_saved_plan(result)
  meta <- result$search_meta
  round_num <- if (is.null(meta$topup_rounds)) 1L else as.integer(meta$topup_rounds) + 1L
  rc <- result$robust
  decisions <- if (is.null(rc)) result$verified else rc$scenario_evaluations
  if (!any(decisions$decision_status == "indeterminate")) return(result)
  if (identical(topup_policy, "pooled")) {
    cli::cli_warn(c(
      "Pooling prior verification and adaptive top-up replications ({.code topup_policy = 'pooled'}).",
      "i" = "Data-adaptive pooling invalidates nominal fixed-sample Wilson coverage; use {.code topup_policy = 'independent'} or confirm the final design with {.fn validate_design_point}."
    ))
  } else {
    if (identical(sequential_adjustment, "none")) {
      cli::cli_warn(c(
        "Unadjusted repeated top-up verification ({.code sequential_adjustment = 'none'}) inflates overall false-pass probability across rounds.",
        "i" = "Use {.code sequential_adjustment = 'geometric'} or run a single independent confirmation via {.fn validate_design_point}."
      ))
    }
    if (round_num >= 2L) {
      cli::cli_warn(c(
        "Running sequential top-up round {round_num} on {.val indeterminate} candidates.",
        "i" = "Repeated re-evaluation triggers progressively stricter Wilson bounds; for a final confirmation on a chosen design, run {.fn validate_design_point} once."
      ))
    }
  }
  mc_adj <- if (!is.null(meta$mc_adjustment)) meta$mc_adjustment else "none"
  n_mult <- if (identical(mc_adj, "bonferroni")) max(nrow(decisions), meta$mc_family_size) else 1L
  conf_round <- if (identical(topup_policy, "independent")) {
    sequential_topup_conf_level(
      result$spec$mc_conf_level,
      round_num = round_num,
      n_decisions = n_mult,
      mode = sequential_adjustment
    )
  } else {
    sequential_topup_conf_level(
      result$spec$mc_conf_level,
      round_num = 1L,
      n_decisions = n_mult,
      mode = "none"
    )
  }

  extract_surface_grid <- function(surf, des) {
    if (!is.data.frame(surf) || !all(c("n_subj", "n_item") %in% names(surf))) return(NULL)
    cols <- intersect(
      c("n_subj", "n_item", "orig_grid_id", "grid_id", "n_trials_scheduled",
        "n_trials_expected", "n_trials_scheduled_max", "n_trials_scheduled_mean",
        "preference_score"),
      names(surf)
    )
    g <- surf[, cols, drop = FALSE]
    if (!("orig_grid_id" %in% names(g))) g$orig_grid_id <- seq_len(nrow(g))
    if (!("grid_id" %in% names(g))) g$grid_id <- seq_len(nrow(g))
    if (!("n_trials_scheduled" %in% names(g))) {
      g$n_trials_scheduled <- compute_scheduled_trials(des, g$n_subj, g$n_item)
    }
    if (!("n_trials_expected" %in% names(g))) {
      g$n_trials_expected <- compute_expected_trials(des, g$n_subj, g$n_item)
    }
    g
  }

  if (is.null(rc)) {
    result$verified <- topup_rows(
      result$verified, result$spec, result, nsim_extra,
      50L + round_num, topup_policy, workers, parallel_backend, verbose,
      conf_level_override = conf_round
    )
    s1_rows <- if (!is.null(result$evaluated) && ("stage" %in% names(result$evaluated))) {
      result$evaluated[result$evaluated$stage %in% c("surrogate_init", "surrogate_adapt"), , drop = FALSE]
    } else {
      NULL
    }
    result$evaluated <- if (!is.null(s1_rows) && nrow(s1_rows) > 0L) {
      align_and_bind_rows(list(s1_rows, result$verified))
    } else {
      result$verified
    }
    grid_base <- extract_surface_grid(result$surface, result$spec$dgp$design)
    if (!is.null(grid_base)) {
      s1_keep <- if (!is.null(s1_rows) && nrow(s1_rows) > 0L) {
        s1_rows[!(paste(s1_rows$n_subj, s1_rows$n_item) %in%
                    paste(result$verified$n_subj, result$verified$n_item)), , drop = FALSE]
      } else {
        NULL
      }
      eval_for_gp <- align_and_bind_rows(list(s1_keep, result$verified))
      eval_mask <- if ("evaluated" %in% names(result$surface)) result$surface$evaluated else NULL
      result$surface <- build_surrogate_surface(
        grid_base, eval_for_gp, result$spec, evaluated_mask = eval_mask, prefer = result$prefer
      )
    }
  } else {
    if (is.null(rc$specs)) cli::cli_abort("Rerun this saved plan to recover the scenario models for top-up.")
    ev <- rc$scenario_evaluations
    names_s <- names(rc$specs)
    slots <- max(50L, 30L + 2L * length(names_s), 7L + 5L * length(names_s)) + (round_num - 1L) * length(names_s) + seq_along(names_s)
    updated <- lapply(seq_along(names_s), function(i) {
      sn <- names_s[i]
      topup_rows(
        ev[ev$scenario == sn, , drop = FALSE], rc$specs[[sn]], result,
        nsim_extra, slots[i], topup_policy, workers, parallel_backend, verbose,
        conf_level_override = conf_round
      )
    })
    ev_new <- align_and_bind_rows(updated)
    result$robust$scenario_evaluations <- ev_new
    result$evaluated <- ev_new
    grid_base <- extract_surface_grid(result$surface, result$spec$dgp$design)
    if (!is.null(grid_base)) {
      result$surface <- rebuild_multi_scenario_surface(
        grid_base, ev_new, rc$specs, rc$exploratory_evaluations, prefer = result$prefer
      )
    }
  }
  nsim_sens <- if (!is.null(result$search_meta$nsim_sensitivity)) {
    as.integer(result$search_meta$nsim_sensitivity)
  } else if (!is.null(result$sensitivity) && nrow(result$sensitivity) > 0L) {
    as.integer(result$sensitivity$nsim[1L])
  } else {
    0L
  }
  result$search_meta$topup_rounds <- round_num
  result$search_meta$topup_policy <- topup_policy
  result$search_meta$sequential_adjustment <- sequential_adjustment
  result$search_meta$topup_mc_conf_level <- conf_round
  if (identical(topup_policy, "independent") && identical(sequential_adjustment, "geometric")) {
    result$search_meta$sequential_topup_adjusted <- TRUE
  }
  if (identical(topup_policy, "pooled")) {
    result$search_meta$adaptive_pooled <- TRUE
  }
  res_out <- switch_preference(result, result$prefer, verbose = FALSE)
  if (nsim_sens > 0L && is.null(res_out$sensitivity)) {
    opt_new <- res_out$optimal
    sens_scen_new <- if (!is.null(res_out$robust) && !is.null(res_out$robust$specs) &&
                         !is.null(opt_new$scenario) && length(opt_new$scenario) > 0L &&
                         (as.character(opt_new$scenario[1L]) %in% names(res_out$robust$specs))) {
      as.character(opt_new$scenario[1L])
    } else {
      NA_character_
    }
    sens_spec_new <- if (!is.na(sens_scen_new)) res_out$robust$specs[[sens_scen_new]] else res_out$spec
    if (has_random_slopes(sens_spec_new$dgp) &&
        !is.null(res_out$search_meta$seed) && !is.null(res_out$search_meta$n_grid_stride)) {
      if (isTRUE(verbose)) {
        scen_lbl <- if (!is.na(sens_scen_new)) paste0(" (", sens_scen_new, ")") else ""
        cli::cli_inform(
          "Updating 3-level random-slope sensitivity analysis at N_subj = {opt_new$n_subj}, N_item = {opt_new$n_item}{scen_lbl}..."
        )
      }
      surf_df <- res_out$surface
      opt_orig_id <- if (is.data.frame(surf_df) && "orig_grid_id" %in% names(surf_df)) {
        surf_df$orig_grid_id[surf_df$n_subj == opt_new$n_subj & surf_df$n_item == opt_new$n_item][1L]
      } else {
        1L
      }
      if (is.na(opt_orig_id)) opt_orig_id <- 1L
      res_out$sensitivity <- compute_sensitivity_table(
        spec = sens_spec_new,
        n_subj = opt_new$n_subj,
        n_item = opt_new$n_item,
        orig_grid_id = opt_orig_id,
        n_grid_stride = res_out$search_meta$n_grid_stride,
        nsim = nsim_sens,
        seed = res_out$search_meta$seed,
        workers = workers,
        parallel_backend = parallel_backend,
        verbose = verbose,
        source_scenario = sens_scen_new
      )
      res_out$search_meta$sensitivity_scenario <- if (!is.null(res_out$sensitivity)) sens_scen_new else NA_character_
    }
  }
  res_out
}

topup_rows <- function(
  ver, sp, result, nsim_extra, slot_extra, topup_policy, workers, parallel_backend, verbose,
  conf_level_override = sp$mc_conf_level
) {
  ind_idx <- which(ver$decision_status == "indeterminate")
  if (!length(ind_idx)) return(ver)
  sp_eval <- sp
  sp_eval$mc_conf_level <- conf_level_override
  stride <- result$search_meta$n_grid_stride

  surf <- result$surface
  g_match <- match(
    paste(ver$n_subj[ind_idx], ver$n_item[ind_idx]),
    paste(surf$n_subj, surf$n_item)
  )
  orig_ids <- surf$orig_grid_id[g_match]
  bases <- allocate_stage_point_streams(
    result$search_meta$seed, stage_slot = slot_extra, grid_ids = orig_ids, stride = stride
  )

  if (verbose) {
    cli::cli_inform(
      "Running {nsim_extra} independent top-up replications (policy = {.val {topup_policy}}, Wilson level = {sprintf('%.2f%%', 100 * conf_level_override)}) on {length(ind_idx)} indeterminate candidate(s)..."
    )
  }

  extra_out <- evaluate_grid_batch(
    spec = sp_eval,
    grid_sub = surf[g_match, , drop = FALSE],
    point_bases = bases,
    nsim = nsim_extra,
    engine_use = sp_eval$engine,
    fast_stage = FALSE,
    workers = workers,
    parallel_backend = parallel_backend,
    keep_raw = identical(topup_policy, "pooled"),
    stage_label = "Top-Up Verification",
    verbose = verbose
  )

  if (!engine_supports_singularity(sp_eval$engine))
    for (nm in setdiff(fit_count_columns, names(ver))) ver[[nm]] <- 0L
  if (!"nsim_initial" %in% names(ver)) ver$nsim_initial <- ver$nsim
  if (!"decision_initial" %in% names(ver)) ver$decision_initial <- ver$decision_status
  if (!"nsim_topup_used" %in% names(ver)) ver$nsim_topup_used <- 0L
  if (!"topup_only_power" %in% names(ver)) ver$topup_only_power <- NA_real_
  for (j in seq_along(ind_idx)) {
    r_i <- ind_idx[j]
    old_r <- ver[r_i, , drop = FALSE]
    ver$nsim_topup_used[r_i] <- if (identical(topup_policy, "independent")) nsim_extra else old_r$nsim_topup_used + nsim_extra
    ver$topup_only_power[r_i] <- extra_out$summary$power[j]
    new_r <- extra_out$summary[j, , drop = FALSE]
    if (identical(topup_policy, "independent")) {
      fresh <- attach_grid_meta(new_r, surf)
      if ("stage" %in% names(ver)) {
        fresh$stage <- paste0(old_r$stage, "+independent")
      }
      if ("scenario" %in% names(ver)) {
        fresh$scenario <- old_r$scenario
      }
      ver[r_i, names(fresh)] <- fresh
      next
    }
    if (is.list(old_r$replications) && is.list(old_r$replications[[1L]])) {
      summary <- attach_grid_meta(
        pool_replications(old_r$replications[[1L]], extra_out$raw[[j]], sp_eval, old_r, new_r),
        surf
      )
      ver[r_i, names(summary)] <- summary
      next
    }
    ver[r_i, pattern_columns] <- as.list(pooled_pattern_totals(old_r, new_r))
    # Fallback when a saved result retains only aggregate counts.
    n1 <- old_r$nsim; n2 <- new_r$nsim; ntot <- n1 + n2
    v1 <- old_r$n_valid; v2 <- new_r$n_valid; vtot <- v1 + v2

    k_sig <- round(old_r$effective_power * n1) + round(new_r$effective_power * n2)
    eff_pow <- k_sig / ntot
    cond_pow <- if (vtot > 0L) k_sig / vtot else NA_real_

    ver$nsim[r_i] <- ntot
    ver$n_valid[r_i] <- vtot
    ver$valid_rate[r_i] <- vtot / ntot
    ver$nonconv_rate[r_i] <- 1.0 - (vtot / ntot)
    if ("effective_logit_power" %in% names(ver)) {
      ver$effective_logit_power[r_i] <- (old_r$effective_logit_power * n1 + new_r$effective_logit_power * n2) / ntot
    }
    ver$effective_power[r_i] <- eff_pow
    ver$conditional_power[r_i] <- cond_pow

    denom_mc <- if (sp_eval$failure_policy == "effective") ntot else vtot
    pow_use <- if (sp_eval$failure_policy == "effective") eff_pow else cond_pow
    ver$power[r_i] <- pow_use
    ver$power_mcse[r_i] <- if (denom_mc > 0L) sqrt(pow_use * (1 - pow_use) / denom_mc) else NA_real_
    mc_pow <- wilson_mc_ci(k_sig, denom_mc, conf_level = sp_eval$mc_conf_level)
    ver$power_mc_lo[r_i] <- unname(mc_pow["lo"])
    ver$power_mc_hi[r_i] <- unname(mc_pow["hi"])

    if (!is.null(sp_eval$ci_width)) {
      k_aipe <- round(old_r$effective_aipe_prob * n1) + round(new_r$effective_aipe_prob * n2)
      eff_aipe <- k_aipe / ntot
      cond_aipe <- if (vtot > 0L) k_aipe / vtot else NA_real_
      ver$effective_aipe_prob[r_i] <- eff_aipe
      ver$conditional_aipe_prob[r_i] <- cond_aipe
      ver$aipe_prob[r_i] <- if (sp_eval$failure_policy == "effective") eff_aipe else cond_aipe
      mc_aipe <- wilson_mc_ci(k_aipe, denom_mc, conf_level = sp_eval$mc_conf_level)
      ver$aipe_mc_lo[r_i] <- unname(mc_aipe["lo"])
      ver$aipe_mc_hi[r_i] <- unname(mc_aipe["hi"])
    } else {
      mc_aipe <- c(lo = NA_real_, hi = NA_real_)
    }

    mc_joint <- c(lo = NA_real_, hi = NA_real_)
    if ("k_joint" %in% names(ver) && !is.null(sp_eval$ci_width)) {
      k_joint <- old_r$k_joint + new_r$k_joint
      ver$k_joint[r_i] <- k_joint
      ver$joint_prob[r_i] <- if (denom_mc > 0) k_joint / denom_mc else NA_real_
      mc_joint <- wilson_mc_ci(k_joint, denom_mc, sp_eval$mc_conf_level)
      ver$joint_mc_lo[r_i] <- mc_joint["lo"]
      ver$joint_mc_hi[r_i] <- mc_joint["hi"]
    }
    k_rope <- round(old_r$effective_rope_prob * n1) + round(new_r$effective_rope_prob * n2)
    ver$effective_rope_prob[r_i] <- k_rope / ntot
    ver$conditional_rope_prob[r_i] <- if (vtot > 0L) k_rope / vtot else NA_real_
    ver$rope_excl_prob[r_i] <- if (sp_eval$failure_policy == "effective") (k_rope / ntot) else ver$conditional_rope_prob[r_i]
    mc_rope <- wilson_mc_ci(k_rope, denom_mc, conf_level = sp_eval$mc_conf_level)
    ver$rope_mc_lo[r_i] <- unname(mc_rope["lo"])
    ver$rope_mc_hi[r_i] <- unname(mc_rope["hi"])

    pooled <- function(x, y, a, b) {
      if (a == 0L) return(y)
      if (b == 0L) return(x)
      (x * a + y * b) / (a + b)
    }
    for (nm in c("ci_width_mean", "prob_ci_width_mean_pp", "logit_ci_width_mean", "coverage",
                 "prob_coverage", "prob_diff_est_pp", "bias")) {
      ver[[nm]][r_i] <- pooled(old_r[[nm]], new_r[[nm]], v1, v2)
    }
    ver$rmse[r_i] <- sqrt(pooled(old_r$rmse^2, new_r$rmse^2, v1, v2))
    if (all(fit_count_columns %in% names(ver))) {
      ver$singular_rate[r_i] <- pooled(old_r$singular_rate, new_r$singular_rate,
                                     old_r$n_initial_ml, new_r$n_initial_ml)
      for (nm in fit_count_columns) ver[[nm]][r_i] <- old_r[[nm]] + new_r[[nm]]
    }
    for (nm in c("max_iter_rate", "error_rate", "n_trials_obs_mean")) {
      ver[[nm]][r_i] <- pooled(old_r[[nm]], new_r[[nm]], n1, n2)
    }
    # Marginal summaries do not retain the order statistics or subgroup counts.
    for (nm in intersect(c("ci_width_q80", "ci_width_q_assurance", "power_nonsingular", "coverage_nonsingular",
                           "type_m_error", "type_s_error", "reduced_power", "reduced_coverage",
                           "reduced_ci_width_mean"), names(ver))) ver[[nm]][r_i] <- NA_real_

    valid_gate_ok <- if (sp_eval$failure_policy == "effective") TRUE else ((vtot / ntot) >= sp_eval$min_valid_rate)
    ver$criterion_met[r_i] <- valid_gate_ok && check_criterion_met(
      sp_eval, ver$power[r_i], ver$aipe_prob[r_i], ver$rope_excl_prob[r_i], ver$joint_prob[r_i]
    )
    ver$decision_status[r_i] <- compute_decision_status(
      sp_eval, valid_gate_ok, mc_pow, mc_aipe, mc_rope, mc_joint
    )
    ver$mc_conf_level_used[r_i] <- sp_eval$mc_conf_level
  }

  ver
}

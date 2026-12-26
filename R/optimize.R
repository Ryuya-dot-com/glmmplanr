#' Choose Participant and Item Counts for a Power or Precision Target
#'
#' @description
#' Do you have two specific plans? Use `allocations` with one row per
#' participant and item pair. Use ranges to search combinations of counts.
#' Read the power estimate and its simulation interval together.
#' A search pass still requires an independent check with [validate_design_point()].
#'
#' Run `example("optimize_sample_size")` to compare two allocations.
#'
#' @details
#' Compare balanced designs with different numbers of participants and
#' items. Supply `allocations` to evaluate exact pairs. With ranges,
#' use `method = "grid"` to evaluate every combination or the default
#' `method = "surrogate_gp"` to screen candidates with a monotone Gaussian
#' process before verifying selected designs with new simulations.
#'
#' The search accounts for failed fits and Monte Carlo uncertainty
#' (Morris et al., 2019). It classifies each verified design as `"pass"`,
#' `"indeterminate"` or `"fail"`. Among passing designs, the Pareto frontier
#' lists pairs where reducing either count requires increasing the other.
#' Use `scenarios` to check whether a design meets the target across several
#' sets of assumptions.
#'
#' When a design limits consecutive runs, candidates infeasible in any required
#' schedule are excluded before search and listed in `search_meta$excluded_max_run`.
#' For person abilities, item difficulties, or population variance components
#' in a random-item Rasch model, use `plan_rasch(bank = "sampled")`.
#' Power-based searches require a nonzero planned effect in every scenario.
#' Use [validate_design_point()] to evaluate false positives at zero. For
#' ROPE exclusion each scenario must admit values in the proposed region.
#' A trial process can change these conditions with the allocation.
#' Designs that cannot address the target are removed before simulation.
#' See `search_meta$excluded_target` for the first blocking scenario and
#' reason per excluded allocation. If none remain, the error carries the
#' same table in `excluded`.
#' @param spec A `"glmmplanr_spec"` object produced by [specify_target()].
#' @param ... Unused. Name `allocations` explicitly.
#' @param allocations Optional two-column data frame with one exact
#'   `n_subj` and `n_item` pair per row. Omit both ranges for this mode.
#'   Grid search checks each pair and evaluates those that meet the
#'   schedule and target requirements. It neither rounds counts nor adds
#'   combinations. Inspect counts with `summary(design, allocations = pairs)`.
#' @param n_subj_range Candidate participant counts. Use `c(min, max)` for
#'   inclusive bounds. With two lists, `c(24, 47)` allows at most 46 people.
#'   A single value or three or more values are rounded to the nearest valid
#'   multiples and can exceed your budget. For example, 47 can become 48.
#' @param n_item_range Candidate item counts. The same length and rounding
#'   rules apply. With two lists, `c(12, 23)` allows at most 22 items.
#'   Check the actual pairs in `verified` before choosing a design.
#' @param prefer Rule for ranking allocations that pass the search criteria.
#'   * `"balanced"` (default) minimizes the root mean square of the normalized
#'     participant and item counts plus 0.01 times the normalized number of
#'     scheduled trials. Counts are scaled from zero to one over the search
#'     grid. The trial count uses the maximum across scenarios.
#'   * `"fewer_subj"`: Minimizes participant count `N_subj` first, then `N_item`.
#'   * `"fewer_items"`: Minimizes stimulus/item count `N_item` first, then `N_subj`.
#'   * `"fewer_trials"`: Minimizes scheduled total trials (`N_trials_scheduled`).
#'     Ties favor a more balanced allocation of participants and items after
#'     comparing maximum and mean trial counts across scenarios.
#' @param scenarios Optional named list of `"glmmplanr_dgp"` objects (e.g., from
#'   [scenario_dgps()]) for **robust multi-scenario
#'   planning**. The `robust` component compares the design selected across
#'   all scenarios with the one selected for the reference scenario alone.
#'   The differences (`delta_subj`, `delta_item`, `delta_trials`) subtract the
#'   reference design's counts and can be negative. They are missing if
#'   either search has no passing design. If schedules differ by scenario,
#'   `delta_trials` is missing even when both designs pass.
#'   Only the supplied scenarios constrain list balance and bank size. The
#'   search uses their common multiples and the largest required bank minimum.
#'   On `surface`, scheduled and expected trial counts are the respective maxima
#'   across scenarios. See `robust$scenario_evaluations` for individual counts.
#'   Exploratory searches first select a common candidate set. Fresh verification
#'   streams then evaluate every candidate-by-scenario pair before any top-up.
#'   For nonzero effects, the comparison reports the lowest power. For all-zero
#'   effects it reports the highest Type I error rate. With both kinds of effect,
#'   use `as_gt(plan, "robust")` to inspect rates separately.
#' @param standard_scenario Optional name of the reference scenario.
#'   By default the search uses `"standard"` if present. Otherwise it orders
#'   scenarios by absolute probability contrast and takes the middle one
#'   (the lower middle one for an even number of scenarios).
#' @param method Use `"grid"` or `"surrogate_gp"`. The default is grid search
#'   for exact pairs and surrogate search for ranges.
#' @param nsim_final Planned verification simulations per candidate and
#'   scenario (default `1000L`), before any top-up. With early stopping,
#'   some candidates may use fewer attempts. Check `nsim` in `verified`
#'   or in `robust$scenario_evaluations` for a multi-scenario search.
#' @param workers Integer number of parallel workers (default `1L`).
#' @param seed Integer seed (default `20261119L`). Each stage and candidate
#'   uses a separate L'Ecuyer-CMRG stream with one substream per replication.
#' @param verbose Show stage updates and a progress bar for multi-task
#'   simulations (default `TRUE`). Short runs may finish before the bar appears.
#' @param control Control list created by `plan_control(stage = "search")` holding
#'   screening, top-up, multiplicity, early-stopping, sensitivity, and parallel
#'   backend settings (`n_eval_init`, `n_eval_adapt`, `nsim_init`, `nsim_topup`,
#'   `topup_policy`, `mc_adjustment`, `n_verify`, `early_stop`,
#'   `nsim_sensitivity`, `parallel_backend`).
#'
#' @return An S3 object of class `"glmmplanr_result"`. A search candidate must
#'   reach `decision_status == "pass"` in every requested scenario. This checks
#'   the search criterion only. Use [validate_design_point()] with a fresh seed
#'   and prespecified limits before choosing a design.
#'   If `feasible` is false, `optimal` identifies a diagnostic candidate and
#'   `optimal_high_confidence` is `NULL`. The `verified_pareto` table contains
#'   non-dominated pairs that passed the search.
#'   `verified` includes the response-pattern diagnostics of [evaluate_design_point()].
#'   When pooling with a saved plan that omits response-pattern counts,
#'   `pattern_nsim` counts only diagnosed replications.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80),
#'                        prob_se_method = "joint_delta")
#' allocations <- data.frame(n_subj = c(48, 72), n_item = c(24, 16))
#' # Compare exactly these two pairs. Forty studies per pair illustrate the search.
#' plan <- optimize_sample_size(
#'   spec, allocations = allocations, nsim_final = 40L, seed = 417L,
#'   workers = 1L, verbose = FALSE,
#'   control = plan_control(stage = "search", nsim_sensitivity = 0L)
#' )
#' candidates <- as.data.frame(plan)
#' with(candidates, data.frame(n_subj, n_item, power, power_mc_lo, power_mc_hi,
#'                             search_target = decision_status))
#' # A lower bound of at least .80 passes this power target.
#' # Only the 48-by-24 plan fits a cap of 48 learners.
#' # Check false positives and coverage with validate_design_point().
#' @export
optimize_sample_size <- function(
  spec,
  n_subj_range = NULL,
  n_item_range = NULL,
  prefer = c("balanced", "fewer_subj", "fewer_items", "fewer_trials"),
  scenarios = NULL,
  standard_scenario = NULL,
  method = NULL,
  nsim_final = 1000L,
  workers = 1L,
  seed = 20261119L,
  verbose = TRUE,
  control = plan_control(stage = "search"),
  ..., allocations = NULL
) {
  if (...length()) cli::cli_abort("Name {.arg allocations} and remove unused arguments.")
  if (!inherits(control, "glmmplanr_optimize_control")) {
    cli::cli_abort("{.arg control} must be created by {.code plan_control(stage = 'search')}.")
  }
  exact <- !is.null(allocations)
  if (exact && (!is.null(n_subj_range) || !is.null(n_item_range)))
    cli::cli_abort("Supply either {.arg allocations} or ranges, never both.")
  if (!exact && (is.null(n_subj_range) || is.null(n_item_range)))
    cli::cli_abort("Supply both ranges or {.arg allocations}.")
  if (is.null(method)) method <- if (exact) "grid" else "surrogate_gp"
  if (exact && !identical(method, "grid"))
    cli::cli_abort("Use {.code method = 'grid'} for exact pairs.")
  if (uses_box_muller()) {
    return(isolated_seeded_call("optimize_sample_size", environment(), match.call()))
  }
  if (!inherits(spec, "glmmplanr_spec")) {
    cli::cli_abort("{.arg spec} must be a {.cls glmmplanr_spec} object.")
  }
  if (is.null(scenarios)) check_search_target(spec)
  prefer <- match.arg(prefer)
  method <- match.arg(method, c("surrogate_gp", "grid"))
  n_eval_init <- control$n_eval_init
  n_eval_adapt <- control$n_eval_adapt
  nsim_init <- control$nsim_init
  nsim_topup <- control$nsim_topup
  topup_policy <- control$topup_policy
  mc_adjustment <- control$mc_adjustment
  n_verify <- control$n_verify
  early_stop <- control$early_stop
  nsim_sensitivity <- control$nsim_sensitivity
  parallel_backend <- control$parallel_backend
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  nsim_final <- validate_positive_int(nsim_final, "nsim_final", 1L)
  workers <- validate_positive_int(workers, "workers", 1L)
  seed <- validate_integer_seed(seed, "seed")
  if (nsim_topup > 0L && identical(topup_policy, "pooled")) {
    cli::cli_warn(c(
      "Using {.code topup_policy = 'pooled'} combines verification and adaptive top-up replications.",
      "i" = "Data-adaptive pooling invalidates nominal fixed-sample Wilson coverage; use {.code topup_policy = 'independent'} or confirm the final design with {.fn validate_design_point}."
    ))
  }

  # Start persistent mirai daemon pool once across all stages when applicable
  # (including macOS where fork/mclapply can deadlock after CoreText/GCD calls)
  is_macos <- identical(Sys.info()[["sysname"]], "Darwin")
  if (workers > 1L &&
      (parallel_backend == "mirai" ||
       (parallel_backend == "auto" && (.Platform$OS.type != "unix" || is_macos))) &&
      !isTRUE(mirai::daemons_set())) {
    chk <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
    w_pool <- if (nzchar(chk) && chk != "false") min(workers, 2L) else workers
    started_pool <- start_mirai_pool(w_pool)
    if (started_pool) {
      on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)
    }
  }

  candidates <- search_allocations(spec, scenarios, allocations, n_subj_range, n_item_range, prefer)
  grid_df <- candidates$grid
  n_grid_stride <- nrow(grid_df)

  t_start <- proc.time()
  if (isTRUE(verbose)) {
    cli::cli_inform(
      "Starting 2D sample size planning ({n_grid_stride} lattice points, prefer = {.val {prefer}}, workers = {workers})..."
    )
  }

  full_grid_confirm <- identical(method, "grid") || (nrow(grid_df) <= (n_eval_init + n_eval_adapt))
  if (!full_grid_confirm && n_eval_init < 1L) {
    cli::cli_abort(c(
      "{.arg n_eval_init} must be at least 1 when {.code method = 'surrogate_gp'} explores a subset of the candidate lattice ({nrow(grid_df)} candidate designs > {n_eval_init + n_eval_adapt} screening budget).",
      "i" = "Increase {.arg n_eval_init} in {.code plan_control(stage = 'search')} or use {.code method = 'grid'}."
    ))
  }
  run_primary <- function() {
    run_single_spec_search(
      spec = spec,
      grid_df = grid_df,
      n_grid_stride = n_grid_stride,
      prefer = prefer,
      method = method,
      n_eval_init = as.integer(n_eval_init),
      n_eval_adapt = as.integer(n_eval_adapt),
      nsim_init = as.integer(nsim_init),
      nsim_final = as.integer(nsim_final),
      nsim_topup = if (is.null(scenarios)) nsim_topup else 0L,
      topup_policy = topup_policy,
      mc_adjustment = if (is.null(scenarios)) mc_adjustment else "none",
      n_verify = as.integer(n_verify),
      early_stop = early_stop,
      workers = workers,
      parallel_backend = parallel_backend,
      seed = seed,
      stage_offset = 0L,
      verbose = verbose
    )
  }

  robust_info <- NULL
  if (!is.null(scenarios)) {
    robust_info <- run_multi_scenario_analysis(
      base_spec = spec,
      scenarios = scenarios,
      standard_scenario = standard_scenario,
      grid_df = grid_df,
      n_grid_stride = n_grid_stride,
      prefer = prefer,
      method = method,
      n_eval_init = as.integer(n_eval_init),
      n_eval_adapt = as.integer(n_eval_adapt),
      nsim_init = as.integer(nsim_init),
      nsim_final = as.integer(nsim_final),
      nsim_topup = nsim_topup,
      topup_policy = topup_policy,
      mc_adjustment = mc_adjustment,
      n_verify = as.integer(n_verify),
      early_stop = early_stop,
      # Leave this promise unevaluated until all scenario targets have been checked.
      core_res = run_primary(),
      workers = workers,
      parallel_backend = parallel_backend,
      seed = seed,
      verbose = verbose
    )
    optimal <- robust_info$optimal_robust
    feasible <- robust_info$feasible_robust
    optimal_hc <- if (feasible) optimal
    surf <- robust_info$surface
    robust_info$surface <- NULL
    eval_all <- robust_info$scenario_evaluations
    verified_df <- robust_info$verified
    verified_pareto <- extract_2d_pareto(verified_df[verified_df$decision_status == "pass", , drop = FALSE])
  } else {
    core_res <- run_primary()
    optimal <- core_res$optimal
    optimal_hc <- core_res$optimal_high_confidence
    feasible <- core_res$feasible
    surf <- core_res$surface
    eval_all <- core_res$evaluated
    verified_df <- core_res$verified
    verified_pareto <- extract_2d_pareto(verified_df[verified_df$decision_status == "pass", , drop = FALSE])
  }

  sens_scen <- if (!is.null(robust_info) && !is.null(robust_info$specs) &&
                   nzchar(robust_info$toughest_scenario) &&
                   (robust_info$toughest_scenario %in% names(robust_info$specs))) {
    as.character(robust_info$toughest_scenario[1L])
  } else {
    NA_character_
  }
  sens_spec <- if (!is.na(sens_scen)) {
    robust_info$specs[[sens_scen]]
  } else {
    spec
  }

  sens_df <- if (as.integer(nsim_sensitivity) > 0L && has_random_slopes(sens_spec$dgp)) {
    if (verbose) {
      scen_lbl <- if (!is.na(sens_scen)) paste0(" (", sens_scen, ")") else ""
      cli::cli_inform(
        "Computing 3-level random-slope sensitivity analysis at N_subj = {optimal$n_subj}, N_item = {optimal$n_item}{scen_lbl}..."
      )
    }
    opt_orig_id <- grid_df$orig_grid_id[
      grid_df$n_subj == optimal$n_subj & grid_df$n_item == optimal$n_item
    ][1L]
    if (is.na(opt_orig_id)) opt_orig_id <- 1L

    compute_sensitivity_table(
      spec = sens_spec,
      n_subj = optimal$n_subj,
      n_item = optimal$n_item,
      orig_grid_id = opt_orig_id,
      n_grid_stride = n_grid_stride,
      nsim = as.integer(nsim_sensitivity),
      seed = seed,
      workers = workers,
      parallel_backend = parallel_backend,
      verbose = verbose,
      source_scenario = sens_scen
    )
  } else {
    NULL
  }

  pareto_df <- verified_pareto
  n_decisions <- if (!is.null(robust_info)) nrow(robust_info$scenario_evaluations) else nrow(verified_df)
  seq_two_stage <- isTRUE(nsim_topup > 0L && identical(topup_policy, "independent"))
  n_family <- if (is.null(robust_info)) core_res$mc_family_size else n_decisions
  n_mult <- if (identical(mc_adjustment, "bonferroni")) n_family else 1L
  mc_conf_eff <- sequential_topup_conf_level(
    spec$mc_conf_level,
    round_num = 1L,
    n_decisions = n_mult,
    mode = if (seq_two_stage) "two_stage" else "none"
  )
  used_topup_rows <- if (!is.null(robust_info)) {
    ev_chk <- robust_info$scenario_evaluations
    "nsim_topup_used" %in% names(ev_chk) && any(ev_chk$nsim_topup_used > 0L, na.rm = TRUE)
  } else {
    "nsim_topup_used" %in% names(verified_df) && any(verified_df$nsim_topup_used > 0L, na.rm = TRUE)
  }
  adaptive_pooled <- isTRUE(used_topup_rows && identical(topup_policy, "pooled"))
  elapsed_sec <- unname((proc.time() - t_start)[3L])
  if (isTRUE(verbose)) {
    cli::cli_inform(
      "Search target only ({round(elapsed_sec, 2)}s) -> {toupper(optimal$decision_status[1L])} at N_subj = {optimal$n_subj}, N_item = {optimal$n_item}."
    )
  }

  structure(
    list(
      spec = spec,
      prefer = prefer,
      optimal = optimal,
      optimal_high_confidence = optimal_hc,
      decision_status = optimal$decision_status[1L],
      feasible = feasible,
      surface = surf,
      evaluated = eval_all,
      verified = verified_df,
      verified_pareto = verified_pareto,
      pareto_frontier = pareto_df,
      sensitivity = sens_df,
      robust = robust_info,
      search_meta = list(
        method = method,
        prefer = prefer,
        n_subj_grid = candidates$participants,
        n_item_grid = candidates$items,
        allocations = if (exact) grid_df[c("n_subj", "n_item")],
        n_grid_total = nrow(grid_df),
        excluded_max_run = candidates$excluded,
        excluded_target = candidates$excluded_target,
        n_grid_verified = nrow(verified_df),
        n_stage2_decisions = n_decisions,
        mc_family_size = if (identical(mc_adjustment, "bonferroni")) n_family,
        simulation_version = 9L,
        n_grid_stride = n_grid_stride,
        n_eval_init = as.integer(n_eval_init),
        n_eval_adapt = as.integer(n_eval_adapt),
        nsim_init = as.integer(nsim_init),
        nsim_final = as.integer(nsim_final),
        nsim_sensitivity = as.integer(nsim_sensitivity),
        sensitivity_scenario = if (!is.null(sens_df)) sens_scen else NA_character_,
        nsim_topup = nsim_topup,
        topup_policy = topup_policy,
        topup_rounds = if (isTRUE(used_topup_rows)) 1L else 0L,
        sequential_topup_adjusted = seq_two_stage,
        topup_mc_conf_level = if (isTRUE(used_topup_rows)) mc_conf_eff else NA_real_,
        adaptive_pooled = adaptive_pooled,
        mc_adjustment = mc_adjustment,
        mc_conf_level_effective = mc_conf_eff,
        early_stop = early_stop,
        workers = workers,
        seed = seed,
        elapsed_sec = elapsed_sec
      )
    ),
    class = "glmmplanr_result"
  )
}

#' Change the Allocation Preference Without Repeating Simulations
#'
#' The saved target must still be valid in every evaluated scenario.
#' Revise incompatible targets and rerun [optimize_sample_size()] first.
#'
#' Use `update(object, action = "rerank", prefer = ...)` to rank saved
#' candidates by a different rule (`"balanced"`, `"fewer_subj"`, `"fewer_items"`,
#' or `"fewer_trials"`). If no candidate passed, `feasible` stays false and
#' `optimal` remains a diagnostic candidate. Changing the preference cannot
#' resolve an indeterminate search or verify a new allocation.
#'
#' @param object The saved result from [optimize_sample_size()].
#' @param prefer Required. Choose one preference rule.
#' @param verbose Logical; notify if stored random-slope sensitivity table is
#'   cleared because the selected candidate changed (default `FALSE`).
#' @return Updated `"glmmplanr_result"` object.
#' @examples
#' # Reuse the two allocations from the vocabulary study.
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' reordered <- update(plan, action = "rerank", prefer = "fewer_items", verbose = FALSE)
#' reordered$optimal[c("n_subj", "n_item", "decision_status")]
#' @keywords internal
#' @usage NULL
#' @section Select a different candidate:
#' ```r
#' update(plan, action = "rerank", prefer = "fewer_items", verbose = FALSE)
#' ```
switch_preference <- function(
  result,
  prefer = c("balanced", "fewer_subj", "fewer_items", "fewer_trials"),
  verbose = FALSE
) {
  if (!inherits(result, "glmmplanr_result")) {
    cli::cli_abort("{.arg result} must be a {.cls glmmplanr_result} object.")
  }
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  check_compatible_saved_plan(result, rerank = TRUE)
  prefer <- match.arg(prefer)

  result$prefer <- prefer
  result$search_meta$prefer <- prefer
  result$surface$preference_score <- compute_preference_score(result$surface, prefer = prefer)

  if (!is.null(result$robust)) {
    rc <- result$robust
    ev <- attach_grid_meta(rc$scenario_evaluations, result$surface)
    ranked <- rank_scenarios(
      ev, rc$standard_scenario, rc$toughest_scenario, result$spec,
      prefer = prefer, scen_specs = rc$specs
    )
    ranked$specs <- rc$specs
    ranked$exploratory_evaluations <- rc$exploratory_evaluations
    result$robust <- ranked
    result$verified <- ranked$verified
  } else {
    result$verified <- attach_grid_meta(result$verified, result$surface)
  }
  if (!is.null(result$evaluated) && nrow(result$evaluated) > 0L) {
    result$evaluated <- attach_grid_meta(result$evaluated, result$surface)
  }

  sel <- select_recommended_from_verified(result$verified, result$spec, prefer = prefer)
  result$optimal <- sel$optimal
  result$optimal_high_confidence <- sel$optimal_high_confidence
  result$decision_status <- sel$optimal$decision_status[1L]
  result$feasible <- sel$feasible
  confirmed <- (result$verified$decision_status == "pass")
  result$verified_pareto <- extract_2d_pareto(result$verified[confirmed, , drop = FALSE])
  result$pareto_frontier <- result$verified_pareto
  if (!is.null(result$sensitivity)) {
    opt_scen <- if (!is.null(result$robust) && !is.null(sel$optimal$scenario) &&
                    length(sel$optimal$scenario) > 0L) {
      as.character(sel$optimal$scenario[1L])
    } else {
      NA_character_
    }
    sens_src <- attr(result$sensitivity, "source_scenario")
    if ((is.null(sens_src) || !length(sens_src)) && "source_scenario" %in% names(result$sensitivity)) {
      sens_src <- as.character(result$sensitivity$source_scenario[1L])
    }
    if ((is.null(sens_src) || !length(sens_src)) && !is.null(result$search_meta$sensitivity_scenario)) {
      sens_src <- as.character(result$search_meta$sensitivity_scenario[1L])
    }
    coord_changed <- any(
      result$sensitivity$n_subj != sel$optimal$n_subj |
        result$sensitivity$n_item != sel$optimal$n_item
    )
    scen_changed <- !is.na(opt_scen) && (
      is.null(sens_src) || length(sens_src) == 0L || is.na(sens_src[1L]) ||
        !identical(as.character(sens_src[1L]), opt_scen)
    )
    if (coord_changed || scen_changed) {
      if (isTRUE(verbose)) {
        scen_msg <- if (scen_changed) paste0(" (scenario = ", opt_scen, ")") else ""
        cli::cli_inform(
          "Cleared stored random-slope sensitivity table because selected design moved to ({sel$optimal$n_subj}, {sel$optimal$n_item}){scen_msg}."
        )
      }
      result$sensitivity <- NULL
      result$search_meta$sensitivity_scenario <- NA_character_
    }
  }
  result
}

lookup_pref_score <- function(df_sub, grid_df) {
  m <- match(paste(df_sub$n_subj, df_sub$n_item), paste(grid_df$n_subj, grid_df$n_item))
  grid_df$preference_score[m]
}

attach_grid_meta <- function(df_sub, grid_df) {
  df_sub$preference_score <- lookup_pref_score(df_sub, grid_df)
  df_sub
}

sequential_topup_conf_level <- function(
  base_conf,
  round_num = 1L,
  n_decisions = 1L,
  mode = c("two_stage", "geometric", "none")
) {
  mode <- match.arg(mode)
  alpha <- 1.0 - base_conf
  m <- max(1L, as.integer(n_decisions))
  denom <- switch(
    mode,
    none = as.numeric(m),
    two_stage = 2.0 * as.numeric(m),
    geometric = as.numeric(m) * (2.0^(max(1L, as.integer(round_num)) + 1L))
  )
  conf <- 1.0 - alpha / denom
  min(1.0 - 1e-12, max(base_conf, conf))
}

reclassify_verified_mc <- function(df, spec, conf_level) {
  if (is.null(df) || nrow(df) == 0L || !is.finite(conf_level)) return(df)
  for (i in seq_len(nrow(df))) {
    if (is.na(df$decision_status[i])) next
    n_tot <- df$nsim[i]
    n_val <- df$n_valid[i]
    denom <- if (spec$failure_policy == "effective") n_tot else n_val
    valid_gate_ok <- if (spec$failure_policy == "effective") TRUE else ((n_val / n_tot) >= spec$min_valid_rate)

    k_sig <- if (is.finite(df$effective_power[i])) min(denom, round(df$effective_power[i] * n_tot)) else NA_integer_
    mc_pow <- wilson_mc_ci(k_sig, denom, conf_level = conf_level)
    df$power_mc_lo[i] <- unname(mc_pow["lo"])
    df$power_mc_hi[i] <- unname(mc_pow["hi"])

    mc_aipe <- c(lo = NA_real_, hi = NA_real_)
    if (!is.null(spec$ci_width) && "effective_aipe_prob" %in% names(df) && is.finite(df$effective_aipe_prob[i])) {
      k_aipe <- min(denom, round(df$effective_aipe_prob[i] * n_tot))
      mc_aipe <- wilson_mc_ci(k_aipe, denom, conf_level = conf_level)
      df$aipe_mc_lo[i] <- unname(mc_aipe["lo"])
      df$aipe_mc_hi[i] <- unname(mc_aipe["hi"])
    }

    mc_joint <- c(lo = NA_real_, hi = NA_real_)
    if (!is.null(spec$ci_width) && "k_joint" %in% names(df) && is.finite(df$k_joint[i])) {
      mc_joint <- wilson_mc_ci(min(denom, df$k_joint[i]), denom, conf_level = conf_level)
      df$joint_mc_lo[i] <- unname(mc_joint["lo"])
      df$joint_mc_hi[i] <- unname(mc_joint["hi"])
    }

    k_rope <- if ("effective_rope_prob" %in% names(df) && is.finite(df$effective_rope_prob[i])) {
      min(denom, round(df$effective_rope_prob[i] * n_tot))
    } else {
      NA_integer_
    }
    mc_rope <- wilson_mc_ci(k_rope, denom, conf_level = conf_level)
    if ("rope_mc_lo" %in% names(df)) {
      df$rope_mc_lo[i] <- unname(mc_rope["lo"])
      df$rope_mc_hi[i] <- unname(mc_rope["hi"])
    }

    df$decision_status[i] <- compute_decision_status(
      spec = spec,
      valid_gate_ok = valid_gate_ok,
      mc_pow = mc_pow,
      mc_aipe = mc_aipe,
      mc_rope = mc_rope,
      mc_joint = mc_joint
    )
  }
  df$mc_conf_level_used <- rep(conf_level, nrow(df))
  df
}

#' Core Single-Specification Search + Pareto Verification + Top-Up Helper
#' @noRd
run_single_spec_search <- function(
  spec,
  grid_df,
  n_grid_stride,
  prefer,
  method,
  n_eval_init,
  n_eval_adapt,
  nsim_init,
  nsim_final,
  nsim_topup,
  topup_policy = "independent",
  mc_adjustment = "none",
  n_verify,
  early_stop = FALSE,
  workers,
  parallel_backend,
  seed,
  stage_offset = 0L,
  verbose = TRUE
) {
  des <- spec$dgp$design
  n_grid <- nrow(grid_df)

  slot_s1 <- stage_offset + 1L
  slot_s2 <- stage_offset + 2L
  slot_topup <- stage_offset + 3L

  point_base_s1 <- allocate_stage_point_streams(
    seed, stage_slot = slot_s1, grid_ids = grid_df$orig_grid_id, stride = n_grid_stride
  )
  point_base_s2 <- allocate_stage_point_streams(
    seed, stage_slot = slot_s2, grid_ids = grid_df$orig_grid_id, stride = n_grid_stride
  )
  point_base_topup <- if (nsim_topup > 0L) {
    allocate_stage_point_streams(
      seed, stage_slot = slot_topup, grid_ids = grid_df$orig_grid_id, stride = n_grid_stride
    )
  } else {
    NULL
  }

  attach_pref <- function(df_in) {
    attach_grid_meta(df_in, grid_df)
  }

  seq_two_stage <- isTRUE(nsim_topup > 0L && identical(topup_policy, "independent"))
  verification_spec <- function(n_family) {
    sp <- spec
    if (seq_two_stage || identical(mc_adjustment, "bonferroni")) {
      sp$mc_conf_level <- sequential_topup_conf_level(spec$mc_conf_level,
        n_decisions = if (identical(mc_adjustment, "bonferroni")) n_family else 1L,
        mode = if (seq_two_stage) "two_stage" else "none")
    }
    sp
  }

  if (method == "grid" || n_grid <= (n_eval_init + n_eval_adapt)) {
    n_family <- n_grid
    sp_verify <- verification_spec(n_family)
    if (verbose) {
      cli::cli_inform(
        "Evaluating full balanced grid ({n_grid} points, multiples of {des$k_subj} x {des$k_item}) with nsim = {nsim_final}..."
      )
    }
    s2_out <- evaluate_grid_batch(
      spec = sp_verify,
      grid_sub = grid_df,
      point_bases = point_base_s2,
      nsim = nsim_final,
      engine_use = spec$engine,
      fast_stage = FALSE,
      workers = workers,
      parallel_backend = parallel_backend,
      keep_raw = (nsim_topup > 0L),
      allow_curtail = early_stop,
      stage_label = "Grid Verification",
      verbose = verbose
    )
    verified_df <- attach_pref(s2_out$summary)
    verified_df$stage <- "grid_final"
    verified_raw <- s2_out$raw
    verified_df <- reclassify_verified_mc(verified_df, spec, sp_verify$mc_conf_level)

    if (nsim_topup > 0L) {
      verified_df <- apply_indeterminate_topup(
        verified_df = verified_df,
        verified_raw = verified_raw,
        grid_df = grid_df,
        point_base_topup = point_base_topup,
        spec = sp_verify,
        nsim_topup = nsim_topup,
        topup_policy = topup_policy,
        workers = workers,
        parallel_backend = parallel_backend,
        verbose = verbose
      )
    }
    verified_df <- reclassify_verified_mc(verified_df, spec, sp_verify$mc_conf_level)
    eval_all <- verified_df
    surf <- build_surrogate_surface(grid_df, eval_all, spec, prefer = prefer)
  } else {
    if (n_eval_init < 1L) {
      cli::cli_abort(c(
        "{.arg n_eval_init} must be at least 1 when {.code method = 'surrogate_gp'} explores a subset of the candidate lattice ({n_grid} candidate designs > {n_eval_init + n_eval_adapt} screening budget).",
        "i" = "Increase {.arg n_eval_init} in {.code plan_control(stage = 'search')} or use {.code method = 'grid'}."
      ))
    }
    init_idx <- select_initial_lhs_points(grid_df, n_init = n_eval_init, seed = seed)
    if (verbose) {
      cli::cli_inform(
        "Screening {length(init_idx)} of {n_grid} designs ({nsim_init} simulations per design, engine = {.val {spec$stage1_engine}})..."
      )
    }
    eval_s1 <- evaluate_grid_batch(
      spec = spec,
      grid_sub = grid_df[init_idx, , drop = FALSE],
      point_bases = point_base_s1[init_idx],
      nsim = nsim_init,
      engine_use = spec$stage1_engine,
      fast_stage = TRUE,
      workers = workers,
      parallel_backend = parallel_backend,
      stage_label = "Initial screening",
      verbose = verbose
    )$summary
    eval_s1 <- attach_pref(eval_s1)
    eval_s1$stage <- "surrogate_init"
    evaluated_mask <- rep(FALSE, n_grid)
    evaluated_mask[init_idx] <- TRUE

    n_adapt_rem <- min(n_eval_adapt, sum(!evaluated_mask))
    batch_sz <- max(1L, min(2L, n_adapt_rem))
    if (n_adapt_rem > 0L && verbose) {
      cli::cli_inform(
        "Screening {n_adapt_rem} more designs near the target..."
      )
    }
    adapt_done <- 0L
    adapt_total <- n_adapt_rem
    while (n_adapt_rem > 0L && any(!evaluated_mask)) {
      cur_k <- min(batch_sz, n_adapt_rem, sum(!evaluated_mask))
      surf_tmp <- build_surrogate_surface(grid_df, eval_s1, spec, evaluated_mask, prefer = prefer)
      next_idx <- select_diverse_top_acq(surf_tmp, cur_k, evaluated_mask)
      if (length(next_idx) == 0L) break

      batch_res <- evaluate_grid_batch(
        spec = spec,
        grid_sub = grid_df[next_idx, , drop = FALSE],
        point_bases = point_base_s1[next_idx],
        nsim = nsim_init,
        engine_use = spec$stage1_engine,
        fast_stage = TRUE,
        workers = workers,
        parallel_backend = parallel_backend,
        stage_label = sprintf("Adaptive screening (%d/%d designs)", adapt_done + length(next_idx), adapt_total),
        verbose = verbose
      )$summary
      batch_res <- attach_pref(batch_res)
      batch_res$stage <- "surrogate_adapt"
      eval_s1 <- rbind(eval_s1, batch_res)
      evaluated_mask[next_idx] <- TRUE
      adapt_done <- adapt_done + length(next_idx)
      n_adapt_rem <- n_adapt_rem - length(next_idx)
    }

    surf_s1 <- build_surrogate_surface(grid_df, eval_s1, spec, evaluated_mask, prefer = prefer)
    verify_idx <- select_stage2_candidates(surf_s1, spec, prefer = prefer, n_verify = n_verify)
    # Reserve both follow-up steps before looking at any verification outcome.
    n_backup <- 2L
    n_family <- min(n_grid, length(verify_idx) + n_backup + 1L)
    sp_verify <- verification_spec(n_family)

    if (verbose) {
      cli::cli_inform(
        "Verifying {length(verify_idx)} Pareto-frontier candidate design(s) with nsim_final = {nsim_final} (engine = {.val {spec$engine}})..."
      )
    }
    s2_out <- evaluate_grid_batch(
      spec = sp_verify,
      grid_sub = grid_df[verify_idx, , drop = FALSE],
      point_bases = point_base_s2[verify_idx],
      nsim = nsim_final,
      engine_use = spec$engine,
      fast_stage = FALSE,
      workers = workers,
      parallel_backend = parallel_backend,
      keep_raw = (nsim_topup > 0L),
      allow_curtail = early_stop,
      stage_label = "Verification",
      verbose = verbose
    )
    verified_df <- attach_pref(s2_out$summary)
    verified_df$stage <- "final_verified"
    verified_raw <- s2_out$raw
    verified_df <- reclassify_verified_mc(verified_df, spec, sp_verify$mc_conf_level)

    if (!any(verified_df$decision_status == "pass")) {
      # Refit GP surface incorporating Stage-2 evaluations so systematic
      # Stage-1 vs Stage-2 estimator shifts are corrected before step-up selection.
      s1_k0 <- !(paste(eval_s1$n_subj, eval_s1$n_item) %in%
                   paste(verified_df$n_subj, verified_df$n_item))
      eval_refit <- align_and_bind_rows(list(eval_s1[s1_k0, , drop = FALSE], verified_df))
      surf_refit <- build_surrogate_surface(grid_df, eval_refit, spec, prefer = prefer)
      gp_feas_idx <- which(surf_refit$pred_criterion_met &
        !(paste(surf_refit$n_subj, surf_refit$n_item) %in% paste(verified_df$n_subj, verified_df$n_item)))
      if (length(gp_feas_idx) > 0L) {
        ord_bk <- preference_order(surf_refit[gp_feas_idx, , drop = FALSE], prefer = prefer)
        best_backup <- gp_feas_idx[ord_bk[seq_len(min(n_backup, length(gp_feas_idx)))]]
        ex_out <- evaluate_grid_batch(
          spec = sp_verify,
          grid_sub = grid_df[best_backup, , drop = FALSE],
          point_bases = point_base_s2[best_backup],
          nsim = nsim_final,
          engine_use = spec$engine,
          fast_stage = FALSE,
          workers = workers,
          parallel_backend = parallel_backend,
          keep_raw = (nsim_topup > 0L),
          allow_curtail = early_stop,
          stage_label = "Checking alternative designs",
          verbose = verbose
        )
        ex_df <- attach_pref(ex_out$summary)
        ex_df$stage <- "final_verified_stepup"
        verified_df <- rbind(verified_df, ex_df)
        if (nsim_topup > 0L) verified_raw <- c(verified_raw, ex_out$raw)
      }
    }

    if (!any(verified_df$decision_status == "pass")) {
      max_idx <- which.max(grid_df$n_subj * 1e5 + grid_df$n_item)
      already_max <- any(verified_df$n_subj == grid_df$n_subj[max_idx] &
                           verified_df$n_item == grid_df$n_item[max_idx])
      if (!already_max) {
        cn_out <- evaluate_grid_batch(
          spec = sp_verify,
          grid_sub = grid_df[max_idx, , drop = FALSE],
          point_bases = point_base_s2[max_idx],
          nsim = nsim_final,
          engine_use = spec$engine,
          fast_stage = FALSE,
          workers = workers,
          parallel_backend = parallel_backend,
          keep_raw = (nsim_topup > 0L),
          stage_label = "Checking the largest design",
          verbose = verbose
        )
        cn_df <- attach_pref(cn_out$summary)
        cn_df$stage <- "final_verified_ceiling"
        verified_df <- rbind(verified_df, cn_df)
        if (nsim_topup > 0L) verified_raw <- c(verified_raw, cn_out$raw)
      }
    }

    if (nsim_topup > 0L) {
      verified_df <- apply_indeterminate_topup(
        verified_df = verified_df,
        verified_raw = verified_raw,
        grid_df = grid_df,
        point_base_topup = point_base_topup,
        spec = sp_verify,
        nsim_topup = nsim_topup,
        topup_policy = topup_policy,
        workers = workers,
        parallel_backend = parallel_backend,
        verbose = verbose
      )
    }

    verified_df <- reclassify_verified_mc(verified_df, spec, sp_verify$mc_conf_level)

    s1_keep <- !(paste(eval_s1$n_subj, eval_s1$n_item) %in%
                   paste(verified_df$n_subj, verified_df$n_item))
    for (cn in setdiff(names(verified_df), names(eval_s1))) eval_s1[[cn]] <- NA
    for (cn in setdiff(names(eval_s1), names(verified_df))) verified_df[[cn]] <- NA
    eval_s1 <- eval_s1[, names(verified_df), drop = FALSE]

    eval_for_gp <- rbind(eval_s1[s1_keep, , drop = FALSE], verified_df)
    eval_all <- rbind(eval_s1, verified_df)
    surf <- build_surrogate_surface(grid_df, eval_for_gp, spec, prefer = prefer)
  }

  sel <- select_recommended_from_verified(verified_df, spec, prefer = prefer)

  list(
    optimal = sel$optimal,
    optimal_high_confidence = sel$optimal_high_confidence,
    feasible = sel$feasible,
    surface = surf,
    evaluated = eval_all,
    mc_family_size = n_family,
    verified = verified_df
  )
}

select_recommended_from_verified <- function(verified_df, spec, prefer = NULL) {
  passed <- which(verified_df$decision_status == "pass")
  pending <- which(verified_df$decision_status == "indeterminate")

  if (length(passed) || length(pending)) {
    rows <- if (length(passed)) passed else pending
    sub_df <- verified_df[rows, , drop = FALSE]
    ord <- preference_order(
      sub_df,
      prefer = prefer,
      tie1 = -ifelse(is.na(sub_df$power), 0.0, sub_df$power),
      tie2 = sub_df$ci_width_mean
    )
    best <- rows[ord[1L]]
  } else {
    att <- attainment_score(verified_df, spec)
    sub_ord <- preference_order(verified_df, prefer = prefer)
    rk_pref <- integer(nrow(verified_df))
    rk_pref[sub_ord] <- seq_along(sub_ord)
    best <- order(-att, rk_pref)[1L]
  }
  candidate <- verified_df[best, , drop = FALSE]
  rownames(candidate) <- NULL

  list(
    optimal = candidate,
    optimal_high_confidence = if (length(passed)) candidate,
    feasible = length(passed) > 0L
  )
}

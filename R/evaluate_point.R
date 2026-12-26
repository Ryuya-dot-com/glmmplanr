#' Estimate Performance for One Combination of Participants and Items
#'
#' How often would one allocation detect the planned effect? This evaluates
#' one generating condition. For a separate false-positive check and an
#' overall decision, use [validate_design_point()].
#'
#' @details
#' Simulate `nsim` studies at fixed participant and item counts. Compare
#' rates based on all attempts (`effective_*`) with those based on valid
#' fits (`conditional_*`). Inspect estimation failures and Monte Carlo
#' intervals before interpreting power or precision. For separate checks
#' under the planned effect and the null, see [validate_design_point()].
#' @param spec A `"glmmplanr_spec"` object.
#' @param n_subj Number of subjects.
#' @param n_item Number of items.
#' @param nsim Number of Monte Carlo replications.
#' @param engine_use Estimation backend to execute (`spec$stage1_engine` or
#'   `spec$engine`).
#' @param fast_stage Use the screening settings for faster approximate fits
#'   where supported. Leave `FALSE` for final verification.
#' @param stream_seeds Integer master seed or list of independent seven-integer
#'   L'Ecuyer-CMRG states. Duplicate states among the first `nsim` entries are
#'   rejected. Distinct user-supplied states need not be independent.
#' @param data_fn Optional custom data-generating function `function(schedule, spec)`
#'   returning a trial `data.frame` (starting from `schedule$trials` or
#'   [simulate.glmmplanr_dgp()] with binary `y`, `subj_id`, `item_id`, and `cell_id`)
#'   for evaluating structural misspecification such as ability-dependent
#'   dropout, item-specific guessing, or non-normal random effects. Default
#'   `NULL` uses the model in `spec$dgp`.
#'   IDs must be positive integers within the scheduled subject, item and cell
#'   ranges. Rows may be omitted or reordered. Extra occurrences of a subject,
#'   item and cell combination trigger a warning on the first affected
#'   replication per condition. All rows are fitted. Check for duplicate
#'   responses before interpreting precision or detection rates.
#'   For testlet designs, omitted `testlet_id` values are recovered from
#'   the scheduled item-to-passage mapping; supplied `testlet_id` or `testlet`
#'   columns must agree with that mapping.
#' @param verbose If `TRUE`, show completed replications and estimated time
#'   remaining. Parallel runs update after groups of replications return.
#'   A long model fit or bootstrap can delay the next update. Progress
#'   within a checkpoint block is saved only when the block is complete.
#' @param workers Positive integer. By default one process runs the
#'   replications in order. For built-in simulations with `bayes_laplace`,
#'   `cpp_laplace`, `lme4` or `lme4_fast`, set `workers = 2L` to split
#'   replications across two local R processes using mirai. Each needs
#'   memory for its own study and model. Short runs can take longer.
#'   Use one worker for a custom generator, other engines or an outer
#'   parallel loop. Replication seeds and checkpoint blocks are independent
#'   of the worker count.
#' @param checkpoint Optional directory for a single run. By default no
#'   files are written. With the built-in data generator and `bayes_laplace`
#'   or `cpp_laplace`, completed groups of 25 simulations and the final
#'   partial group are saved. Rerun the same call with the same directory
#'   to resume. Use a new directory for each independent run. Only read
#'   your own trusted checkpoints. Keep the same R and package build.
#' @param keep_estimates If TRUE, retain each target estimate, standard
#'   error, validity, initial and final status, singularity, numerical
#'   boundary and action taken in the `estimates` attribute. Fixed-design
#'   validation stores these by condition in its settings for [compare_alpha()].
#' @param true_target Optional finite numeric scalar (or `NA`) on `spec$scale`
#'   giving the true target effect when `data_fn` modifies the data-generating
#'   process. When `data_fn` is supplied and `true_target` is `NULL`,
#'   truth-dependent diagnostics (`coverage`, `prob_coverage`, `bias`, `rmse`,
#'   `type_m_error`, `type_s_error`, and `prob_diff_true_pp`) are returned as
#'   `NA_real_` rather than evaluated against `spec$true_effect_target`.
#' @return A single-row `data.frame` summarizing all evaluation and diagnostic
#'   layers. `power` is the rate at which the target interval excludes zero
#'   in either direction. By default failed fits count as non-detections.
#'   With a conditional failure policy the denominator is `n_valid`.
#'   At a true effect of zero, the rate estimates Type I error. For a custom
#'   generator with unknown truth it describes detection only. In both cases
#'   `criterion_met` and `decision_status` are missing for power, both and
#'   joint criteria.
#'
#'   `criterion_met` checks the estimated rates. `decision_status` checks
#'   their Wilson bounds. Both apply the validity requirement for conditional
#'   rates. A point estimate can meet the target while its interval still
#'   straddles the threshold. Coverage, bias and RMSE use valid fits.
#'   For a known nonzero effect, `type_m_error` is the mean ratio of absolute
#'   estimated to absolute true effect among detections. `type_s_error` is
#'   the fraction of detections with the wrong sign.
#'   `singular_rate` uses the initially converged ML fits with known
#'   singularity (`n_initial_ml`). `n_boundary` counts joint native ML
#'   solutions with a minimum eigenvalue at most 1e-8 times the largest
#'   after accounting for the numerical floor, among `n_boundary_checked`.
#'   `n_final_singular` counts singularities among `n_final_ml` assessable
#'   final ML fits. Regularized refits leave that denominator. `n_refit`
#'   counts policy refits. `n_stan_retry` and `n_stan_valid` count Stan
#'   recovery attempts and valid recoveries, respectively.
#'   `effective_logit_power` is the fraction of all attempts with a
#'   significant conditional coefficient. Error counts are in the
#'   `error_summary` attribute. For any probability target without a usable
#'   zero null, detection and joint attainment are missing. Width attainment
#'   remains available with a width limit, and coverage with known truth.
#'   `pattern_nsim` and `pattern_n_invalid` count diagnosed replications and
#'   invalid target fits. For each subject/item pattern (all correct, all
#'   incorrect, unobserved), `n_rep_*` counts replications with any such unit
#'   and `n_invalid_*` counts those with an invalid target fit. `max_obs_*`
#'   gives the largest observed response count for an all-correct or
#'   all-incorrect unit (0 if absent). See [response_patterns()] for unit counts.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80),
#'                        prob_se_method = "joint_delta")
#' result <- evaluate_design_point(spec, n_subj = 48, n_item = 24,
#'                                 nsim = 40L, stream_seeds = 417L)
#' result[c("nsim", "n_valid", "power", "power_mc_lo", "power_mc_hi",
#'          "criterion_met", "decision_status")]
#' # The interval describes uncertainty in simulated power. It is not
#' # an interval for the 10-point gain itself.
#' @export
evaluate_design_point <- function(
  spec,
  n_subj,
  n_item,
  nsim = 100L,
  engine_use = spec$engine,
  fast_stage = FALSE,
  stream_seeds = 1L,
  data_fn = NULL,
  verbose = FALSE,
  true_target = NULL,
  keep_estimates = FALSE,
  checkpoint = NULL,
  workers = 1L
) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("evaluate_design_point", environment(), match.call()))
  }
  if (!inherits(spec, "glmmplanr_spec")) {
    cli::cli_abort("{.arg spec} must be a {.cls glmmplanr_spec} object.")
  }
  check_stored_target(spec)
  if (!is.null(data_fn) && !is.function(data_fn)) {
    cli::cli_abort("{.arg data_fn} must be NULL or a function of {.code (schedule, spec)}.")
  }
  if (!rlang::is_bool(fast_stage)) cli::cli_abort("{.arg fast_stage} must be TRUE or FALSE.")
  if (!rlang::is_bool(keep_estimates)) cli::cli_abort("keep_estimates must be TRUE or FALSE.")
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  n_subj <- validate_positive_int(n_subj, "n_subj", 1L)
  n_item <- validate_positive_int(n_item, "n_item", 1L)
  nsim <- validate_positive_int(nsim, "nsim", 1L)
  workers <- point_workers(workers, nsim, engine_use, data_fn)
  if (!is.list(stream_seeds)) {
    stream_seeds <- validate_integer_seed(stream_seeds, "stream_seeds")
    base_st <- allocate_stage_point_streams(stream_seeds, stage_slot = 1L, grid_ids = 1L, stride = 1L)
    stream_seeds <- derive_rep_substreams(base_st[[1L]], nsim = nsim, offset = 0L)
  } else {
    if (length(stream_seeds) < nsim) {
      cli::cli_abort("{.arg stream_seeds} list must contain at least {.arg nsim} substream seeds.")
    }
    # R versions with binom.kind encode the binomial generator in the hundred-thousands place.
    kinds <- c(7L, 107L, 207L, 407L, 507L)
    kinds <- c(kinds, kinds + 10000L)
    if ("binom.kind" %in% names(formals(base::RNGkind))) {
      kinds <- c(kinds, kinds + 100000L)
    }
    # Signed R integers encode unsigned states modulo 2^32 - 209 and 2^32 - 22853.
    states <- lapply(stream_seeds[seq_len(nsim)], function(s) {
      if (!is.integer(s) || length(s) != 7L || anyNA(s) || !is.null(dim(s)) ||
          !s[1L] %in% kinds || all(s[2:4] == 0L) || all(s[5:7] == 0L) ||
          any(s[2:4] < 0L & s[2:4] >= -209L) || any(s[5:7] < 0L & s[5:7] >= -22853L)) {
        cli::cli_abort("Each entry of {.arg stream_seeds} must be a valid seven-integer L'Ecuyer-CMRG state.")
      }
      as.integer(s)[-1L]
    })
    if (anyDuplicated(states)) {
      cli::cli_abort("Duplicate RNG states in {.arg stream_seeds}. Use independent substreams or a single integer seed.")
    }
  }
  true_override <- NULL
  if (!is.null(true_target)) {
    if (is.null(data_fn)) {
      cli::cli_abort(
        "{.arg true_target} can only be supplied with a custom {.arg data_fn}; built-in simulations use the calibrated truth in {.arg spec}."
      )
    }
    if ((!is.numeric(true_target) && !identical(true_target, NA)) ||
        !is.null(dim(true_target)) || length(true_target) != 1L ||
        (is.numeric(true_target) && !is.na(true_target) && !is.finite(true_target))) {
      cli::cli_abort("{.arg true_target} must be NULL, NA, or a single finite number on the {.val {spec$scale}} scale.")
    }
    true_override <- list(target = as.numeric(true_target))
  } else if (!is.null(data_fn)) {
    true_override <- list(target = NA_real_)
  }

  schedule <- generate_design_schedule(spec$dgp$design, n_subj = n_subj, n_item = n_item)
  if (is.null(data_fn) && schedule$identifiable && !is.null(spec$dgp$trial_process))
    spec <- schedule_target(spec, schedule)
  check_trials <- if (!is.null(data_fn)) custom_trial_check(schedule$trials)
  re_primary <- if (fast_stage && !is.null(spec$stage1_re)) spec$stage1_re else spec$analysis_re
  cpp_cache <- if (workers == 1L && is.null(data_fn) && engine_use %in% c("cpp_laplace", "bayes_laplace")) {
    prepare_cpp_schedule_cache(spec, schedule)
  } else {
    NULL
  }

  do_compare <- (spec$on_singular == "flag_and_compare") && (re_primary == "maximal")
  pb_id <- if (isTRUE(verbose) && nsim >= 2L) {
    cli::cli_progress_bar(
      format = "Simulating ({n_subj}x{n_item}) {cli::pb_bar} {cli::pb_current}/{cli::pb_total} [{cli::pb_percent} | ETA: {cli::pb_eta}]",
      total = nsim,
      clear = FALSE
    )
  } else {
    NULL
  }
  progress <- if (!is.null(pb_id)) function(done) cli::cli_progress_update(id = pb_id, set = done)

  simulate_one <- function(b) {
    with_rng_stream(
      stream_seeds[[b]],
      execute_single_replication(
        spec = spec,
        schedule = schedule,
        cpp_cache = cpp_cache,
        engine_use = engine_use,
        re_primary = re_primary,
        fast_stage = fast_stage,
        do_compare = do_compare,
        data_fn = data_fn, check_trials = check_trials
      )
    )
  }
  key <- if (!is.null(checkpoint)) {
    open_checkpoint(checkpoint, spec, data_fn, engine_use,
      list("point", n_subj, n_item, nsim, engine_use, fast_stage, stream_seeds[seq_len(nsim)]))
  }
  # A worker constructs its own workspace. Never serialize an external pointer.
  simulate_batch <- function(indices) {
    if (workers == 1L) return(lapply(indices, function(i) point_row(simulate_one(i))))
    groups <- split_indices(length(indices), min(length(indices), workers))
    jobs <- lapply(groups, function(group) list(
      spec = spec, n_subj = n_subj, n_item = n_item, engine = engine_use,
      re = re_primary, fast = fast_stage, compare = do_compare,
      streams = stream_seeds[indices[group]]
    ))
    parts <- run_parallel_tasks(jobs, simulate_point_group, workers, "mirai",
                                require_workers = TRUE)
    do.call(c, unname(parts))
  }
  simulate_block <- function(indices) {
    if (is.null(progress)) return(simulate_batch(indices))
    point_progress_batches(indices, workers, simulate_batch, progress)
  }
  # Use the same block boundaries when a run resumes with a different pool.
  size <- if (!is.null(checkpoint)) 25L else if (workers == 1L) 1L else 25 * workers
  if (workers > 1L && start_point_pool(workers))
    on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)
  read_replication <- if (workers == 1L && is.null(checkpoint)) {
    simulate_one
  } else {
    point_block_reader(nsim, size, simulate_block, checkpoint, key, verbose)
  }
  data <- collect_replications(nsim, do_compare, read_replication, progress, size)
  r <- data$record
  out <- summarize_record(r, spec, schedule$n_subj, schedule$n_item, engine_use, true_override)
  out <- append_reduced_metrics(out, r, spec, schedule$n_subj, schedule$n_item, engine_use, true_override)
  out[pattern_columns] <- as.list(data$patterns)
  if (keep_estimates) {
    mult <- if (spec$scale == "pp") 100 else 1
    attr(out, "estimates") <- data.frame(
      estimate = if (spec$scale == "logit") r$est else mult * r$prob_est,
      std_error = if (spec$scale == "logit") r$se else mult * r$prob_se,
      valid = valid_replications(r, spec$scale),
      initial_status = r$initial_status, action = r$action, status = r$status,
      initial_singular = r$sing, boundary = r$boundary, final_singular = r$final_sing)
  }
  out
}

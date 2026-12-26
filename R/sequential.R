#' Plan and evaluate cumulative analyses of a single crossed study
#'
#' Use [evaluate_design()] with `type = "sequential"` to plan interim analyses.
#' Each replication generates one maximum study, retaining responses, missing
#' trials and random effects across looks. At each prespecified look the
#' original analysis is refitted to the cumulative observations. The schedule
#' must include every design cell at the first look.
#'
#' Two-sided normal intervals use **weighted Bonferroni** bounds. The increments
#' of a Lan-DeMets spending curve allocate the total alpha budget across looks.
#' This does not require independent looks or a canonical correlation matrix.
#' It can be conservative and depends on valid marginal tests at each look.
#' In particular, approximate GLMM intervals and regularized estimates need
#' null and coverage checks. These are not exact group sequential boundaries.
#' The time scale controls spending only. It does not estimate information.
#'
#' A power design stops for success when the interval excludes zero. A
#' precision design stops when the full width meets its limit. A joint
#' design requires both at the same look. The study continues after a failed
#' interim fit. A failed final fit provides no usable interval. Optional futility
#' applies after the success rule. Probability truth always refers to the
#' prespecified maximum schedule. For probability targets the package also
#' computes each cumulative contrast using the original full-session positions.
#' It compares these with the maximum-study contrast in each simulated condition.
#' If either changes beyond numerical tolerance, early decisions at the affected
#' looks are deferred by default. The alpha allocated to them remains unused.
#' A stable contrast under these scenarios alone cannot establish error control.
#' Logit targets are attentive coefficients. Omitted position and lapse effects
#' can bias fitted coefficients even when the generating coefficients are stable.
#'
#' @usage NULL
#' @section Planning with evaluate_design():
#' ```r
#' evaluate_design(type = "sequential", spec, looks, n_item, nsim = 200L,
#'   seed = 2026L, spending = c("obrien_fleming","pocock","equal"),
#'   timing = NULL, futility_z = NULL, drift_action = c("defer","warn"))
#' ```
#'
#' * `spec`  A [specify_target()] specification with criterion `"power"`,
#'   `"ci_width"` or `"joint"`.
#' * `looks`  Nondecreasing cumulative numbers of participants. Each look
#'   must add participants or items. Counts must respect the design's
#'   allocation multiples.
#' * `n_item`  Common item count or a nondecreasing cumulative item count
#'   per look. Expanding banks require complete presentation without run
#'   limits or transition balancing. Previous
#'   participants return to answer the new items, with no extra session
#'   effects. Trial positions run across sessions. Use the returned schedule.
#' * `spending`  `"obrien_fleming"` or `"pocock"` uses the corresponding
#'   spending shape. `"equal"` splits alpha equally across looks.
#' * `timing`  Optional increasing spending fractions ending at one.
#'   The default uses the cumulative fraction of scheduled trials.
#' * `futility_z`  Optional nonnegative cutoff. If the success rule is unmet,
#'   stop for futility when the absolute z statistic is below this cutoff at
#'   an eligible interim look.
#'   Only available for detection and joint designs.
#' * `nsim`  Number of independent full studies simulated per condition.
#' * `seed`  Simulation seed for planning and default analysis seed for
#'   observed data. Choose it before observing outcomes. Each simulated study
#'   has an `analysis_seed` and reproducible per-look `look_seed` values.
#' * `drift_action`  Use `"defer"` to withhold stopping at looks with changed
#'   probability targets. Use `"warn"` to evaluate the original stopping rule
#'   despite drift. Detection in that case has no nominal alpha guarantee.
#' @seealso [analyze_sequential_look()] to apply a plan and [replay_sequential_study()] to inspect a simulation.
#' @return A plan with `boundaries`, maximum `schedule` (including the first
#'   look for each trial), cumulative `analyses`, stopping probabilities
#'   (`by_look`) and `performance`. Detection counts exclusion of zero at
#'   the terminal look. Its rate estimates Type I error at a zero target
#'   and power at a nonzero target. When zero is unattainable, the null
#'   condition is omitted and detection is `NA`. Success follows the stopping
#'   criterion, so a joint design can detect an effect at the final look
#'   without meeting its width limit. Detection and success use all attempts
#'   and have Wilson Monte Carlo intervals. `coverage` and bias use valid
#'   terminal fits. `usable_coverage` counts covering intervals over all attempts.
#'   `true_target_by_look` shows the cumulative and maximum targets
#'   and their difference in each condition. `can_stop` marks eligible looks.
#'   `spec` retains the input assumptions. `analyze_sequential_look()` returns
#'   the observed decision history. `replay_sequential_study()` regenerates
#'   the simulated responses, analysis seed and history of one saved attempt.
#' @references Lan and DeMets (1983), \doi{10.1093/biomet/70.3.659}.
#' @examples
#' d <- design_crossed(list(condition = c("a", "b")))
#' g <- calibrate_dgp(d, c(.45, .65), subj_sd = .6, item_sd = .5)
#' sp <- specify_target(g, "condition")
#' # Three studies per condition illustrate the rule. Check Monte Carlo
#' # uncertainty with a larger run before choosing a design.
#' plan <- evaluate_design(type = "sequential", sp, c(16, 32), 12, nsim = 3)
#' plan$boundaries
#' summary(plan)[c("condition", "nsim", "n_valid", "detection",
#'                 "detection_lo", "detection_hi")]
#' replay_sequential_study(plan, 1)$history
#' # Rehearse the first look with a separate, complete simulated study.
#' observed <- simulate(g, schedule = plan$schedule, seed = 92)[[1]]
#' analyze_sequential_look(plan, 1, subset(observed, first_look == 1))
evaluate_sequential_design <- function(spec, looks, n_item, nsim = 200L, seed = 2026L,
                                       spending = c("obrien_fleming","pocock","equal"),
                                       timing = NULL, futility_z = NULL,
                                       drift_action = c("defer","warn")) {
  if (uses_box_muller()) return(isolated_seeded_call("evaluate_sequential_design", environment(), match.call()))
  if (!inherits(spec, "glmmplanr_spec") || !spec$criterion %in% c("power","ci_width","joint"))
    cli::cli_abort("Specify a power, ci_width or joint target.")
  check_stored_target(spec)
  spending <- match.arg(spending)
  drift_action <- match.arg(drift_action)
  nsim <- validate_positive_int(nsim, "nsim")
  seed <- validate_integer_seed(seed)
  design <- spec$dgp$design
  K <- length(looks)
  valid_sizes <- function(x,k) is.numeric(x) && is.null(dim(x)) &&
    all(is.finite(x) & x > 0 & x <= .Machine$integer.max & x %% k == 0) && all(diff(x) >= 0)
  if (!K || !length(n_item) %in% c(1L,K) || !valid_sizes(looks, design$k_subj) ||
      !valid_sizes(n_item, design$k_item)) cli::cli_abort("Use nondecreasing, balanced cumulative sizes.")
  n_item <- rep_len(n_item,K)
  if (any(diff(looks) == 0 & diff(n_item) == 0)) cli::cli_abort("Each look must add participants or items.")
  if (!is.null(futility_z) && (!is.numeric(futility_z) || length(futility_z) != 1L ||
      !is.finite(futility_z) || futility_z < 0 || spec$criterion == "ci_width"))
    cli::cli_abort("Use a nonnegative futility_z for a detection or joint design.")
  schedule <- generate_design_schedule(design, looks[K], n_item[K])
  tr <- schedule$trials
  # A trial enters when both its participant and its item have entered.
  tr$first_look <- 1L + pmax(findInterval(tr$subj_id - 1, looks), findInterval(tr$item_id - 1, n_item))
  if (any(diff(n_item) > 0)) {
    if (isTRUE(design$transition_balance))
      cli::cli_abort("Use a fixed item bank with transition_balance. Adding items changes the transitions.")
    if (!is.null(schedule$items_per_subject) || !is.null(design$max_run))
      cli::cli_abort("Growing item banks require complete presentation without a max_run constraint.")
    tr <- tr[order(tr$subj_id,tr$first_look,tr$trial_position),]
    tr$trial_position <- sequence(tabulate(tr$subj_id))
    if (!is.null(design$block_size)) tr$block_id <- 1L + (tr$trial_position - 1L) %/% design$block_size
    tr$trial_id <- seq_len(nrow(tr))
    rownames(tr) <- NULL
  }
  schedule$trials <- tr
  schedule <- stamp_schedule(schedule)
  if (!assess_trial_identifiability(tr$cell_id[tr$first_look == 1L], design)$ok)
    cli::cli_abort("The first look must include every design cell.")
  scheduled <- cumsum(tabulate(tr$first_look, K))
  if (is.null(timing)) timing <- scheduled / scheduled[K]
  if (!is.numeric(timing) || length(timing) != K || any(!is.finite(timing)) ||
      timing[1] <= 0 || any(diff(timing) <= 0) || timing[K] != 1)
    cli::cli_abort("Supply increasing timing fractions ending at 1.")
  alpha <- spec$alpha
  spent <- switch(spending,
    obrien_fleming = 2 * stats::pnorm(stats::qnorm(alpha/2) / sqrt(timing)),
    pocock = alpha * log1p(expm1(1) * timing), equal = alpha * seq_len(K) / K)
  spent[K] <- alpha
  local <- diff(c(0,spent))
  if (any(local/2 <= 0)) cli::cli_abort("Alpha increments underflow. Choose less extreme timing or equal spending.")
  bounds <- data.frame(look=seq_len(K), n_subj=looks, n_item=n_item, scheduled, timing,
                       alpha=local, critical_z=-stats::qnorm(local/2))
  adjustments <- trial_adjustments(spec$dgp, tr)
  sp <- schedule_target(spec, schedule, adjustments)
  arms <- list(planned = sp)
  has_null <- can_define_null_target(sp)
  if (has_null) arms <- list(null=null_target_spec(sp), planned=sp)
  targets <- sequential_targets(arms, tr, K)
  bounds$drift <- seq_len(K) %in% targets$look[targets$drift]
  bounds$can_stop <- !bounds$drift | drift_action == "warn"
  targets$can_stop <- bounds$can_stop[targets$look]
  bases <- make_lecuyer_streams(seed, 3L)
  analysis_seeds <- with_rng_stream(bases[[3L]], matrix(
    sample.int(.Machine$integer.max, 2 * nsim), nrow = nsim, byrow = TRUE,
    dimnames = list(NULL, c("null","planned"))))
  plan <- list(spec=spec, schedule=schedule, boundaries=bounds, spending=spending,
               true_target_by_look=targets, drift_action=drift_action, has_null_target=has_null,
               futility_z=futility_z, seed=seed, nsim=nsim)
  warn_sequential_drift(plan)
  results <- lapply(names(arms), function(arm) {
    model <- arms[[arm]]
    streams <- derive_rep_substreams(bases[[if (arm == "null") 1L else 2L]], nsim)
    runs <- lapply(seq_len(nsim), function(i) {
      trials <- with_rng_stream(streams[[i]], draw_dgp_trials(model$dgp, schedule, adjustments=adjustments))
      history <- sequential_history(plan, trials, K, analysis_seeds[i, arm])
      data.frame(condition=arm, replication=i, history)
    })
    history <- do.call(rbind,runs)
    terminal <- history[history$decision != "continue",]
    truth <- model$true_effect_target
    valid <- terminal[terminal$valid,]
    covered <- sum(valid$lower <= truth & valid$upper >= truth)
    detected <- sum(terminal$detected)
    ci <- wilson_mc_ci(detected, nsim, spec$mc_conf_level)
    successes <- sum(terminal$decision == "success")
    ci_success <- wilson_mc_ci(successes, nsim, spec$mc_conf_level)
    perf <- data.frame(condition=arm, true_target=truth, nsim, n_valid=nrow(valid),
      n_detected=if (has_null) detected else NA_integer_,
      detection=if (has_null) detected/nsim else NA_real_,
      detection_lo=if (has_null) ci[[1L]] else NA_real_,
      detection_hi=if (has_null) ci[[2L]] else NA_real_,
      n_success=successes, success=successes/nsim,
      success_lo=ci_success[[1L]], success_hi=ci_success[[2L]],
      early_stop=mean(terminal$look < K),
      futility=mean(terminal$decision == "futility"),
      expected_n_subj=mean(looks[terminal$look]), expected_n_item=mean(n_item[terminal$look]),
      expected_trials=mean(scheduled[terminal$look]), expected_observed=mean(terminal$n_used),
      bias=if (nrow(valid)) mean(valid$estimate)-truth else NA_real_,
      coverage=if (nrow(valid)) covered/nrow(valid) else NA_real_, usable_coverage=covered/nsim)
    by_look <- data.frame(condition=arm, look=seq_len(K), reached=tabulate(history$look,K),
      failed=tabulate(history$look[!history$valid],K), stopped=tabulate(terminal$look,K),
      stop_probability=tabulate(terminal$look,K)/nsim,
      success=tabulate(terminal$look[terminal$decision=="success"],K),
      futility=tabulate(terminal$look[terminal$decision=="futility"],K))
    list(analyses=history, performance=perf, by_look=by_look)
  })
  for (field in names(results[[1L]])) plan[[field]] <- do.call(rbind,lapply(results,`[[`,field))
  structure(plan,class="glmmplanr_sequential")
}

# Keep the full-session time scale even when only a prefix is observed.
sequential_targets <- function(arms, tr, K) {
  do.call(rbind, lapply(names(arms), function(arm) {
    sp <- arms[[arm]]
    final <- sp$true_effect_target
    values <- rep(final, K)
    dgp <- sp$dgp
    if (!is.null(dgp$trial_process) && sp$scale != "logit") {
      group <- dgp$position_distribution$group
      if (is.null(group)) group <- tr$trial_position
      for (k in seq_len(K - 1L)) {
        keep <- tr$first_look <= k
        dgp$position_distribution$weights <- position_weights(
          tr$cell_id[keep], group[keep], dgp$design$n_cells,
          length(dgp$position_distribution$shift))
        values[k] <- true_prob_effect(dgp, sp$contrast_weights, sp$prob_estimand) *
          if (sp$scale == "pp") 100 else 1
      }
    }
    tol <- 1e-9 * max(abs(sp$contrast_weights)) * if (sp$scale == "pp") 100 else 1
    data.frame(condition=arm, look=seq_len(K), true_target=values,
               maximum_target=final, difference=values-final, drift=abs(values-final) > tol)
  }))
}

drift_message <- function(plan) {
  at <- which(plan$boundaries$drift)
  if (!length(at)) return(NULL)
  action <- if (plan$drift_action == "defer")
    "Stopping is deferred at these looks. Unused alpha is not reassigned." else
    "Stopping remains enabled despite target drift. Nominal error control cannot be assumed."
  sprintf("Probability targets differ from the final schedule at look(s) %s. %s",
          paste(at, collapse=", "), action)
}

warn_sequential_drift <- function(plan) {
  msg <- drift_message(plan)
  if (length(msg)) cli::cli_warn(msg, class="glmmplanr_target_drift")
}

sequential_history <- function(plan, trials, look, seed) {
  spec <- plan$spec
  bounds <- plan$boundaries
  look_seeds <- with_rng_stream(seed, sample.int(.Machine$integer.max, nrow(bounds)))
  history <- vector("list",look)
  for (k in seq_len(look)) {
    d <- trials[trials$first_look <= k,,drop=FALSE]
    fit <- with_rng_stream(look_seeds[k],
      execute_single_replication(spec,plan$schedule,NULL,spec$engine,spec$analysis_re,
        FALSE,FALSE,data_fn=function(schedule,spec) d)$primary)
    row <- observed_target_row(fit,spec,nrow(d))
    valid <- valid_target_fit(fit$est,fit$se,fit$converged,fit$status,fit$prob_est,fit$prob_se,spec$scale)
    half <- if (valid) bounds$critical_z[k] * row$std_error else NA_real_
    eligible <- bounds$can_stop[k]
    detected <- eligible && valid && plan$has_null_target && abs(row$estimate) > half
    precise <- eligible && valid && !is.null(spec$ci_width) && 2 * half <= spec$ci_width
    success <- switch(spec$criterion, power=detected, ci_width=precise, joint=detected && precise)
    decision <- if (success) "success" else if (k == nrow(bounds)) {
      if (valid) "complete" else "failed"
    } else if (eligible && valid && !is.null(plan$futility_z) &&
               abs(row$estimate) < plan$futility_z * row$std_error) "futility" else "continue"
    history[[k]] <- data.frame(look=k,analysis_seed=seed,look_seed=look_seeds[k],can_stop=eligible,
                               row,valid,lower=row$estimate-half,upper=row$estimate+half,
                               detected,precise,decision)
    if (decision != "continue") break
  }
  do.call(rbind,history)
}

#' Apply a Sequential Plan to Observed Trials or Replay a Simulation
#'
#' Use this after specifying which interim analyses are allowed and when
#' to stop. For a study with one final analysis, start with
#' `example("glmmplanr")` instead.
#'
#' At each planned look, supply all scheduled trials up to that point.
#' To practise, replay one simulated study and compare the first decision
#' with its recorded history. See
#' `vignette("sequential-word-learning", package = "glmmplanr")` for scoring
#' observed responses and checking later looks.
#'
#' @details
#' Work with a saved plan created by `evaluate_design(type = "sequential", ...)`.
#' See [sequential design assumptions][evaluate_sequential_design].
#' @param seed Prespecified analysis seed. Keep the same seed at every look.
#' @param condition,replication Simulation arm and one-based replicate to replay.
#' @param plan Output of `evaluate_design(type = "sequential")`.
#' @param look Index of the current prespecified analysis.
#' @param responses Cumulative data frame with the exported `schedule_id`,
#'   `trial_id` and binary `y`. Keep `subj_id`, `item_id`, `cell_id` and
#'   `trial_position` for additional checks.
#'   Include one row per scheduled trial through this look, using NA for
#'   missing outcomes. Use the same seed and unchanged earlier responses at
#'   later looks. Each call reconstructs earlier decisions from the supplied
#'   records and stops at the first terminal decision. Save previous records
#'   yourself to check for changes between calls.
#' @param object,x A saved sequential result.
#' @param ... Reserved for method extensions.
#' @return The observed decision history for an analysis, or the simulated
#'   responses, analysis seed and history for a replay. The summary method
#'   returns the performance data. Printing returns the plan invisibly.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80),
#'                        prob_se_method = "joint_delta")
#' # Two planned looks, after 24 and 48 learners. This is a rehearsal.
#' plan <- evaluate_design(type = "sequential", spec = spec,
#'                         looks = c(24, 48), n_item = 24, nsim = 3L, seed = 82L)
#' trial <- replay_sequential_study(plan, replication = 1L, condition = "planned")
#' first <- subset(trial$responses, first_look == 1L,
#'                 select = c(schedule_id, trial_id, y))
#' decision <- analyze_sequential_look(plan, look = 1L, responses = first,
#'                                     seed = trial$analysis_seed)
#' decision[c("look", "n_used", "estimate", "lower", "upper", "decision")]
#' # The same responses and seed should recover the first decision.
#' stopifnot(identical(decision$decision, trial$history$decision[1L]))
#' # Collect another wave only after "continue". Keep all earlier rows unchanged.
#' @export
analyze_sequential_look <- function(plan, look, responses, seed = plan$seed) {
  if (!inherits(plan,"glmmplanr_sequential")) cli::cli_abort("Supply a sequential plan.")
  if (uses_box_muller()) return(isolated_seeded_call("analyze_sequential_look", environment(), match.call()))
  look <- validate_positive_int(look,"look")
  seed <- validate_integer_seed(seed)
  if (look > nrow(plan$boundaries)) cli::cli_abort("Unknown look.")
  matched <- match_schedule_rows(plan$schedule, responses, look, "y")
  tr <- matched$trials
  at <- matched$at
  y <- responses$y
  if (!(is.numeric(y) || is.logical(y)) || !is.null(dim(y)) || any(!is.na(y) & !y %in% 0:1))
    cli::cli_abort("Supply binary responses (0, 1 or NA).")
  tr$y <- y[at]
  warn_sequential_drift(plan)
  sequential_history(plan, tr[!is.na(tr$y),,drop=FALSE], look, seed)
}

#' @rdname analyze_sequential_look
#' @export
summary.glmmplanr_sequential <- function(object, ...) object$performance

#' @rdname analyze_sequential_look
#' @export
print.glmmplanr_sequential <- function(x, ...) {
  cat(sequential_report(x), "\n")
  invisible(x)
}

#' @rdname analyze_sequential_look
#' @export
replay_sequential_study <- function(plan, replication = 1L, condition = c("planned", "null")) {
  if (!inherits(plan, "glmmplanr_sequential")) cli::cli_abort("Supply a sequential plan.")
  if (uses_box_muller()) return(isolated_seeded_call("replay_sequential_study", environment(), match.call()))
  check_schedule_key(plan$schedule)
  condition <- match.arg(condition)
  replication <- validate_positive_int(replication, "replication")
  a <- plan$analyses
  seed <- unique(a$analysis_seed[a$condition == condition & a$replication == replication])
  if (length(seed) != 1L) cli::cli_abort("Unknown study or missing analysis seed.")
  model <- plan$spec
  if (condition == "null") model <- null_target_spec(schedule_target(model, plan$schedule))
  base <- make_lecuyer_streams(plan$seed, 2L)[[if (condition == "null") 1L else 2L]]
  stream <- derive_rep_substreams(base, 1L, offset = replication - 1L)[[1L]]
  obs <- with_rng_stream(stream, draw_dgp_trials(model$dgp, plan$schedule))
  rows <- plan$schedule$trials
  rows$y <- obs$y[match(rows$trial_id, obs$trial_id)]
  history <- analyze_sequential_look(plan, nrow(plan$boundaries), rows, seed)
  list(responses=rows, analysis_seed=seed, history=history)
}

sequential_report <- function(x) {
  b <- x$boundaries
  p <- x$performance
  sp <- x$spec
  g <- sp$dgp
  unit <- switch(sp$scale, pp="percentage points", prob="probability units", logit="logits")
  describe <- function(value) paste(sprintf("%s = %.5g", names(value), value), collapse=", ")
  contrast <- if (sp$scale == "logit") sprintf("coefficient %s", sp$effect_col) else
    sprintf("%s contrast with cell weights %s", sp$prob_estimand, describe(sp$contrast_weights))
  target <- switch(sp$criterion,
    power=sprintf("exclude zero with probability at least %.1f%%", 100*sp$power_min),
    ci_width=sprintf("reach full interval width at most %g %s with probability at least %.1f%%",
                     sp$ci_width, unit, 100*sp$ci_assurance),
    joint=sprintf("both exclude zero and reach full interval width at most %g %s with probability at least %.1f%%",
                  sp$ci_width, unit, 100*sp$power_min))
  paste(c(
    sprintf("Cumulative %s design for %s in %s (%s). The aim is to %s.",
            sp$criterion, sp$effect_input, unit, contrast, target),
    sprintf("Schedule %s uses %s allocation, trial loss %g and participant dropout %g.",
            x$schedule$schedule_id, g$design$allocation, g$design$attrition, dropout_rate(g$design)),
    if (isTRUE(g$design$position_balance))
      sprintf("Complete sets of lists share random orders to balance conditions by position (seed %d).", g$design$order_seed),
    if (isTRUE(g$design$transition_balance)) transition_description(),
    parameter_description(g),
    sprintf("Input marginal probabilities are %s. The guessing floor is %g.",
            describe(g$target_cell_probs), g$chance),
    sprintf("Participant SDs are %s. Item SDs are %s.", describe(g$tau_subj), describe(g$tau_item)),
    if (length(g$tau_testlet)) sprintf("Testlet SDs are %s.", describe(g$tau_testlet)),
    if (!is.null(g$trial_process)) trial_description(g),
    if (!is.null(g$trial_process) && sp$scale == "logit")
      "Logit targets are attentive coefficients. Omission of position and lapse can distort the fitted coefficient.",
    analysis_description(sp),
    sprintf("Two-sided Bonferroni bounds use %s weights (total alpha %g).", x$spending, sp$alpha),
    sprintf("Look %d uses %d participants and %d items (timing %.4g, alpha %.5g, critical z %.4f, %s).",
            b$look,b$n_subj,b$n_item,b$timing,b$alpha,b$critical_z,
            ifelse(b$can_stop,"eligible to stop","no stopping")),
    drift_message(x),
    if (any(b$drift)) vapply(unique(x$true_target_by_look$condition), function(arm) {
      t <- x$true_target_by_look
      sprintf("%s targets across looks in %s are %s.", arm, unit,
              paste(signif(t$true_target[t$condition == arm], 5), collapse=", "))
    }, character(1)),
    if (!is.null(x$futility_z)) sprintf("Interim futility cutoff |z| < %g after checking success.",x$futility_z),
    sprintf("Each condition uses %d simulations (seed %d). Wilson Monte Carlo intervals use %.1f%% confidence.",
            x$nsim,x$seed,100*sp$mc_conf_level),
    "Failed interim fits continue. Failed final fits count as unsuccessful.",
    sprintf(paste("%s target %.5g %s. Valid at stopping %d/%d. Success %d/%d, %.1f%% (%.1f%% to %.1f%%).",
                  "Expected participants %.1f, items %.1f and trials %.1f. Bias %.4g %s and coverage %.1f%% among valid fits.",
                  "Usable coverage %.1f%% across all attempts."),
            p$condition,p$true_target,unit,p$n_valid,p$nsim,p$n_success,p$nsim,
            100*p$success,100*p$success_lo,100*p$success_hi,p$expected_n_subj,p$expected_n_item,
            p$expected_trials,p$bias,unit,100*p$coverage,100*p$usable_coverage),
    if (sp$criterion != "power" && all(is.finite(p$detection)))
      sprintf("%s detection %d/%d (%.1f%% to %.1f%%).",
              p$condition,p$n_detected,p$nsim,p$detection_lo*100,p$detection_hi*100),
    "Approximate intervals require design-specific calibration."), collapse=" ")
}

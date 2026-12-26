# Recalibrate a single probability-scale contrast. A control checks the
# corresponding component test even when success requires both tests.
range_scenarios <- function(effect_range_pp, n_points, goal, margin_pp) {
  if (!is.numeric(effect_range_pp) || !is.null(dim(effect_range_pp)) ||
      length(effect_range_pp) != 2L || any(!is.finite(effect_range_pp)) ||
      effect_range_pp[1] > effect_range_pp[2])
    cli::cli_abort("Supply two finite, ordered endpoints in {.arg effect_range_pp}.")
  spans_zero <- effect_range_pp[1] <= 0 && effect_range_pp[2] >= 0
  if (goal != "equivalence" && spans_zero)
    cli::cli_abort("A difference target cannot include zero. Specify a nonzero range on one side of zero.")
  if (goal != "difference") {
    if (!is.numeric(margin_pp) || !is.null(dim(margin_pp)) ||
        length(margin_pp) != 1L || !is.finite(margin_pp) || margin_pp <= 0)
      cli::cli_abort("Supply a positive symmetric equivalence margin in {.arg margin_pp}.")
    if (any(abs(effect_range_pp) >= margin_pp))
      cli::cli_abort("Every target must be strictly inside the equivalence limits.")
  } else if (!is.null(margin_pp)) {
    cli::cli_abort("Supply {.arg margin_pp} only for equivalence or both tests.")
  }
  target <- seq(effect_range_pp[1], effect_range_pp[2], length.out = n_points)
  if (spans_zero) {
    near_zero <- abs(target) <= .Machine$double.eps * max(abs(effect_range_pp))
    near_zero[c(1L, length(target))] <- FALSE
    target[near_zero] <- 0
    target <- c(target, 0)
  }
  target <- sort(unique(target))
  controls <- if (goal != "equivalence") 0
  outside <- if (goal != "difference") margin_pp * c(-1.5, -1.05, -1, 1, 1.05, 1.5)
  data.frame(truth_pp = c(target, controls, outside),
             role = c(rep("target", length(target)), rep("false_positive", length(controls)),
                      rep("false_equivalence", length(outside))))
}

range_allocations <- function(design, allocations) {
  a <- allocation_pairs(design, allocations, allow_extra = TRUE)
  a$n_trials_scheduled <- compute_scheduled_trials(design, a$n_subj, a$n_item)
  a <- a[order(a$n_trials_scheduled, a$n_item, a$n_subj), ]
  rownames(a) <- NULL
  # Check all schedules before launching the first simulation.
  for (i in seq_len(nrow(a))) generate_design_schedule(design, a$n_subj[i], a$n_item[i])
  a
}

range_counts <- function(draws, alpha, equivalence_alpha, margin_pp) {
  valid <- draws$valid
  est <- draws$estimate[valid]
  se <- draws$std_error[valid]
  diff <- abs(est) > stats::qnorm(alpha / 2, lower.tail = FALSE) * se
  eq <- rep(NA, length(est))
  if (!is.null(margin_pp)) {
    h <- stats::qnorm(equivalence_alpha, lower.tail = FALSE) * se
    eq <- est - h > -margin_pp & est + h < margin_pp
  }
  data.frame(nsim = nrow(draws), n_valid = sum(valid), n_difference = sum(diff),
             n_equivalent = if (is.null(margin_pp)) NA_integer_ else sum(eq),
             n_both = if (is.null(margin_pp)) NA_integer_ else sum(diff & eq))
}

range_worker <- function(t) {
  ev <- evaluate_design_point(t$spec, t$n_subj, t$n_item, nsim = t$nsim,
    stream_seeds = derive_rep_substreams(t$stream, t$nsim), keep_estimates = TRUE)
  x <- range_counts(attr(ev, "estimates"), t$spec$alpha, t$equivalence_alpha, t$margin_pp)
  x$coverage <- ev$prob_coverage
  x$singular_rate <- ev$singular_rate
  x
}

# Clopper-Pearson intervals, including samples with no events or all events.
range_bounds <- function(k, n, tail) {
  lo <- hi <- numeric(length(k))
  hi[] <- 1
  i <- k > 0
  lo[i] <- stats::qbeta(tail, k[i], n[i] - k[i] + 1)
  i <- k < n
  hi[i] <- stats::qbeta(tail, k[i] + 1, n[i] - k[i], lower.tail = FALSE)
  list(lo = lo, hi = hi)
}

range_bound_status <- function(lo, hi, minimum, limit) {
  pass <- (minimum & lo >= limit) | (!minimum & hi <= limit)
  fail <- (minimum & hi < limit) | (!minimum & lo > limit)
  ifelse(fail, "fail", ifelse(pass, "pass", "indeterminate"))
}

range_decisions <- function(x, s, verify) {
  target <- x$role == "target"
  x$events <- switch(s$goal, difference = x$n_difference, equivalence = x$n_equivalent,
                     both = x$n_both)
  fp <- x$role == "false_positive"
  eq <- x$role == "false_equivalence"
  x$events[fp] <- x$n_difference[fp]
  x$events[eq] <- x$n_equivalent[eq]
  # Failed fits always count against acceptance.
  x$count <- x$events + (!target) * (x$nsim - x$n_valid)
  x$rate <- x$count / x$nsim
  x$valid_rate <- x$n_valid / x$nsim
  # Two rates per row, two tails each. Only independent verification
  # supports selection. Pointwise screening can discard feasible candidates.
  tail <- if (verify) range_tail(s$mc_conf_level, nrow(x)) else (1 - s$mc_conf_level) / 2
  b <- range_bounds(x$count, x$nsim, tail)
  v <- range_bounds(x$n_valid, x$nsim, tail)
  x$lo <- b$lo
  x$hi <- b$hi
  x$valid_lo <- v$lo
  x$valid_hi <- v$hi
  x$decision_status <- range_bound_status(b$lo, b$hi, target,
                                          ifelse(target, s$power_min, s$max_error))
  x$validity_status <- range_bound_status(v$lo, v$hi, TRUE, s$min_valid_rate)
  x$status <- ifelse(x$decision_status == "fail" | x$validity_status == "fail", "fail",
                     ifelse(x$decision_status == "pass" & x$validity_status == "pass",
                            "pass", "indeterminate"))
  x
}

range_stage <- function(ids, allocations, scenarios, specs, s, verify, workers, backend) {
  m <- nrow(scenarios)
  points <- rep(seq_len(m), times = length(ids))
  index <- rep(ids, each = m)
  streams <- allocate_stage_point_streams(s$seed, if (verify) 2L else 1L,
    (index - 1L) * m + points, nrow(allocations) * m)
  tasks <- lapply(seq_along(index), function(i) {
    list(spec = specs[[points[i]]], stream = streams[[i]],
         n_subj = allocations$n_subj[index[i]], n_item = allocations$n_item[index[i]],
         nsim = if (verify) s$nsim_verify else s$nsim,
         equivalence_alpha = s$equivalence_alpha, margin_pp = s$margin_pp)
  })
  rows <- do.call(rbind, run_parallel_tasks(tasks, range_worker, workers, backend))
  x <- data.frame(id = index, allocations[index, ], scenarios[points, ], rows,
                  row.names = NULL)
  range_decisions(x, s, verify)
}

range_summary <- function(allocations, screen, verification) {
  out <- lapply(seq_len(nrow(allocations)), function(i) {
    x <- verification[verification$id == i, ]
    checked <- nrow(x) > 0L
    if (!checked) x <- screen[screen$id == i, ]
    target <- x$role == "target"
    worst <- which.min(ifelse(target, x$lo, Inf))
    risk <- which.max(ifelse(target, -Inf, x$hi))
    status <- if (!checked) {
      if (any(x$status == "fail")) "screened_out" else "retained"
    } else if (any(x$status == "fail")) "fail" else
      if (all(x$status == "pass")) "confirmed" else "indeterminate"
    data.frame(allocations[i, ], status, worst_pp = x$truth_pp[worst],
      min_power = x$rate[worst], power_lo = x$lo[worst],
      error_pp = x$truth_pp[risk], max_error_rate = x$rate[risk], error_hi = x$hi[risk],
      valid_lo = min(x$valid_lo))
  })
  tab <- do.call(rbind, out)
  feasible <- tab[tab$status == "confirmed", ]
  list(candidates = tab, optimal = if (nrow(feasible)) feasible[1L, , drop = FALSE],
       pareto = extract_2d_pareto(feasible))
}

#' Plan participant and item counts for detection or equivalence (TOST)
#'
#' Experimental search for a study that can detect a difference, establish
#' equivalence, or do both in the same sample. Specify the study endpoint,
#' plausible effects, candidate allocations and decision rules before searching.
#'
#' @param dgp A calibrated [calibrate_dgp()] or `dgp_from(from = "parameters")` model
#'   for one assessment. Schedule-dependent [trial_process()] effects are unsupported.
#' @param effect Named weights from `spec$contrast_weights` or
#'   [cell_contrast_weights()] for one non-intercept model contrast.
#'   For two cells only, a column or term is also accepted. A general
#'   custom contrast does not specify which cell probabilities to change.
#'   Use [validate_design_point()] for each explicit set of probabilities.
#' @param effect_range_pp Two ordered endpoints in percentage points (pp).
#'   Equal endpoints give a single target. A difference target must stay on
#'   one side of zero. All equivalence targets must lie strictly inside the margin.
#' @param allocations Data frame with distinct positive integer pairs
#'   `n_subj` and `n_item`. Every pair must support the design without rounding.
#' @param goal `"difference"` for a two-sided Wald test against zero,
#'   `"equivalence"` for two one-sided tests (TOST), or `"both"` for joint
#'   success on the same simulated data. The `"both"` goal here requires
#'   detection and equivalence in one study. In [specify_target()], the
#'   criterion of the same name checks detection and precision separately.
#' @param margin_pp Positive symmetric equivalence margin in pp. Required
#'   for equivalence and joint success. Omit for a difference alone.
#' @param n_points Number of equally spaced targets including the endpoints
#'   (at least two). Zero is added if the range includes it.
#' @param power_min Minimum success probability at every target.
#' @param alpha Two-sided level for the difference test and reported coverage.
#'   If omitted, screening uses 0.05.
#' @param equivalence_alpha Level of each one-sided test. Screening uses 0.04
#'   if omitted. At 0.04 the 92 percent Wald interval must lie strictly
#'   inside the equivalence limits.
#' @param max_error Maximum error probability at each control point,
#'   including possible errors from invalid fits. Screening uses 0.05 if omitted.
#' @param min_valid_rate Minimum valid fit probability at every point.
#' @param mc_conf_level Monte Carlo confidence level, pointwise in screening
#'   and simultaneous across all candidate checks in verification.
#' @param nsim,nsim_verify Simulations per allocation and assumed effect in screening
#'   and in independent verification, respectively.
#' @param seed Integer master seed. Each stage, allocation and assumed effect
#'   uses a separate random number stream.
#' @param workers,parallel_backend Number of workers and parallel execution method.
#' @param stage Use `"preview"` to check the inputs and calculate budgets
#'   without simulating or fitting GLMMs. Use `"screen"` to run only the first
#'   stage. The default `"auto"` runs both stages if the relevant test levels
#'   and `max_error` were supplied. Otherwise it stops after screening.
#' @param assumed_error Preview only. One or more hypothetical actual error
#'   probabilities at a single control, including invalid fits. If omitted,
#'   the distinct relevant nominal levels are used as illustrations.
#' @param check_probability Preview only. Desired probability of passing
#'   one control's upper-bound check. Must exceed the largest adjusted tail
#'   area and be below one. This is separate from study power.
#' @param max_nsim Preview only. Largest integer verification budget to
#'   consider when finding the first crossing. Does not change `nsim_verify`.
#' @param x,object A result from this family. Supply a preview to
#'   `update(x, action = "screen")` and its unmodified screen to `update(x, action = "verify")`.
#' @param details Set `details = TRUE` in `summary()` after screening or
#'   verification to identify the limiting point for each check and allocation.
#' @param ... Unused.
#'
#' @details
#' Start with `stage = "preview"`. Compare the significance levels with the
#' acceptable error rate. Actual error may differ from a nominal level.
#' The preview checks allocation schedules and implied cell probabilities.
#' The numerical recalibration is checked when screening begins.
#' Specify `max_error` and the relevant test levels explicitly for verification.
#' Detection requires `alpha`, equivalence requires `equivalence_alpha`, and a
#' joint goal requires both. You may confirm omitted values by supplying
#' the same numbers to `update(x, action = "verify")`. Changing thresholds or budgets
#' requires a new plan. The screen is reused without repeating its fits.
#'
#' A preview considers one retained allocation and all allocations.
#' With k retained pairs and m distinct target and control points, each
#' verification tail gets `(1 - mc_conf_level) / (4 * k * m)`. For each
#' hypothetical error rate, the binomial CDF at the largest allowed count
#' gives the probability of clearing one error bound. At or above the cap
#' this probability cannot exceed the tail area. The first qualifying
#' budget is found by checking the first sample size allowing each count,
#' since the probability decreases between count changes. Check the exact
#' planned budget too. Neither probability nor budget applies to all
#' controls jointly or accounts for success or validity requirements.
#'
#' [scenario_dgps()] varies the selected marginal contrast, holding other
#' probability-scale coefficients and random-effect parameters fixed. With
#' two levels and sum coding this holds the grand mean fixed. Treatment
#' coding holds the reference probability fixed. The analysis uses the
#' regularized Laplace engine, matching random effects and joint delta SEs.
#'
#' The difference test is checked at zero. Equivalence is checked separately
#' at both limits and at 1.05 and 1.5 times each limit. For joint success
#' each component must pass its own error checks. All required probabilities
#' must be attainable under the model. Invalid fits count as misses at targets
#' and potential errors at controls.
#'
#' Screening drops an allocation if a pointwise exact binomial interval lies
#' entirely on the unacceptable side of any threshold. This can miss good
#' designs. Surviving allocations receive fresh simulations. Bonferroni-adjusted
#' exact binomial bounds cover both tails of two rates (decision and fit validity)
#' at every tested effect and allocation in verification. All lower bounds for success and
#' validity and all upper bounds for error must meet their respective limits.
#' A rate close to its limit can remain indeterminate, especially when the
#' nominal test level equals the error cap. Set a defensible test level and
#' simulation budget in advance. The bounds quantify Monte Carlo error only.
#' Results concern the tested grid, with no guarantee between points or under
#' alternative assumptions.
#'
#' @return A `glmmplanr_range` list with `stage` equal to `preview`, `screen`
#'   or `verified`. In a preview `summary()` returns `budget`, with fit counts
#'   for each stage, `max_errors` (minus one if impossible), `min_successes`,
#'   `min_valid` (either minimum can exceed the budget), and `best_case_nsim`
#'   (the minimum per point with perfect outcomes). `pass_probability` is
#'   for one error bound at `nsim_verify`. `required_nsim` is the first
#'   per-point budget meeting `check_probability` for that bound, `Inf`
#'   if unattainable and `NA` if none was found through `max_nsim`.
#'
#'   After simulation `summary()` returns `candidates` with the weakest
#'   success and validity bounds and largest error bound from each pair's
#'   last stage. Status is `screened_out`, `retained` (screen only), `fail`,
#'   `indeterminate` or `confirmed`. `optimal` is the confirmed row with
#'   fewest scheduled trials, then fewest items, then fewest participants,
#'   or `NULL`. `pareto` retains all non-dominated confirmed pairs.
#'   `settings` and `scenarios` record inputs and tested points.
#'   `screen` and `verification` contain counts, rates and bounds by point.
#'   `decision_status` checks success at targets or error at controls.
#'   `validity_status` checks fit validity separately.
#'   `events` counts successes at targets and errors at controls among
#'   valid fits. The `count` column adds invalid fits at controls, and
#'   `rate` divides `count` by all attempts. The `coverage` column measures
#'   coverage of the `1 - alpha` interval among valid fits, even when the
#'   equivalence decision uses a `1 - 2 * equivalence_alpha` interval.
#'   See [report_plan()].
#'
#'   With `details = TRUE`, each row gives the weakest lower bound for
#'   success or fit validity, or the largest upper bound for one type of
#'   error. Ties show the first tested point. The `stage` identifies
#'   pointwise screening or simultaneous verification. Compare `lo` or
#'   `hi` with `limit` in the direction given by `rule`. The check's
#'   `status` is distinct from `allocation_status`. All checks use
#'   `nsim` attempts. `n_invalid` shows how many fits were invalid at that
#'   point. No fits are repeated.
#' @examples
#' d <- design_crossed(list(method = c("restudy", "retrieval")))
#' g <- calibrate_dgp(d, c(restudy = .60, retrieval = .60), subj_sd = .55, item_sd = .4)
#' pairs <- expand.grid(n_subj = c(24, 48), n_item = 16)
#' # Detection. Explore true gains from 4 to 5 percentage points.
#' preview <- plan_effect_range(g, "method", c(4, 5), pairs,
#'   stage = "preview", alpha = .05, max_error = .05,
#'   assumed_error = c(.03, .04, .05))
#' summary(preview)
#' # Equivalence. A difference within +/-5 points would be negligible here.
#' # True effects from -1 to +1 are plausible. The margin is a separate choice.
#' # The small simulation counts illustrate the steps only.
#' trial <- plan_effect_range(g, "method", c(-1, 1), pairs,
#'   stage = "preview", goal = "equivalence", margin_pp = 5, n_points = 3,
#'   equivalence_alpha = .04, max_error = .05, nsim = 2, nsim_verify = 3)
#' screened <- update(trial, action = "screen")
#' checked <- update(screened, action = "verify")
#' summary(checked)
#' # Three attempts cannot verify these limits, even with perfect outcomes.
#' # A non-significant difference alone does not establish equivalence.
#' @export
plan_effect_range <- function(
  dgp, effect, effect_range_pp, allocations,
  goal = c("difference", "equivalence", "both"), margin_pp = NULL,
  n_points = 5L, power_min = .80, alpha = NULL, equivalence_alpha = NULL,
  max_error = NULL, min_valid_rate = .99, mc_conf_level = .95,
  nsim = 200L, nsim_verify = 2000L, seed = 2026L, workers = 1L,
  parallel_backend = c("auto", "mirai", "multicore", "sequential"),
  stage = c("auto", "preview", "screen"), assumed_error = NULL,
  check_probability = .80, max_nsim = 1000000L
) {
  stage <- match.arg(stage)
  if (stage != "preview" && uses_box_muller())
    return(isolated_seeded_call("plan_effect_range", environment(), match.call()))
  goal <- match.arg(goal)
  missing_levels <- c(if (goal != "equivalence" && is.null(alpha)) "alpha",
                      if (goal != "difference" && is.null(equivalence_alpha)) "equivalence_alpha",
                      if (is.null(max_error)) "max_error")
  if (is.null(alpha)) alpha <- .05
  if (is.null(equivalence_alpha)) equivalence_alpha <- .04
  if (is.null(max_error)) max_error <- .05
  parallel_backend <- match.arg(parallel_backend)
  n_points <- validate_positive_int(n_points, "n_points", 2L)
  workers <- validate_positive_int(workers, "workers")
  nsim <- validate_positive_int(nsim, "nsim")
  nsim_verify <- validate_positive_int(nsim_verify, "nsim_verify")
  seed <- validate_integer_seed(seed)
  if (!inherits(dgp, "glmmplanr_dgp"))
    cli::cli_abort("Supply a calibrated {.cls glmmplanr_dgp} object.")
  if (!is.null(dgp$trial_process))
    cli::cli_abort("Schedule-dependent effects from {.fn trial_process} cannot be recalibrated by this search.")
  for (nm in c("power_min", "alpha", "equivalence_alpha", "max_error",
               "min_valid_rate", "mc_conf_level")) {
    p <- get(nm)
    limit <- if (nm %in% c("alpha", "equivalence_alpha")) .5 else 1
    if (!is.numeric(p) || !is.null(dim(p)) || length(p) != 1L ||
        !is.finite(p) || p <= 0 || p >= limit)
      cli::cli_abort("{.arg {nm}} must be strictly between zero and {limit}.")
  }
  scenarios <- range_scenarios(effect_range_pp, n_points, goal, margin_pp)
  a <- range_allocations(dgp$design, allocations)
  col <- marginal_column(dgp$design, effect)
  if (col == "(Intercept)") cli::cli_abort("Select a non-intercept contrast.")
  spec <- specify_target(dgp, col, scale = "pp", power_min = power_min,
                         alpha = alpha, prob_se_method = "joint_delta")
  s <- list(spec = spec, goal = goal, margin_pp = margin_pp,
            effect_range_pp = effect_range_pp, n_points = n_points, power_min = power_min,
            alpha = alpha, equivalence_alpha = equivalence_alpha, max_error = max_error,
            min_valid_rate = min_valid_rate, mc_conf_level = mc_conf_level,
            nsim = nsim, nsim_verify = nsim_verify, seed = seed, missing_levels = missing_levels)
  if (stage == "preview") {
    coefs <- qr.solve(dgp$design$X_cells, dgp$target_cell_probs)
    for (pp in scenarios$truth_pp) scenario_cell_probs(dgp, coefs, col, pp, pp)
    return(range_preview(a, scenarios, s, assumed_error, check_probability, max_nsim))
  }
  if (!is.null(assumed_error) || !identical(check_probability, .80) ||
      !identical(max_nsim, 1000000L))
    cli::cli_abort("Use {.code stage = 'preview'} for verification budget calculations.")
  verify <- stage == "auto" && !length(missing_levels)
  if (stage == "auto" && !verify)
    cli::cli_inform("Screening only. Specify {.arg {missing_levels}} for independent verification.")
  range_run(a, scenarios, s, verify, workers, parallel_backend)
}

screen_effect_range <- function(x, workers = 1L,
                                parallel_backend = c("auto", "mirai", "multicore", "sequential")) {
  if (!inherits(x, "glmmplanr_range") || !identical(x$stage, "preview"))
    cli::cli_abort("Supply a preview from {.fn plan_effect_range}.")
  check_range_result(x)
  if (uses_box_muller())
    return(isolated_seeded_call("screen_effect_range", environment(), match.call()))
  workers <- validate_positive_int(workers, "workers")
  parallel_backend <- match.arg(parallel_backend)
  range_run(x$allocations, x$scenarios, x$settings, FALSE, workers, parallel_backend)
}

verify_effect_range <- function(x, alpha = NULL, equivalence_alpha = NULL,
                                max_error = NULL, workers = 1L,
                                parallel_backend = c("auto", "mirai", "multicore", "sequential")) {
  if (!inherits(x, "glmmplanr_range") || !identical(x$stage, "screen"))
    cli::cli_abort("Supply an unverified screening result.")
  check_range_result(x)
  if (uses_box_muller())
    return(isolated_seeded_call("verify_effect_range", environment(), match.call()))
  workers <- validate_positive_int(workers, "workers")
  parallel_backend <- match.arg(parallel_backend)
  s <- x$settings
  for (nm in c("alpha", "equivalence_alpha", "max_error")) {
    value <- get(nm)
    if (is.null(value)) {
      if (nm %in% s$missing_levels)
        cli::cli_abort("Explicitly specify {.arg {nm}} to verify this screen.")
    } else if (!identical(unname(value), unname(s[[nm]]))) {
      cli::cli_abort("Changing {.arg {nm}} requires a new screen.")
    }
  }
  s["missing_levels"] <- list(NULL)
  a <- x$candidates[c("n_subj", "n_item", "n_trials_scheduled")]
  range_run(a, x$scenarios, s, TRUE, workers, parallel_backend, x$screen)
}

range_run <- function(a, scenarios, s, verify, workers, backend, screen = NULL) {
  ids <- seq_len(nrow(a))
  keep <- if (is.null(screen)) ids else setdiff(ids, screen$id[screen$status == "fail"])
  if (length(keep)) {
    col <- s$spec$effect_col
    dgps <- scenario_dgps(s$spec$dgp, s$spec$contrast_weights, effect_diffs_pp = scenarios$truth_pp)
    specs <- lapply(dgps, specify_target, effect = col, scale = "pp",
                    power_min = s$power_min, alpha = s$alpha, prob_se_method = "joint_delta")
    actual <- vapply(specs, "[[", numeric(1), "true_prob_diff_pp")
    if (any(!is.finite(actual) | abs(actual - scenarios$truth_pp) > 1e-6))
      cli::cli_abort("Recalibration did not recover every requested marginal contrast.")
  }
  if (is.null(screen)) {
    screen <- range_stage(ids, a, scenarios, specs, s, FALSE, workers, backend)
    keep <- setdiff(ids, screen$id[screen$status == "fail"])
  }
  verification <- if (verify && length(keep)) {
    range_stage(keep, a, scenarios, specs, s, TRUE, workers, backend)
  } else screen[FALSE, ]
  out <- c(range_summary(a, screen, verification),
           list(stage = if (verify) "verified" else "screen",
                scenarios = scenarios, screen = screen, verification = verification))
  range_result(out, s)
}

range_result <- function(out, s) {
  out$key <- validation_key(out, s)
  out$settings <- s
  structure(out, class = "glmmplanr_range")
}

check_range_result <- function(x) {
  if (!identical(x$key, validation_key(x[setdiff(names(x), c("key", "settings"))], x$settings)))
    cli::cli_abort("The effect-range results or settings have changed. Use the original result.")
}

# Use only each pair's last stage. Older saved searches have the bounds
# but lack separate status columns for decisions and valid fits.
range_evidence <- function(x) {
  s <- x$settings
  v <- x$verification
  r <- rbind(x$screen[!x$screen$id %in% v$id, ], v)
  target <- r$role == "target"
  goal <- switch(s$goal, difference = "detection", equivalence = "equivalence",
                 both = "joint_success")
  checks <- data.frame(id = r$id, truth_pp = r$truth_pp,
    check = ifelse(target, goal, r$role), count = r$count, nsim = r$nsim,
    n_invalid = r$nsim - r$n_valid, lo = r$lo, hi = r$hi,
    rule = ifelse(target, "minimum", "maximum"),
    limit = ifelse(target, s$power_min, s$max_error))
  validity <- checks
  validity$check <- "valid_fit"
  validity$count <- r$n_valid
  validity$lo <- r$valid_lo
  validity$hi <- r$valid_hi
  validity$rule <- "minimum"
  validity$limit <- s$min_valid_rate
  d <- rbind(checks, validity)
  # Each check uses the same denominator and tail area across its points.
  d <- d[order(d$id, match(d$check, unique(d$check)),
               ifelse(d$rule == "minimum", d$lo, -d$hi)), ]
  d <- d[!duplicated(d[c("id", "check")]), ]
  a <- x$candidates[d$id, ]
  d$stage <- ifelse(d$id %in% v$id, "verification", "screen")
  d$rate <- d$count / d$nsim
  d$status <- range_bound_status(d$lo, d$hi, d$rule == "minimum", d$limit)
  data.frame(a[c("n_subj", "n_item", "n_trials_scheduled")],
             allocation_status = a$status, d[c("stage", "check", "truth_pp", "count",
             "nsim", "n_invalid", "rate", "lo", "hi", "rule", "limit", "status")], row.names = NULL)
}

range_issues <- function(d) {
  labels <- c(detection = "detection minimum", equivalence = "equivalence success minimum",
              joint_success = "joint success minimum", false_positive = "false positive cap",
              false_equivalence = "false equivalence cap", valid_fit = "valid fit minimum")
  describe <- function(rows, action) {
    if (!any(rows)) return(NULL)
    counts <- table(d$check[rows])
    sprintf("%d %s %s the %s.", counts, ifelse(counts == 1, "pair", "pairs"),
            action, labels[names(counts)])
  }
  c(describe(d$stage == "screen" & d$status == "fail", "failed screening on"),
    describe(d$stage == "verification" & d$status == "fail", "failed verification on"),
    describe(d$allocation_status == "indeterminate" & d$status == "indeterminate",
             "remained indeterminate on"))
}

range_report <- function(x) {
  check_range_result(x)
  if (identical(x$stage, "preview")) return(range_preview_report(x))
  s <- x$settings
  g <- s$spec$dgp
  weights <- s$spec$contrast_weights
  weights[abs(weights) < 1e-12] <- 0
  tests <- c(if (s$goal != "equivalence") sprintf("detect a difference at two-sided alpha %g", s$alpha),
             if (s$goal != "difference") sprintf("establish equivalence within +/-%g pp at one-sided alpha %g",
                                                  s$margin_pp, s$equivalence_alpha))
  a <- x$optimal
  tab <- x$candidates
  retained <- sum(tab$status == "retained")
  checked <- length(unique(x$verification$id))
  issues <- range_issues(range_evidence(x))
  if (retained + checked > 0) {
    tail <- range_tail(s$mc_conf_level, (retained + checked) * nrow(x$scenarios))
    minimum <- range_best_case(s, tail)
  }
  if (!is.null(a)) {
    tied <- tab[tab$status == "confirmed" & tab$n_trials_scheduled == a$n_trials_scheduled, ]
  }
  paste(c(
    sprintf("Experimental GLMM search for %s at %s pp.", s$spec$effect_col,
            paste(x$scenarios$truth_pp[x$scenarios$role == "target"], collapse = ", ")),
    parameter_description(g),
    sprintf("Starting probabilities (%s), guessing floor %g. Marginal contrast weights (%s).",
            format_cell_probs(g$target_cell_probs), g$chance, format_cell_probs(weights)),
    "Regularized Laplace estimation with joint delta standard errors.",
    sprintf("The goal is to %s. Minimum success %g, maximum error %g, minimum valid fraction %g.",
            paste(tests, collapse = " and, in the same study, "), s$power_min, s$max_error, s$min_valid_rate),
    sprintf("Error checks at %s pp. Invalid fits count as target misses and potential errors at controls.",
            paste(x$scenarios$truth_pp[x$scenarios$role != "target"], collapse = ", ")),
    if (identical(x$stage, "screen")) c(
      sprintf("Screening only. %d allocations screened (%d per point, seed %d), %d retained. No independent verification.",
              nrow(tab), s$nsim, s$seed, retained),
      if (retained) sprintf("Planned verification at %d per point requires %.0f fresh fits.",
                           s$nsim_verify, as.double(retained) * nrow(x$scenarios) * s$nsim_verify),
      if (retained && length(s$missing_levels))
        sprintf("Specify %s explicitly to verify. Changed thresholds require a new screen.",
                paste(s$missing_levels, collapse = ", "))
    ) else c(
      sprintf("Screened %d candidate pairs (%d per point, seed %d).", nrow(tab), s$nsim, s$seed),
      if (checked) sprintf("%d independently checked (%d per point).", checked, s$nsim_verify),
      sprintf("Confirmed %d, indeterminate %d, failed verification %d, screened out %d.",
              sum(tab$status == "confirmed"), sum(tab$status == "indeterminate"),
              sum(tab$status == "fail"), sum(tab$status == "screened_out")),
      if (is.null(a)) "No allocation confirmed." else c(
        sprintf("Among confirmed pairs, %d participants x %d items gives the fewest scheduled trials (%d). Minimum success lower bound %.4f at %g pp, maximum error upper bound %.4f at %g pp, minimum valid lower bound %.4f.",
                a$n_subj, a$n_item, a$n_trials_scheduled, a$power_lo, a$worst_pp,
                a$error_hi, a$error_pp, a$valid_lo),
        if (nrow(tied) > 1L)
          sprintf("Other confirmed pairs with the same trial count include %s. The first pair uses the fewest items.",
                  paste(sprintf("%d participants x %d items", tied$n_subj[-1], tied$n_item[-1]),
                        collapse = ", ")))
    ),
    if (all(tab$status == "screened_out")) "All pairs were screened out before verification.",
    if (retained + checked > 0 && s$nsim_verify < minimum)
      sprintf("The verification budget cannot confirm a pair. Even perfect outcomes require %.0f simulations per point with %d retained.",
              minimum, retained + checked),
    issues,
    if (length(issues) > 1L) "A pair can appear in several counts.",
    if (length(issues)) "Use summary(x, details = TRUE) to see the limiting checks.",
    sprintf("Screening uses pointwise %g%% Monte Carlo bounds and can miss feasible pairs.", 100 * s$mc_conf_level),
    if (checked) sprintf("Verification uses simultaneous %g%% Monte Carlo bounds.", 100 * s$mc_conf_level),
    "Results apply only to the tested points and allocations."
  ), collapse = "\n")
}

#' @rdname plan_effect_range
#' @export
print.glmmplanr_range <- function(x, ...) {
  report_plan(x)
  invisible(x)
}

#' @rdname plan_effect_range
#' @export
summary.glmmplanr_range <- function(object, ..., details = FALSE) {
  check_range_result(object)
  if (!rlang::is_bool(details)) cli::cli_abort("{.arg details} must be TRUE or FALSE.")
  if (details) {
    if (identical(object$stage, "preview"))
      cli::cli_abort("A preview has no simulated results. Use {.fn summary} without {.arg details} for budgets.")
    return(range_evidence(object))
  }
  if (identical(object$stage, "preview")) object$budget else object$candidates
}

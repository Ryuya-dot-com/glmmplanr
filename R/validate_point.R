# Bounds for the same scheduled cell means used to generate responses.
# Before a schedule exists use an outer envelope over possible lapse rates.
probability_support <- function(dgp, weights, envelope = FALSE) {
  g <- dgp$chance
  a <- dgp$position_distribution
  floor_p <- g
  ceiling_p <- 1
  if (!is.null(a)) {
    rate <- drop(a$weights %*% a$lapse)
    floor_p <- g + rate * (a$q - g)
    ceiling_p <- 1 - rate * (1 - a$q)
  } else if (envelope && !is.null(dgp$trial_process)) {
    rate <- dgp$trial_process$lapse
    q <- lapse_success(dgp)
    floor_p <- min(g + rate * (q - g))
    ceiling_p <- max(1 - rate * (1 - q))
  }
  positive <- pmax(weights, 0)
  negative <- pmin(weights, 0)
  list(floor = floor_p, ceiling = ceiling_p,
       lower = sum(positive * floor_p) + sum(negative * ceiling_p),
       upper = sum(positive * ceiling_p) + sum(negative * floor_p))
}

probability_contrast_null_status <- function(dgp, weights, scale, prob_estimand = "marginal") {
  if (identical(scale, "logit")) {
    return(list(ok = TRUE, kind = "ok", reason = NULL))
  }
  weights <- align_cell_weights(dgp$design, weights, arg = "weights")
  if (!(any(weights > 0) && any(weights < 0))) {
    return(list(
      ok = FALSE,
      kind = "single_sign",
      reason = "An absolute probability target has no between-condition null difference."
    ))
  }
  w_scale <- max(abs(weights))
  w_unit <- weights / w_scale
  g <- dgp$chance
  support <- probability_support(dgp, w_unit)
  lower_u <- support$lower
  upper_u <- support$upper
  mult <- if (identical(scale, "pp")) 100.0 else 1.0
  lower <- lower_u * w_scale * mult
  upper <- upper_u * w_scale * mult
  fmt_b <- if (min(abs(c(lower, upper))) >= 0.01 && max(abs(c(lower, upper))) < 1e4) "%.2f" else "%.4g"
  if (lower_u >= 0.0 || upper_u <= 0.0) {
    return(list(
      ok = FALSE,
      kind = "zero_unattainable",
      lower = lower,
      upper = upper,
      reason = sprintf(
        paste0("Zero is outside the attainable probability contrast (", fmt_b, " to ", fmt_b, " %s) for chance = %.4g and the supplied contrast weights."),
        lower, upper, scale, g
      )
    ))
  }
  X <- dgp$design$X_cells
  direction <- tryCatch(drop(qr.solve(X, w_unit)), error = function(e) NULL)
  if (is.null(direction) || any(!is.finite(direction))) {
    return(list(
      ok = FALSE,
      kind = "zero_unattainable",
      reason = "Zero is outside the attainable probability contrast for this design and weights."
    ))
  }
  contrast_at <- function(shift) {
    trial <- dgp
    trial$beta <- dgp$beta + shift * direction
    true_prob_effect(trial, w_unit, prob_estimand)
  }
  limit <- 1.0
  while (limit < 1024.0 && (contrast_at(-limit) >= 0.0 || contrast_at(limit) <= 0.0)) {
    limit <- 2.0 * limit
  }
  f_lo <- contrast_at(-limit)
  f_hi <- contrast_at(limit)
  if (!is.finite(f_lo) || !is.finite(f_hi) || !(f_lo < 0.0 && f_hi > 0.0)) {
    return(list(
      ok = FALSE,
      kind = "numerical_boundary",
      lower = lower,
      upper = upper,
      reason = sprintf(
        paste0("Zero lies within or on the machine-precision boundary of the contrast range (", fmt_b, " to ", fmt_b, " %s), where a zero-contrast null cannot be bracketed reliably in double precision for chance = %.4g and these extreme relative weights."),
        lower, upper, scale, g
      )
    ))
  }
  rt <- tryCatch(
    stats::uniroot(contrast_at, c(-limit, limit), f.lower = f_lo, f.upper = f_hi, tol = .Machine$double.eps, maxiter = 2000L),
    error = function(e) NULL
  )
  if (is.null(rt) || !is.finite(rt$root)) {
    return(list(
      ok = FALSE,
      kind = "numerical_boundary",
      lower = lower,
      upper = upper,
      reason = "Zero lies too close to the probability boundary for reliable double-precision null calibration under these extreme relative weights."
    ))
  }
  trial_null <- dgp
  trial_null$beta <- dgp$beta + rt$root * direction
  p_null <- dgp_cell_probabilities(trial_null, "marginal")
  resid_tol <- min(1e-8, 0.01 * min(-lower_u, upper_u))
  unit_null_resid <- abs(true_prob_effect(trial_null, w_unit, prob_estimand))
  if (!is.finite(unit_null_resid) || unit_null_resid > resid_tol || any(p_null <= support$floor | p_null >= support$ceiling)) {
    return(list(
      ok = FALSE,
      kind = "numerical_boundary",
      lower = lower,
      upper = upper,
      reason = sprintf(
        paste0("In double precision, the required null probabilities round to their limits. Zero lies within the theoretical contrast range (", fmt_b, " to ", fmt_b, " %s) for chance = %.4g."),
        lower, upper, scale, g
      )
    ))
  }
  list(ok = TRUE, kind = "ok", reason = NULL, limit = limit, direction = direction, shift = rt$root)
}

prob_target_kind <- function(spec) {
  w <- spec$contrast_weights
  if (length(w) == 0L ||
      (all(is.finite(w)) && all(w >= -1e-12) && abs(sum(w) - 1.0) <= 1e-8)) {
    return("absolute")
  }
  if (all(is.finite(w)) && any(abs(w) > 0)) {
    w_u <- w / max(abs(w))
    if (any(w_u > 0) && any(w_u < 0) && abs(sum(w_u)) <= 1e-8) {
      return("difference")
    }
  }
  "weighted_contrast"
}

can_define_null_target <- function(spec) {
  if (!is.null(spec$has_null_target)) return(isTRUE(spec$has_null_target))
  if (identical(spec$scale, "logit")) return(TRUE)
  if (!is.null(spec$dgp)) {
    est <- if (is.null(spec$prob_estimand)) "marginal" else spec$prob_estimand
    return(probability_contrast_null_status(spec$dgp, spec$contrast_weights, spec$scale, est)$ok)
  }
  w <- spec$contrast_weights
  all(is.finite(w)) && any(w > 0) && any(w < 0)
}

null_target_spec <- function(spec) {
  dgp <- spec$dgp
  X <- dgp$design$X_cells
  if (spec$scale == "logit") {
    dgp$beta[[spec$effect_col]] <- 0
  } else {
    w <- align_cell_weights(dgp$design, spec$contrast_weights, arg = "contrast_weights")
    if (!any(w > 0) || !any(w < 0)) {
      cli::cli_abort(c(
        "A probability-scale null requires finite contrast weights of both signs (a difference between conditions).",
        "i" = "For a single-condition or absolute probability precision target, validate interval coverage and width attainment under the planned condition via {.fn validate_design_point} or {.fn evaluate_design_point}."
      ))
    }
    null_st <- probability_contrast_null_status(dgp, w, spec$scale, spec$prob_estimand)
    if (!null_st$ok) {
      cli::cli_abort(null_st$reason)
    }
    dgp$beta <- dgp$beta + null_st$shift * null_st$direction
  }
  cells <- dgp$design$cells$cell_name
  dgp$mu_cells <- stats::setNames(drop(X %*% dgp$beta), cells)
  dgp$target_cell_probs <- dgp$achieved_cell_probs <-
    stats::setNames(dgp_cell_probabilities(dgp, "marginal"), cells)
  spec$dgp <- dgp
  spec$true_beta <- unname(dgp$beta[[spec$effect_col]])
  spec$true_prob_diff <- true_prob_effect(dgp, spec$contrast_weights, spec$prob_estimand)
  spec$true_prob_diff_pp <- 100 * spec$true_prob_diff
  spec$true_effect_target <- switch(spec$scale, logit = spec$true_beta,
    prob = spec$true_prob_diff, pp = spec$true_prob_diff_pp)
  if (identical(spec$scale, "logit") && abs(spec$true_effect_target) > 1e-8) {
    cli::cli_abort("Failed to calibrate a zero target contrast.")
  }
  spec$calibrated_null <- TRUE
  spec
}

#' Check One Allocation Before Recruiting
#'
#' @description
#' Can the selected plan meet the study target while keeping false positives
#' under control? Use a fresh seed and limits chosen before the check.
#' Start with `print(check)` or `summary(check)$decision`.
#'
#' * `meets_limits` means this allocation passed the specified checks under
#'   the supplied assumptions. Check any remaining scenarios and constraints.
#' * `hold` means evidence is missing or inconclusive. Inspect the reason
#'   before changing participant or item counts. Omitting `limits` prevents
#'   a positive decision.
#' * `revise` means a check failed. Review the model if coverage is poor.
#'   Reconsider allocations if the power target failed.
#'
#' **Which limit applies?** Check the observed fraction of valid fits
#' in each condition against `min_valid_rate`. For conditional rates,
#' the higher of the target and validation minima applies to both
#' null and planned conditions. Among valid intervals
#' under the planned effect, the lower confidence bound for coverage must
#' reach `min_coverage`. Under a zero effect, the upper bound for false
#' positives must stay at or below `max_null_detection`.
#'
#' Run `example("validate_design_point")` to check one allocation without
#' searching. The example uses the widths of two assumed 95% probability
#' ranges to set the participant and item intercept SDs. Their endpoints
#' can shift during calibration. Use [calibrate_dgp()] for details.
#' The short example illustrates the output. For an editable script
#' with 500 simulations per condition and a different seed, open
#' `system.file("examples", "one-allocation.R", package = "glmmplanr")`.
#' Pass the complete result to [report_plan()] to report the current limits.
#'
#' @details
#' Evaluates the complete analysis specified by `spec` under the planned
#' effect and, where available, a zero null on the same target scale, using
#' disjoint random streams. For a probability target the null shifts the
#' latent cell logits along the contrast weights until the weighted sum of
#' probabilities is zero, holding the covariance structure fixed. For a logit
#' target it sets the focal coefficient to zero. If the analysis fits an
#' ordinary logit despite a positive guessing floor, the generating coefficient
#' need not equal the fitted model's target. For that logit target, the
#' overall decision cannot be `meets_limits`.
#'
#' The default failure policy counts failed fits as non-detections in both
#' conditions. This can lower both estimated power and false positives.
#' Under the conditional policy, detection uses only valid fits. Coverage
#' always uses valid fits. Inspect validity in each condition.
#' For partial item presentation (`items_per_subject`), validation conditions
#' on the fixed schedule determined by `design$item_seed` while drawing fresh
#' participant and item effects, missingness and responses. Evaluate multiple
#' `item_seed` values if item assignment will be re-randomized at execution.
#'
#' Use `summary(spec, nsim = 500)` to inspect the amount of work before
#' fitting. Set `verbose = TRUE` for progress and estimated time remaining.
#' A checkpoint resumes the prespecified check with the original seed and
#' limits. It cannot increase the budget or provide independent confirmation.
#' @inheritParams evaluate_design_point
#' @param nsim Number of simulated studies **per condition**. A design
#'   with a null and a planned condition uses `2 * nsim` studies.
#' @param seed Integer seed for fixed-size validation. Use a fresh seed for
#'   each independent confirmation. Validation uses alternating null and
#'   planned substreams of the initial stream, separate from search streams.
#'   Reusing a validation seed repeats the same simulation sequence.
#' @param true_target Optional numeric vector on `spec$scale` giving known true
#'   target values when a custom `data_fn` modifies the data-generating process
#'   (e.g., `c(null = 0, planned = 12)` or `c(planned = 12)`). Cannot be
#'   supplied when `data_fn` is `NULL`. When `data_fn` is supplied and
#'   `true_target` is `NULL`, `true_target` and `coverage` are set to `NA_real_`
#'   because the custom generator's true targets are unverified.
#' @param limits Optional named numeric vector of prespecified validation
#'   limits. Supply `min_valid_rate` (observed valid fraction in every
#'   condition), `min_coverage` (planned coverage lower bound among valid
#'   intervals), and, when a null exists, `max_null_detection` (upper bound
#'   on null detection under the specified failure policy). Use positive
#'   proportions with `max_null_detection` strictly below one. Omit that
#'   entry whenever no usable zero null exists. These checks leave the
#'   planned criterion and simulation unchanged.
#' @return A data frame of class `glmmplanr_validation` with two rows
#'   (`"null"` and `"planned"`) for logit targets and probability contrasts
#'   with a usable zero null. Only the `"planned"` row is returned for an
#'   absolute probability or any other probability target without a usable
#'   zero null. The columns include the true target, planned
#'   `decision_status` under the same denominator and criterion as
#'   [optimize_sample_size()], and the valid-fit count (`n_valid`).
#'   Read `detection` as the false positive rate under a verified zero
#'   null and as power under a nonzero planned effect. Among valid fits,
#'   `coverage` measures how often the interval contains the true target.
#'   The other rates are `width_attainment` (interval within the width limit),
#'   `joint_attainment` (detection and width in the same study), and
#'   `rope_attainment` (interval entirely outside the specified region).
#'   ROPE rates are missing when the region is unattainable or a probability
#'   target without a zero null has no explicit region. A zero planned effect
#'   has no power-based decision. Read its detection rate as Type I error.
#'   If the planned truth is unknown, detection is descriptive and power-based
#'   decisions are missing.
#'   Detection, coverage and attainment rates have pointwise Wilson Monte
#'   Carlo bounds ending in `_lo` and `_hi`. The validity check uses the
#'   observed fraction `valid_rate` directly.
#'   Without a width limit, width and joint attainment are unavailable.
#'   Coverage can still be evaluated when the true target is known.
#'   Response-pattern, singularity and refit counts follow [evaluate_design_point()].
#'   The `covariance_support` entry in the settings gives the rank of the
#'   map from free covariance entries to scheduled latent covariances before
#'   dropout. A rank deficit proves aliasing. Full rank does not establish
#'   identifiability from binary outcomes. The optional rank is omitted if
#'   the design would require more than two million basis entries.
#'   Use [plot.glmmplanr_validation()] to display these results. The
#'   `validation_settings` attribute includes the seed, target specification
#'   and limits. Save the complete result with [saveRDS()] for
#'   [summary.glmmplanr_validation()] and [report_plan()]. Save any custom
#'   generator separately. Use a fresh seed after selecting a candidate.
#' @examples
#' # Each of 48 learners answers each of 24 words once in a three-choice test.
#' accuracy <- c(incidental = .60, instruction = .70)
#' des <- design_crossed(list(learning = names(accuracy)), allocation = "latin_square")
#' schedule <- generate_design_schedule(des, n_subj = 48L, n_item = 24L)
#' print(schedule)
#' dgp <- calibrate_dgp(des, cell_probs = accuracy, chance = 1/3,
#'                      subj_prob_range = c(.40, .80), item_prob_range = c(.45, .75),
#'                      slope_sd_ratio = 0)
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80), prob_se_method = "joint_delta")
#' limits <- c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)
#' # This small run illustrates the decision fields. Choose a larger, prespecified
#' # budget and a fresh seed before using simulation results for recruitment.
#' per_condition <- 16L
#' print(summary(spec, nsim = per_condition))
#' check <- validate_design_point(spec, n_subj = 48L, n_item = 24L,
#'                                nsim = per_condition, seed = 31072L, limits = limits)
#' print(check)
#' review <- summary(check)
#' review[c("target_status", "decision", "reason")]
#' study_report <- report_plan(check, print_output = FALSE)
#' @export
validate_design_point <- function(
  spec,
  n_subj,
  n_item,
  nsim = 200L,
  seed = 2026L,
  data_fn = NULL,
  verbose = FALSE,
  true_target = NULL,
  limits = NULL,
  keep_estimates = FALSE,
  checkpoint = NULL,
  workers = 1L
) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("validate_design_point", environment(), match.call()))
  }
  if (!inherits(spec, "glmmplanr_spec")) cli::cli_abort("Supply a target specification.")
  if (!is.null(data_fn) && !is.function(data_fn)) {
    cli::cli_abort("{.arg data_fn} must be NULL or a function of {.code (schedule, spec)}.")
  }
  if (!is.null(true_target) && is.null(data_fn)) {
    cli::cli_abort(
      "{.arg true_target} can only be supplied with a custom {.arg data_fn}; built-in simulations use the calibrated truth in {.arg spec}."
    )
  }
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  n_subj <- validate_positive_int(n_subj, "n_subj", 1L)
  n_item <- validate_positive_int(n_item, "n_item", 1L)
  nsim <- validate_positive_int(nsim, "nsim", 1L)
  workers <- point_workers(workers, nsim, spec$engine, data_fn)
  seed <- validate_integer_seed(seed, "seed")
  schedule <- generate_design_schedule(spec$dgp$design, n_subj, n_item)
  support <- covariance_support(schedule$trials, spec$dgp$design, spec$analysis_re)
  if (!is.null(spec$dgp$trial_process)) spec <- schedule_target(spec, schedule)
  validation <- validation_streams(seed, nsim)
  has_null <- can_define_null_target(spec)
  if (!is.null(limits)) {
    required <- c("min_valid_rate", "min_coverage", if (has_null) "max_null_detection")
    if (!is.numeric(limits) || !is.null(dim(limits)) || anyDuplicated(names(limits)) ||
        !setequal(names(limits), required) || any(!is.finite(limits)) ||
        any(limits <= 0 | limits > 1) || (has_null && limits[["max_null_detection"]] == 1)) {
      cli::cli_abort("{.arg limits} must give one positive proportion for each of {.val {required}}. The null ceiling must be below one.")
    }
  }
  if (has_null) {
    specs <- list(null = null_target_spec(spec), planned = spec)
  } else {
    p_kind <- prob_target_kind(spec)
    null_st_v <- probability_contrast_null_status(
      spec$dgp, spec$contrast_weights, spec$scale,
      if (is.null(spec$prob_estimand)) "marginal" else spec$prob_estimand
    )
    if (identical(p_kind, "absolute")) {
      cli::cli_inform(c(
        "i" = "Target {.val {spec$effect_input}} on the {.val {spec$scale}} scale estimates an absolute probability rather than a between-condition difference.",
        "i" = "No zero-difference null applies; validating interval coverage and width attainment under the {.val planned} condition only."
      ))
    } else if (identical(null_st_v$kind, "numerical_boundary")) {
      cli::cli_inform(c(
        "i" = "{null_st_v$reason}",
        "i" = "Validating precision and coverage under the {.val planned} condition only."
      ))
    } else {
      cli::cli_inform(c(
        "i" = "Zero lies outside the attainable probability contrast for {.val {spec$effect_input}} on the {.val {spec$scale}} scale.",
        "i" = "No zero-contrast null exists under this guessing floor and weights; validating precision and coverage under the {.val planned} condition only."
      ))
    }
    specs <- list(planned = spec)
  }
  true_targets <- resolve_validation_truth(true_target, specs, data_fn, spec$scale)
  if (!is.null(checkpoint))
    open_checkpoint(checkpoint, spec, data_fn, spec$engine,
                    list("validation", n_subj, n_item, nsim, seed, limits, names(specs)))
  if (verbose || interactive()) {
    work <- summary(spec, nsim = nsim)
    if (verbose || work$bootstrap_refits > 0)
      cli::cli_inform("Planned studies: {work$studies}. Bootstrap refits if all primary fits succeed: {work$bootstrap_refits}.")
  }
  if (workers > 1L && start_point_pool(workers))
    on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)
  rows <- lapply(seq_along(specs), function(i) {
    cond_nm <- names(specs)[i]
    sp <- specs[[i]]
    tt_i <- unname(true_targets[[cond_nm]])
    if (isTRUE(verbose)) {
      cli::cli_inform("Validating {.val {cond_nm}} condition at ({n_subj} x {n_item})...")
    }
    ev <- evaluate_design_point(
      sp, n_subj, n_item, nsim,
      stream_seeds = validation[[cond_nm]],
      workers = workers,
      data_fn = data_fn,
      verbose = verbose,
      keep_estimates = keep_estimates,
      checkpoint = if (!is.null(checkpoint)) file.path(checkpoint, cond_nm),
      true_target = if (is.null(data_fn)) NULL else tt_i
    )
    cover <- if (is.finite(ev$coverage)) {
      wilson_mc_ci(round(ev$coverage * ev$n_valid), ev$n_valid, sp$mc_conf_level)
    } else {
      c(lo = NA_real_, hi = NA_real_)
    }
    row <- data.frame(
      condition = cond_nm,
      scale = sp$scale,
      true_target = tt_i,
      nsim = nsim,
      n_valid = ev$n_valid,
      valid_rate = ev$valid_rate,
      decision_status = if (identical(cond_nm, "planned")) ev$decision_status else NA_character_,
      detection = ev$power,
      detection_lo = if (is.na(ev$power)) NA_real_ else ev$power_mc_lo,
      detection_hi = if (is.na(ev$power)) NA_real_ else ev$power_mc_hi,
      coverage = ev$coverage,
      coverage_lo = unname(cover["lo"]),
      coverage_hi = unname(cover["hi"]),
      width_attainment = ev$aipe_prob,
      width_attainment_lo = if (is.na(ev$aipe_prob)) NA_real_ else ev$aipe_mc_lo,
      width_attainment_hi = if (is.na(ev$aipe_prob)) NA_real_ else ev$aipe_mc_hi,
      joint_attainment = ev$joint_prob,
      joint_attainment_lo = if (is.na(ev$joint_prob)) NA_real_ else ev$joint_mc_lo,
      joint_attainment_hi = if (is.na(ev$joint_prob)) NA_real_ else ev$joint_mc_hi,
      rope_attainment = ev$rope_excl_prob,
      rope_attainment_lo = if (is.na(ev$rope_excl_prob)) NA_real_ else ev$rope_mc_lo,
      rope_attainment_hi = if (is.na(ev$rope_excl_prob)) NA_real_ else ev$rope_mc_hi,
      top_error_reason = ev$top_error_reason,
      singular_rate = ev$singular_rate,
      ev[fit_count_columns],
      ev[pattern_columns],
      stringsAsFactors = FALSE
    )
    if (keep_estimates) attr(row, "estimates") <- attr(ev, "estimates")
    row
  })
  zero_truth_verified <- stats::setNames(vapply(names(specs), function(cnm) {
    sp_c <- specs[[cnm]]
    tt_c <- unname(true_targets[[cnm]])
    override <- if (!is.null(data_fn)) list(target = tt_c)
    identical(detection_label(sp_c, tt_c, override), "Type I error")
  }, logical(1L)), names(specs))
  null_verified <- if ("null" %in% names(zero_truth_verified)) {
    isTRUE(zero_truth_verified[["null"]])
  } else {
    FALSE
  }
  design <- spec$dgp$design
  # These formulas only reference design columns. Do not save their construction frames.
  for (key in c("fixed_rhs", "subj_rhs", "item_rhs", "testlet_rhs")) {
    if (!is.null(design[[key]])) environment(spec$dgp$design[[key]]) <- baseenv()
  }
  if (keep_estimates) {
    estimates <- stats::setNames(lapply(rows, attr, "estimates"), names(specs))
    for (i in seq_along(rows)) attr(rows[[i]], "estimates") <- NULL
  }
  out <- do.call(rbind, rows)
  settings <- list(n_subj = n_subj, n_item = n_item, covariance_support = support,
      seed = seed, spec = spec, custom_data = !is.null(data_fn), limits = limits,
      items_per_subject = if (is.null(design$items_per_subject)) n_item else design$items_per_subject,
      has_null = has_null, null_verified = null_verified,
      zero_truth_verified = zero_truth_verified,
      alpha = spec$alpha, mc_conf_level = spec$mc_conf_level,
      failure_policy = spec$failure_policy, criterion = spec$criterion, power_min = spec$power_min,
      ci_width = spec$ci_width, ci_assurance = spec$ci_assurance, rope = spec$rope)
  if (keep_estimates) settings$estimates <- estimates
  structure(out, class = c("glmmplanr_validation", "data.frame"),
    validation_settings = settings, validation_key = validation_key(out, settings))
}

resolve_validation_truth <- function(true_target, specs, data_fn, scale) {
  cond_nms <- names(specs)
  if (is.null(true_target)) {
    if (is.null(data_fn)) {
      return(vapply(specs, `[[`, numeric(1L), "true_effect_target"))
    }
    cli::cli_inform(c(
      "i" = "Custom {.arg data_fn} supplied without {.arg true_target}: true target effects are unverified ({.code NA}), so coverage is {.code NA} and null-row detection is not labeled as nominal Type I error.",
      "i" = "Supply {.arg true_target} on the {.val {scale}} scale (e.g., {.code c(null = 0, planned = ...)} or {.code c(planned = ...)}) when the custom generator's true targets are known."
    ))
    return(stats::setNames(rep(NA_real_, length(cond_nms)), cond_nms))
  }
  if ((!is.numeric(true_target) && !all(is.na(true_target))) ||
      !is.null(dim(true_target)) || !length(true_target) ||
      any(!is.na(true_target) & !is.finite(as.numeric(true_target)))) {
    cli::cli_abort("{.arg true_target} must contain finite numbers (or NA) on the {.val {scale}} scale.")
  }
  nms <- names(true_target)
  if (!is.null(nms) && any(nzchar(nms))) {
    if (any(!nzchar(nms)) || anyDuplicated(nms) || !all(nms %in% cond_nms)) {
      cli::cli_abort("Names of {.arg true_target} must be unique entries from {.val {cond_nms}}.")
    }
    out <- stats::setNames(rep(NA_real_, length(cond_nms)), cond_nms)
    out[nms] <- as.numeric(true_target)
    return(out)
  }
  if (length(true_target) != length(cond_nms)) {
    cli::cli_abort(
      "Supply {.arg true_target} of length {length(cond_nms)} matching {.val {cond_nms}}, or a named vector (e.g., {.code c(planned = ...)} or {.code c(null = 0, planned = ...)})."
    )
  }
  stats::setNames(as.numeric(true_target), cond_nms)
}

# Rank of the linear map from free covariance entries to the covariance
# of the scheduled latent predictors. Pool identical rows by cell pair
# and by the exact set of shared grouping factors.
covariance_support <- function(trials, design, re) {
  m <- design$n_cells
  ids <- trials[c("subj_id", "item_id", if (design$has_testlet) "testlet_id")]
  z <- list(design$Z_subj_cells, design$Z_item_cells)
  if (design$has_testlet) z[[3L]] <- design$Z_testlet_cells
  if (re == "intercept_only") z <- lapply(z, function(x) matrix(1, m, 1L))
  q <- vapply(z, ncol, integer(1))
  p <- sum(if (re == "maximal") q * (q + 1) / 2 else q)
  bits <- 2L^(seq_along(z) - 1L)
  masks <- rev(seq_len(sum(bits)))
  # Bound memory for this optional diagnostic on high-dimensional designs.
  if (m^2 * length(masks) * p > 2e6) return(c(rank = NA_real_, parameters = p))
  counts <- vector("list", length(masks))
  rows <- list()
  for (mask in masks) {
    shared <- bitwAnd(mask, bits) != 0L
    groups <- Reduce(function(a, b) {
      key <- as.double(a) + (as.double(b) - 1) * max(a)
      match(key, unique(key))
    }, ids[shared])
    # Count cell pairs within each group without forming an N by N matrix.
    tab <- table(groups, factor(trials$cell_id, levels = seq_len(m)))
    pairs <- crossprod(tab)
    for (more in masks[masks > mask & bitwAnd(masks, mask) == mask])
      pairs <- pairs - counts[[more]]
    counts[[mask]] <- pairs
    ij <- which(upper.tri(pairs, diag = TRUE) & pairs > 0, arr.ind = TRUE)
    if (!nrow(ij)) next
    rows[[length(rows) + 1L]] <- do.call(cbind, lapply(seq_along(z), function(h) {
      A <- z[[h]][ij[, 1], , drop = FALSE] * shared[h]
      B <- z[[h]][ij[, 2], , drop = FALSE]
      if (re != "maximal" || q[h] == 1L) return(A * B)
      k <- which(lower.tri(diag(q[h])), arr.ind = TRUE)
      cbind(A * B, A[, k[, 1], drop = FALSE] * B[, k[, 2], drop = FALSE] +
                     B[, k[, 1], drop = FALSE] * A[, k[, 2], drop = FALSE])
    }))
  }
  c(rank = qr(do.call(rbind, rows))$rank, parameters = p)
}

# Bind the validation rows to the settings that produced them. Never attach
# evidence from a different condition, analysis or candidate by row position.
validation_key <- function(x, settings) {
  # rlang hashes environment addresses, which change in a fresh R session.
  for (key in c("fixed_rhs", "subj_rhs", "item_rhs", "testlet_rhs")) {
    if (!is.null(settings$spec$dgp$design[[key]]))
      attr(settings$spec$dgp$design[[key]], ".Environment") <- NULL
  }
  rlang::hash(list(settings, lapply(x, identity)))
}

# Recheck older saved validations before interpreting a detection rate as power.
validation_power_scope <- function(x, s, p) {
  if (!s$criterion %in% c("power", "both", "joint")) return("other")
  if (!is.finite(x$true_target[p])) return("unknown")
  if (isTRUE(s$zero_truth_verified[["planned"]]) || x$true_target[p] == 0) return("zero")
  "power"
}

#' Estimate the Work for One Independent Design Check
#'
#' Use `summary(spec, nsim = 500)` to preview the cost of 500 simulated
#' studies per condition. This call fits no models and consumes no random
#' numbers. Use [validate_design_point()] to run the check.
#'
#' @param object A target from [specify_target()].
#' @param ... Reserved for extensions.
#' @param nsim Positive integer. Enter the number of simulations you plan
#'   to run per condition. Omit this argument for a preview with 200 per
#'   condition. A value of zero is invalid.
#' @param seconds_per_simulation Optional measured elapsed seconds per
#'   simulated study including any refits. Use the same allocation, engine
#'   and interval method. For a trial run divide the elapsed seconds by
#'   the total number of attempted studies across conditions.
#' @return One row with the number of conditions, attempted studies, and
#'   bootstrap refits if each primary fit succeeds. A usable zero null adds
#'   a second condition. For schedule-dependent lapses this count is
#'   provisional until the allocation is specified. Only marginal probability
#'   targets using the bootstrap with a non-Stan engine incur bootstrap
#'   refits. Secondary analyses after singularity or a numerical failure
#'   can add work. The optional elapsed time is a linear projection.
#' @examples
#' d <- design_crossed(list(method = c("A", "B")))
#' g <- calibrate_dgp(d, c(A = .55, B = .65), subj_sd = .6, item_sd = .4)
#' spec <- specify_target(g, "method", scale = "pp")
#' # Planned and null conditions each use 500 studies. No studies run here.
#' summary(spec, nsim = 500L)
#' # With the default bootstrap, 1,000 successful studies require 99,000 refits.
#' @export
summary.glmmplanr_spec <- function(object, ..., nsim = 200L, seconds_per_simulation = NULL) {
  if (...length()) cli::cli_abort("Name {.arg nsim} and {.arg seconds_per_simulation} explicitly.")
  if (is.numeric(nsim) && length(nsim) == 1L && is.null(dim(nsim)) && isTRUE(nsim == 0)) {
    cli::cli_abort(c(
      "{.arg nsim} must be a positive integer.",
      "i" = "Enter the planned count per condition, e.g. {.code summary(spec, nsim = 500L)}.",
      "i" = "This summary fits no models and uses no random numbers."
    ))
  }
  nsim <- validate_positive_int(nsim, "nsim", 1L)
  if (!is.null(seconds_per_simulation) &&
      (!is.numeric(seconds_per_simulation) || length(seconds_per_simulation) != 1L ||
       !is.null(dim(seconds_per_simulation)) || !is.finite(seconds_per_simulation) ||
       seconds_per_simulation <= 0))
    cli::cli_abort("Supply positive elapsed seconds per simulated study.")
  conditions <- 1L + as.integer(can_define_null_target(object))
  total <- as.double(nsim) * conditions
  bootstrap <- object$scale != "logit" && object$prob_estimand == "marginal" &&
    object$engine != "stan_hmc" && identical(object$prob_se_method, "bootstrap")
  out <- data.frame(conditions = conditions, per_condition = nsim, studies = total,
                    bootstrap_refits = if (bootstrap) total * object$prob_boot else 0)
  if (!is.null(seconds_per_simulation))
    out$estimated_seconds <- total * seconds_per_simulation
  out
}

# Use the stored bounds. A joint target has its own count and interval.
validation_target_evidence <- function(x, s, p) {
  n <- if (s$failure_policy == "conditional") x$n_valid[p] else x$nsim[p]
  unit <- switch(x$scale[p], logit = "logit", pp = "pp", prob = "probability")
  width <- sprintf("width <= %g %s", s$ci_width, unit)
  show <- function(name, label, minimum) {
    value <- x[[name]][p]
    lo <- x[[paste0(name, "_lo")]][p]
    hi <- x[[paste0(name, "_hi")]][p]
    if (!length(minimum) || !length(value) || !length(lo) || !length(hi))
      return(paste(label, "unverified"))
    if (n == 0L) return(paste(label, "not estimable (0 eligible replications)"))
    if (!all(is.finite(c(value, lo, hi, minimum)))) return(paste(label, "unverified"))
    relation <- switch(classify_mc_threshold(lo, hi, minimum),
      pass = "lower bound reaches", fail = "upper bound below",
      indeterminate = "interval crosses")
    sprintf("%s %.2f%% (%.0f/%d), %g%% MC interval [%.2f%%, %.2f%%], %s the %g%% minimum",
      label, 100 * value, round(n * value), n, 100 * s$mc_conf_level,
      100 * lo, 100 * hi, relation, 100 * minimum)
  }
  scope <- validation_power_scope(x, s, p)
  precision <- paste0("Width attainment (", width, ")")
  if (scope %in% c("zero", "unknown")) {
    rate <- report_mc_rate(x$detection[p], n, x$detection_lo[p], x$detection_hi[p])
    note <- if (scope == "zero") {
      paste0("Type I error ", rate, ". Power is not defined at zero effect")
    } else paste0("Detection ", rate, ". Power requires a verified nonzero effect")
    return(switch(s$criterion,
      both = paste(note, show("width_attainment", precision, s$ci_assurance), sep = ". "),
      joint = paste0(note, ". Joint attainment cannot be assessed against a power target"),
      note))
  }
  switch(s$criterion,
    power = show("detection", "Detection", s$power_min),
    ci_width = show("width_attainment", precision, s$ci_assurance),
    both = paste(show("detection", "Detection", s$power_min),
                 show("width_attainment", precision, s$ci_assurance), sep = ". "),
    joint = show("joint_attainment", paste0("Joint attainment (detection and ", width, " in the same study)"), s$power_min),
    rope = show("rope_attainment", sprintf("ROPE exclusion [%g, %g] %s", s$rope[1], s$rope[2], unit),
                s$power_min))
}

validation_next_step <- function(check, n_valid, nsim, level) {
  failed <- names(check)[check == "fail"]
  if (any(n_valid == 0L) || any(grepl("valid fraction", failed)))
    return("Inspect missing observations and failed fits before changing the allocation.")
  if (any(failed %in% c("planned coverage", "null detection")))
    return("Review interval calibration and model assumptions before using the detection rate.")
  if ("power" %in% names(check))
    return("Use the zero-effect results to check false positives. Specify a nonzero effect to assess power.")
  if ("settings" %in% names(check))
    return("Recover the original specification and seed before interpreting the result.")
  if (any(check == "unverified"))
    return("Verify the missing target or validation evidence before interpreting the result.")
  if ("target" %in% failed)
    return("Revisit feasible allocations and the assumed effects and variation.")
  if (any(check == "unspecified"))
    return("Specify study-specific validation limits before confirming an allocation.")
  if (any(check == "indeterminate")) {
    # At p = 1/2 the Wilson half-width is z / (2 sqrt(n + z^2)).
    z <- stats::qnorm((1 + level) / 2)
    n <- ceiling(4 * as.double(nsim) + 3 * z^2)
    return(sprintf(paste(
      "Keep the allocation fixed while resolving simulation uncertainty.",
      "For one independent check with a fresh seed, %.0f eligible results per condition",
      "halve the worst-case Wilson half-width compared with %d.",
      "This precision example cannot guarantee a decision."), n, nsim))
  }
  "Check feasibility and all other required scenarios before adoption."
}

# Every conditional rate, including false positives, needs enough valid fits.
validation_min_valid <- function(settings) {
  max(0, settings$limits[["min_valid_rate"]],
      if (identical(settings$failure_policy, "conditional")) settings$spec$min_valid_rate)
}

#' Review the Evidence for a Participant and Item Allocation
#'
#' Read the overall `decision` alongside `target_status`. A design can pass
#' the planned target while its coverage or false-positive rate remains
#' uncertain. The summary uses the stored validation results.
#'
#' @param object A complete result from [validate_design_point()].
#' @param ... Reserved for method extensions.
#' @return One row for the candidate. `target_status` is the original
#'   planned-condition decision. `decision` combines that target with the
#'   supplied limits on the observed valid fractions, planned coverage
#'   among valid intervals and null detection where applicable.
#'   `meets_limits` means that all specified checks passed for this one
#'   scenario. `revise` indicates a failed check. `hold` indicates unresolved
#'   bounds, missing limits or unverified evidence with no established failure.
#'   `reason` lists outstanding checks. `target_evidence` gives the planned
#'   rates, counts, pointwise Monte Carlo intervals and thresholds used for
#'   the target. `next_step` suggests what to check first. For an unresolved
#'   bound it gives an example budget that halves the maximum Wilson interval
#'   half-width at the same confidence level. The reference denominator is
#'   the requested simulation count. Coverage and conditional rates require
#'   valid fits, so more attempts may be needed. Fix the new budget in advance.
#'   No simulations are run.
#' @details For `both`, detection and width have separate minimum rates.
#'   For `joint`, both events must occur in the same replication. At a zero
#'   planned effect, detection estimates Type I error. A power-dependent
#'   target has no decision at zero or when the true effect is unknown.
#'   Comparisons use unrounded bounds. Conditional rates use valid fits and
#'   require the stricter of the target and validation minima in every
#'   condition. The original object retains the unrounded rates, including
#'   `joint_attainment` and its bounds. The decision does not check recruitment
#'   constraints, justify the assumed effect, establish independence
#'   from a search, or adjust for selecting among candidates. Keep the full
#'   saved object for [report_plan()]. To compare designs, combine their
#'   summaries with `rbind(summary(first), summary(second))` so that each
#'   decision uses its own simulation counts and limits.
#' @examples
#' g <- dgp_from(from = "parameters", reference_data(kind = "study", "monaghan_2026"))
#' sp <- specify_target(g, "mapping:training", scale = "logit")
#' v <- validate_design_point(sp, 24, 12, nsim = 5L, seed = 914L,
#'   limits = c(min_valid_rate = .9, min_coverage = .925, max_null_detection = .075))
#' # Five simulations per condition illustrate how to read the decision.
#' # Report the fields from the full, prespecified validation of your design.
#' review <- summary(v)
#' review[c("target_status", "decision", "reason")]
#' writeLines(strwrap(review$next_step, width = 72))
#' @export
summary.glmmplanr_validation <- function(object, ...) {
  x <- object
  s <- attr(x, "validation_settings")
  key <- attr(x, "validation_key")
  rows <- c(if (isTRUE(s$has_null)) "null", "planned")
  if (is.null(s) || !identical(x$condition, rows) ||
      !all(c("true_target", "decision_status", "nsim", "n_valid", "valid_rate",
             "detection", "detection_lo", "detection_hi", "coverage", "coverage_lo",
             "coverage_hi", "scale") %in% names(x)) ||
      ((!is.null(key) || !is.null(s$spec)) && !identical(key, validation_key(x, s)))) {
    cli::cli_abort("Use the complete, unchanged result from {.fn validate_design_point}.")
  }
  sp <- s$spec
  if (!is.null(sp)) check_stored_target(sp)
  des <- sp$dgp$design
  p <- match("planned", rows)
  h <- match("null", rows)
  limits <- s$limits
  scope <- validation_power_scope(x, s, p)
  status <- if (scope %in% c("zero", "unknown")) NA_character_ else x$decision_status[p]
  check <- if (scope == "zero") c(power = "not applicable at zero effect") else
    c(target = if (is.na(status)) "unverified" else status)
  if (is.null(sp)) check["settings"] <- "unverified"
  for (i in which(x$valid_rate < validation_min_valid(s))) {
    check[paste(rows[i], "valid fraction")] <- "fail"
  }
  if (!is.finite(x$true_target[p])) {
    check["planned effect"] <- "unverified"
  }
  if (!is.null(sp) && sp$scale == "logit" && sp$analysis_link == "logit" && sp$dgp$chance > 0) {
    check["analysis coefficient"] <- "unverified"
  }
  if (is.null(limits)) {
    check["validation limits"] <- "unspecified"
  } else {
    if (is.finite(x$coverage_lo[p])) {
      check["planned coverage"] <- classify_mc_threshold(
        x$coverage_lo[p], x$coverage_hi[p], limits[["min_coverage"]])
    } else check["planned coverage"] <- "unverified"
    if (s$has_null) {
      ceiling <- limits[["max_null_detection"]]
      check["null detection"] <- if (!isTRUE(s$null_verified) || !is.finite(x$detection_hi[h])) {
        "unverified"
      } else if (x$detection_hi[h] <= ceiling) {
        "pass"
      } else if (x$detection_lo[h] > ceiling) "fail" else "indeterminate"
    }
  }
  outstanding <- check[check != "pass"]
  decision <- if (!length(outstanding)) "meets_limits" else if ("fail" %in% check) "revise" else "hold"
  scheduled <- if (is.null(des)) NA_integer_ else compute_scheduled_trials(des, s$n_subj, s$n_item)
  data.frame(n_subj = s$n_subj, n_item = s$n_item, items_per_subject = s$items_per_subject,
    k_subj = if (is.null(des)) NA_integer_ else des$k_subj,
    k_item = if (is.null(des)) NA_integer_ else des$k_item,
    trials_per_subject = scheduled / s$n_subj, scheduled = scheduled,
    expected = if (is.null(des)) NA_integer_ else compute_expected_trials(des, s$n_subj, s$n_item),
    seed = if (is.null(s$seed)) NA_integer_ else s$seed, nsim = x$nsim[p],
    engine = if (is.null(sp)) NA_character_ else sp$engine,
    analysis_re = if (is.null(sp)) NA_character_ else sp$analysis_re,
    effect = if (is.null(sp)) NA_character_ else sp$effect_input,
    scale = x$scale[p], true_target = x$true_target[p], criterion = s$criterion,
    planned_valid = x$valid_rate[p], null_valid = x$valid_rate[h],
    detection_lo = x$detection_lo[p], detection_hi = x$detection_hi[p],
    coverage_lo = x$coverage_lo[p], coverage_hi = x$coverage_hi[p],
    null_detection_lo = if (isTRUE(s$null_verified)) x$detection_lo[h] else NA_real_,
    null_detection_hi = if (isTRUE(s$null_verified)) x$detection_hi[h] else NA_real_,
    target_status = status, decision = decision,
    reason = if (length(outstanding)) paste(names(outstanding), outstanding, collapse = ", ") else "",
    target_evidence = validation_target_evidence(x, s, p),
    next_step = validation_next_step(check, x$n_valid, x$nsim[p], s$mc_conf_level),
    row.names = NULL)
}

validation_report <- function(x) {
  tab <- summary(x)
  s <- attr(x, "validation_settings")
  sp <- s$spec
  g <- sp$dgp
  des <- g$design
  unit <- switch(tab$scale, logit = "logit units", pp = "percentage points", prob = "probability units")
  header <- sprintf("Fixed-design validation for %d participants and %d items (%d items per participant).",
                    tab$n_subj, tab$n_item, tab$items_per_subject)
  if (is.null(sp)) {
    context <- "The saved result lacks its specification and seed. Provenance is unverified."
  } else {
    effect <- synthesis_effect(sp)
    group <- function(label, sd, R) {
      active <- sd > 0
      corr <- R[active, active, drop = FALSE]
      sprintf("%s SDs (%s)%s.", label, paste(sprintf("%s = %.5g", names(sd), sd), collapse = ", "),
        if (sum(active) > 1) paste0(", correlations in lower triangle order (",
          paste(signif(corr[lower.tri(corr)], 5), collapse = ", "), ")") else "")
    }
    context <- c(sprintf(paste("Seed %d. The %s allocation schedules %d trials (%g per participant)",
      "with %d expected observations under %g%% trial loss and %g%% participant dropout."),
      tab$seed, gsub("_", " ", des$allocation), tab$scheduled, tab$trials_per_subject, tab$expected,
      des$attrition * 100, dropout_rate(des) * 100),
      sprintf("Balance requires multiples of %d participants and %d items.", des$k_subj, des$k_item),
      if (isTRUE(des$transition_balance)) transition_description(),
      if (!is.null(des$items_per_subject)) sprintf("Fixed item allocation seed %d.", des$item_seed),
      parameter_description(g),
      if (is.null(g$source) && is.null(sp$reporting$assumption_source)) "Parameter source unspecified.",
      if (s$custom_data) "A custom generator was used. The following model describes its input assumptions.",
      effect$statement, effect$handoff$level_coding,
      if (!is.null(sp$reporting$assumption_source)) sprintf("Assumptions from %s.", sp$reporting$assumption_source),
      if (!is.null(sp$reporting$meaningful_difference)) sprintf("Meaningful difference of %s.", sp$reporting$meaningful_difference),
      sprintf("Baseline marginal cell probabilities (%s), guessing floor %g.",
              format_cell_probs(g$target_cell_probs), g$chance),
      group("Participant", g$tau_subj, g$R_subj), group("Item", g$tau_item, g$R_item),
      if (des$has_testlet) c(group("Testlet", g$tau_testlet, g$R_testlet),
        sprintf("Participant by testlet SD %.5g.", testlet_interaction_sd(g))),
      if (!is.null(g$trial_process)) trial_description(g),
      if (!is.null(g$trial_process$carryover)) c(
        if (!is.null(des$order_seed)) sprintf("Scheduled order seed %d.", des$order_seed),
        if (!is.null(des$max_run)) sprintf("Maximum run %d.", des$max_run),
        if (!is.null(des$block_size)) sprintf("Block size %d.", des$block_size),
        if (sp$scale == "logit") "The null sets the direct coefficient to zero. Scheduled accuracy can still differ."
        else "The probability target averages over scheduled predecessors and positions."),
      analysis_description(sp), sprintf("Singular fit policy %s.", sp$on_singular))
  }
  scope <- validation_power_scope(x, s, match("planned", x$condition))
  rule <- switch(s$criterion,
    power = sprintf("detection >= %g%%", 100 * s$power_min),
    ci_width = sprintf("width attainment >= %g%%", 100 * s$ci_assurance),
    both = sprintf("detection >= %g%% and width attainment >= %g%% separately",
                   100 * s$power_min, 100 * s$ci_assurance),
    joint = sprintf("detection and width attainment together >= %g%%", 100 * s$power_min),
    rope = sprintf("exclusion of [%g, %g] %s >= %g%%", s$rope[1], s$rope[2], unit, 100 * s$power_min))
  limits <- s$limits
  methods <- c(if (scope %in% c("zero", "unknown"))
      sprintf("The power target cannot be assessed. The interval level was %g%%.", 100 * (1 - s$alpha))
    else sprintf("The target was %s with %g%% intervals.", rule, 100 * (1 - s$alpha)),
    if (s$criterion %in% c("ci_width", "joint", "both")) sprintf("Width limit %g %s.", s$ci_width, unit),
    sprintf(paste("Pointwise %g%% Wilson Monte Carlo intervals use %s for attainment (%s policy)",
      "and valid intervals for coverage."), 100 * s$mc_conf_level,
      if (s$failure_policy == "effective") "all attempts" else "valid fits", s$failure_policy),
    if (s$failure_policy == "conditional" && !is.null(sp))
      sprintf("The conditional target requires %g%% valid fits in each condition.", 100 * sp$min_valid_rate),
    if (!is.null(limits)) sprintf(paste("Additional limits require at least %g%% valid fits in each condition",
      "and a planned coverage lower bound of at least %g%%."), 100 * limits[["min_valid_rate"]],
      100 * limits[["min_coverage"]]),
    if (!is.null(limits) && s$has_null)
      sprintf("Maximum null detection upper bound %g%%.", 100 * limits[["max_null_detection"]]),
    if (!is.null(s$covariance_support) && is.finite(s$covariance_support["rank"]))
      sprintf("Scheduled latent covariance rank %d of %d. Full rank alone does not establish precision.",
              s$covariance_support["rank"], s$covariance_support["parameters"]),
    if (!s$has_null) "No zero-contrast null was evaluated.")
  results <- vapply(seq_len(nrow(x)), function(i) {
    n <- if (s$failure_policy == "effective") x$nsim[i] else x$n_valid[i]
    rate <- function(name, denom = n) report_mc_rate(x[[name]][i], denom,
      x[[paste0(name, "_lo")]][i], x[[paste0(name, "_hi")]][i])
    null <- x$condition[i] == "null"
    paste(c(if (null) "Null input." else "Planned condition.",
      if (is.finite(x$true_target[i])) sprintf("True target %.6g %s.", x$true_target[i], unit) else
        "True target unverified.",
      report_interval_yield(x$n_valid[i], x$nsim[i], x$coverage[i]),
      if (!null) paste0(tab$target_evidence, "."),
      if (s$has_null && (null || (!s$criterion %in% c("power", "both") && !scope %in% c("zero", "unknown"))))
        paste0(if (isTRUE(s$zero_truth_verified[[x$condition[i]]]) || (null && isTRUE(s$null_verified)))
          "Type I error " else "Detection ",
                            rate("detection"), "."),
      if (s$criterion == "joint" || (null && s$criterion %in% c("ci_width", "both")))
        paste0("Width attainment ", rate("width_attainment"), "."),
      if (null && s$criterion == "joint") paste0("Joint attainment ", rate("joint_attainment"), "."),
      if (null && s$criterion == "rope") paste0("ROPE exclusion ", rate("rope_attainment"), "."),
      paste0("Coverage ", rate("coverage", x$n_valid[i]), "."),
      if (isTRUE(is.finite(x$singular_rate[i]))) sprintf("Initial singular fits %.1f%%.", 100 * x$singular_rate[i]),
      if (isTRUE(x$n_boundary_checked[i] > 0))
        sprintf("Numerical rank boundary in %d of %d checked ML fits.", x$n_boundary[i], x$n_boundary_checked[i]),
      if (isTRUE(x$n_refit[i] > 0)) sprintf("Policy refits %d.", x$n_refit[i]),
      if (isTRUE(x$n_stan_retry[i] > 0))
        sprintf("Stan recovered %d of %d attempts.", x$n_stan_valid[i], x$n_stan_retry[i]),
      if (isTRUE(x$n_final_ml[i] > 0))
        sprintf("Singular final ML fits %d of %d.", x$n_final_singular[i], x$n_final_ml[i]),
      if (isTRUE(nzchar(x$top_error_reason[i]))) paste("Most frequent failure", x$top_error_reason[i])),
      collapse = " ")
  }, character(1))
  conclusion <- paste(c(if (!is.na(tab$target_status))
      sprintf("The planned target status was %s.", tab$target_status),
    switch(tab$decision, meets_limits = "This allocation met all specified limits.",
      revise = "Review the allocation or analysis before use.",
      hold = "Defer the decision until the outstanding checks are resolved."),
    if (nzchar(tab$reason)) paste0("Outstanding checks include ", tab$reason, "."),
    tab$next_step,
    "This assessment concerns one scenario. Confirm assumptions and independence from selection separately."),
    collapse = " ")
  paste(c(header, paste(context, collapse = " "), paste(methods, collapse = " "), results, conclusion),
        collapse = "\n\n")
}

#' Print the Overall Decision for an Independent Check
#'
#' Display the study target, overall decision and reasons for unresolved or
#' failed checks. Use `print(x, details = TRUE)` to inspect each condition.
#'
#' @param x A complete result of [validate_design_point()].
#' @param ... Extra arguments to print the data frame. These require
#'   `details = TRUE`.
#' @param details Print the original rows after the decision.
#' @details Read `summary(x)$decision` on the original object. For a smaller
#'   table of individual statistics, subset `as.data.frame(x)`. A passing
#'   target can still have an unresolved false-positive or coverage bound.
#' @return The original result invisibly. A subset or changed result
#'   is displayed as a table without a decision.
#' @export
print.glmmplanr_validation <- function(x, ..., details = FALSE) {
  if (!rlang::is_bool(details)) cli::cli_abort("Use TRUE or FALSE for details.")
  if (!details && ...length()) cli::cli_abort("Use details = TRUE for table arguments.")
  s <- tryCatch(summary(x), error = function(e) NULL)
  if (is.null(s)) {
    cat("Decision unavailable. Use summary() on the complete, unchanged result.\n",
        "For selected columns, call as.data.frame() before subsetting.\n", sep = "")
  } else {
    cat(sprintf("Overall decision: %s | %d participants, %d items | %d simulations per condition\n",
                s$decision, s$n_subj, s$n_item, s$nsim))
    settings <- attr(x, "validation_settings")
    if (nzchar(s$reason)) cat("Reason:", s$reason, "\n")
    sp <- settings$spec
    if (!is.null(sp) && isTRUE(sp$scale %in% c("pp", "prob"))) {
      label <- comparison_label(sp$contrast_weights)
      if (length(label)) cat("Comparison:", label, "\n")
    }
    limits <- settings$limits
    if (!is.null(limits)) {
      show_bound <- function(label, lo, hi, rule, threshold) {
        cat(sprintf("%s: %g%% MC interval [%.2f%%, %.2f%%], %s %g%%\n",
                    label, 100 * settings$mc_conf_level, 100 * lo, 100 * hi, rule, 100 * threshold))
      }
      if (is.finite(s$null_detection_hi))
        show_bound("False positives under the null", s$null_detection_lo, s$null_detection_hi,
                   "maximum", limits[["max_null_detection"]])
      if (is.finite(s$coverage_lo))
        show_bound("Planned coverage", s$coverage_lo, s$coverage_hi, "minimum", limits[["min_coverage"]])
      valid <- sprintf("%s %g%%", x$condition, 100 * x$valid_rate)
      cat(sprintf("Valid fits: %s (minimum %g%% per condition)\n",
                  paste(valid, collapse = ", "), 100 * validation_min_valid(settings)))
    }
    if (!is.na(s$target_status)) cat("Target only:", s$target_status, "\n")
    cat(s$target_evidence, "\n", s$next_step, "\n", sep = "")
  }
  if (details || is.null(s)) print.data.frame(x, ...)
  invisible(x)
}

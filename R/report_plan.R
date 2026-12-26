# Stored rates are full-precision event fractions, including in saved plans.
report_mc_rate <- function(rate, denominator, lo = NULL, hi = NULL) {
  if (is.null(rate)) rate <- NA_real_
  value <- ifelse(denominator == 0, "not estimable (0 eligible replications)",
    ifelse(is.finite(rate), sprintf("%.1f%% (%.0f/%.0f)", 100 * rate,
      round(rate * denominator), denominator), "not available"))
  if (is.null(lo) || is.null(hi)) return(value)
  ifelse(is.finite(lo) & is.finite(hi), sprintf("%s [%.1f, %.1f]", value, 100 * lo, 100 * hi), value)
}

report_interval_yield <- function(valid, attempted, coverage) {
  available <- sprintf("Usable intervals %d/%d.", valid, attempted)
  # A missing interval cannot contribute to the yield of intervals covering truth.
  if (is.null(coverage)) coverage <- NA_real_
  covered <- ifelse(valid == 0, 0, round(coverage * valid))
  ifelse(valid < attempted & is.finite(covered),
    paste(available, sprintf("Interval obtained and covering truth in %.0f/%d attempts.", covered, attempted)),
    available)
}

# In robust searches each verified row already represents the limiting scenario.
unconfirmed_designs <- function(x) {
  v <- x$verified
  if (!NROW(v) || is.null(v$decision_status))
    return("The saved plan lacks the verified rows needed to explain the search.")
  sp <- x$spec
  fit <- v$n_valid == 0L
  if (identical(sp$failure_policy, "conditional"))
    fit <- fit | v$valid_rate < sp$min_valid_rate
  below <- switch(sp$criterion,
    power = v$power_mc_hi < sp$power_min,
    ci_width = v$aipe_mc_hi < sp$ci_assurance,
    both = v$power_mc_hi < sp$power_min | v$aipe_mc_hi < sp$ci_assurance,
    joint = v$joint_mc_hi < sp$power_min,
    rope = v$rope_mc_hi < sp$power_min)
  if (length(fit) != nrow(v) || length(below) != nrow(v))
    return("Check the original verification results for missing counts or bounds.")
  pending <- !fit & v$decision_status == "indeterminate"
  missed <- !fit & v$decision_status == "fail" & below
  if (anyNA(c(fit, pending, missed)) || !all(fit | pending | missed))
    return("Check the original verification results for missing counts or bounds.")
  counts <- if (nrow(v) == 1L) {
    paste("The only verified design",
      if (fit) "lacked enough valid fits." else if (pending) "remained indeterminate." else
        "fell below a required threshold.")
  } else {
    sprintf("Among %d verified designs, %d fell below a required threshold, %d remained indeterminate and %d lacked enough valid fits.",
            nrow(v), sum(missed), sum(pending), sum(fit))
  }
  paste(c(counts,
    if (!is.null(x$robust)) "Each design is counted once under its limiting scenario.",
    if (any(fit)) "Inspect missing observations and fit failures first.",
    if (any(pending)) "For unresolved intervals, plan a fresh check at the required precision.",
    if (all(missed)) "Every verified design missed a target even at its upper bound. Revisit the allocations or assumptions.",
    if (any(v$curtailed, na.rm = TRUE)) "Some checks stopped early.",
    if (NROW(x$search_meta$excluded_max_run) > 0L)
      sprintf("The run-length constraint excluded %d before simulation.",
              nrow(x$search_meta$excluded_max_run))), collapse = " ")
}

#' Write a Sample Size Justification
#'
#' For a recruitment decision, pass the complete result from
#' [validate_design_point()]. Use `report_plan(check, print_output = FALSE)`
#' to obtain text for a report and `summary(check)$decision` for a table.
#' After changing the plan, rerun the check and regenerate the text.
#' A report from [optimize_sample_size()] describes the search.
#'
#' Writes an English sample size justification describing the experimental design,
#' scheduled and expected post-attrition trials, the Pareto trade-off frontier,
#' percentage-point and conditional logit effects, and estimation failure accounting.
#' It reports Monte Carlo intervals (Morris et al., 2019) and available sensitivity
#' results for alternative scenarios and random-slope assumptions. GLMM reports show
#' event counts alongside their denominators. Fixed and sequential GLMM
#' reports retain parameter sources and scenario adjustments when supplied.
#' Coverage uses valid intervals. Detection
#' and width attainment follow the plan's failure policy. When fits fail, the report
#' also counts attempts that produced an interval covering the true effect.
#' For a future meta-analysis it gives the model's level codes, the planned
#' cell contrast and the scale for its estimate and sampling SE (see [synthesis_effect()]).
#'
#' For Rasch planning, the report gives the error limits, joint attainment,
#' number of evaluable studies, and confirmed designs.
#'   For independent-study meta-analysis plans it reports study sizes, assumed
#'   cell probabilities and heterogeneity, pooled decision rules, simulation
#'   denominators and Monte Carlo intervals.
#' A complete [validate_design_point()] result gives a fixed-design report.
#' It includes the parameter source, planned and null results, denominators,
#' and any prespecified limits. For an unconfirmed GLMM search, verified
#' candidates are distinguished by insufficient fits, indeterminate bounds
#' or an upper bound below a required minimum. A target pass alone cannot establish that
#' an allocation is suitable. See [summary.glmmplanr_validation()].
#' For [plan_effect_range()], the report distinguishes screening shortfalls,
#' failed verification and unresolved checks. It lists confirmed alternatives
#' tied for the fewest scheduled trials. Use `summary(x, details = TRUE)`
#' after simulation to inspect each allocation's limiting counts and bounds.
#' @param x A result from [optimize_sample_size()], [plan_effect_range()], [validate_design_point()], `evaluate_design(type = "sequential")`, `evaluate_design(type = "meta")`, `evaluate_design(type = "prepost_meta")`, `evaluate_design(type = "prepost")`,
#'   `evaluate_design(type = "fixed_words")`, `plan_rasch(bank = "fixed")`, or `plan_rasch(bank = "sampled")`.
#' @param print_output Logical; if `TRUE` (default), prints the formatted text
#'   to the console and returns it invisibly.
#' @return Character string containing the methods report (invisibly when
#'   `print_output = TRUE`).
#' @examples
#' # Reuse the two allocations from the vocabulary study.
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' # Check the assumed gain, simulation counts and uncertainty before quoting.
#' report_plan(plan)
#' # Report the separate validation decision for the chosen allocation too.
#' @export
report_plan <- function(x, print_output = TRUE) {
  if (!rlang::is_bool(print_output)) {
    cli::cli_abort("{.arg print_output} must be TRUE or FALSE.")
  }

  if (inherits(x, c("glmmplanr_sequential", "glmmplanr_validation", "glmmplanr_range"))) {
    txt <- if (inherits(x, "glmmplanr_range")) range_report(x) else
      if (inherits(x, "glmmplanr_validation")) validation_report(x) else sequential_report(x)
    if (!print_output) return(txt)
    cat(txt, "\n")
    return(invisible(txt))
  }
  meta <- is_meta_design(x)
  if (meta || inherits(x, c("glmmplanr_prepost_meta", "glmmplanr_prepost", "glmmplanr_fixed_word", "glmmplanr_rasch"))) {
    txt <- if (meta) meta_design_report(x) else if (inherits(x, "glmmplanr_prepost_meta")) {
      prepost_meta_report(x)
    } else if (inherits(x, "glmmplanr_fixed_word")) {
      fixed_word_report(x)
    } else if (inherits(x, "glmmplanr_prepost")) prepost_report(x) else rasch_report(x)
    if (!print_output) return(txt)
    cat(txt, "\n")
    return(invisible(txt))
  }
  if (!inherits(x, "glmmplanr_result")) {
    cli::cli_abort("Supply a GLMM, fixed-word, pre/post, independent-study meta-analysis, or Rasch planning result.")
  }
  opt <- x$optimal
  check_plan_targets(x)
  sp <- selected_spec(x)
  if (!is.null(sp$dgp$trial_process) && NROW(opt) > 0L) {
    sp <- schedule_target(sp, generate_design_schedule(sp$dgp$design, opt$n_subj, opt$n_item))
    sp$dgp$target_cell_probs[] <- dgp_cell_probabilities(sp$dgp, "marginal")
  }
  detection <- detection_label(sp)
  dgp <- sp$dgp
  des <- dgp$design
  unit_lbl <- switch(sp$scale, logit = "logit", pp = "percentage points", prob = "probability units")

  one_cell <- des$n_cells == 1L
  p_kind <- prob_target_kind(sp)
  is_abs_prob <- identical(p_kind, "absolute")
  prob_label <- switch(
    p_kind,
    absolute = "accuracy",
    difference = "accuracy difference",
    weighted_contrast = "weighted accuracy contrast"
  )
  details <- report_search_method(x, sp, opt, unit_lbl)
  details <- report_search_evidence(details, sp, opt, detection, is_abs_prob)
  details <- c(details, report_search_scope(x, sp, opt, !is.na(detection)))

  fmt_re_sds <- function(tau_vec) {
    if (length(tau_vec) == 0L) {
      return("0.000 (none)")
    }
    int_sd <- tau_vec[1L]
    slopes <- tau_vec[-1L]
    if (length(slopes) == 0L || all(abs(slopes) < 1e-12)) {
      return(sprintf("%.3f (intercept only)", int_sd))
    }
    if (length(unique(round(slopes, 6))) == 1L) {
      return(sprintf("%.3f (intercept) / %.3f (slopes)", int_sd, slopes[1L]))
    }
    sl_nms <- names(slopes)
    sl_str <- if (!is.null(sl_nms) && all(nzchar(sl_nms))) {
      paste(sprintf("%s = %.3f", sl_nms, slopes), collapse = ", ")
    } else {
      paste(sprintf("%.3f", slopes), collapse = ", ")
    }
    sprintf("%.3f (intercept) / slopes [%s]", int_sd, sl_str)
  }

  fmt_pct_or_na <- function(val) {
    if (is.null(val) || length(val) == 0L || is.na(val)) "NA" else sprintf("%.1f%%", val * 100)
  }

  cov_val <- if (sp$scale == "logit") opt$coverage else opt$prob_coverage
  cov_lbl <- if (sp$scale == "logit") "logit coverage" else sprintf("%s probability coverage", sp$prob_estimand)

  if (!isTRUE(x$feasible)) {
    details <- c(unconfirmed_designs(x), details)
    infeas_att <- switch(
      sp$criterion,
      power = sprintf("Target-scale power was %.1f%% [%.1f%%, %.1f%%]", 100 * opt$power, 100 * opt$power_mc_lo, 100 * opt$power_mc_hi),
      ci_width = sprintf("Width-attainment probability P(CI width <= %.2f %s) was %.1f%% [%.1f%%, %.1f%%]", sp$ci_width, unit_lbl, 100 * opt$aipe_prob, 100 * opt$aipe_mc_lo, 100 * opt$aipe_mc_hi),
      rope = sprintf("ROPE exclusion probability was %.1f%% [%.1f%%, %.1f%%]", 100 * opt$rope_excl_prob, 100 * opt$rope_mc_lo, 100 * opt$rope_mc_hi),
      joint = sprintf("Joint detection-and-width attainment was %.1f%% [%.1f%%, %.1f%%]", 100 * opt$joint_prob, 100 * opt$joint_mc_lo, 100 * opt$joint_mc_hi),
      both = sprintf("Power was %.1f%% [%.1f%%, %.1f%%] and width attainment was %.1f%% [%.1f%%, %.1f%%]", 100 * opt$power, 100 * opt$power_mc_lo, 100 * opt$power_mc_hi, 100 * opt$aipe_prob, 100 * opt$aipe_mc_lo, 100 * opt$aipe_mc_hi)
    )
    details <- c(details, if (sp$criterion == "both")
      sprintf("Required detection and width attainment were %g%% and %g%% separately.",
              100 * sp$power_min, 100 * sp$ci_assurance) else
      sprintf("Required attainment was %g%%.", 100 * if (sp$criterion == "ci_width") sp$ci_assurance else sp$power_min))
    txt <- sprintf(paste0("### Sample Size Justification\n\nNo evaluated design has confirmed attainment within constraints. ",
      "The candidate is %d participants x %d items (%s, %d replications). ",
      "%s, and mean %s interval width was %.2f percentage points. Mean interval width for the conditional coefficient was %.3f logit."),
      opt$n_subj, opt$n_item, opt$decision_status, opt$nsim, infeas_att, prob_label, opt$prob_ci_width_mean_pp, opt$logit_ci_width_mean)
    reason <- fit_requirement(sp, opt)
    if (nzchar(reason)) txt <- paste(txt, reason)
    if (!is.null(x$robust)) {
      if (isTRUE(x$robust$schedules_differ)) {
        txt <- paste(txt, sprintf(
          "Scheduled trials at this candidate by scenario: %s. The all-scenario sample-size increment is undetermined.",
          format_scenario_counts(x$robust$robust_trials_by_scenario)
        ))
      } else {
        txt <- paste(txt, "The all-scenario sample-size increment is undetermined.")
      }
    }
    if (!is.null(dgp$trial_process)) details <- c(details, trial_description(dgp))
    txt <- paste(c(txt, details), collapse = " ")
    if (print_output) {
      cat(txt, "\n")
      return(invisible(txt))
    }
    return(txt)
  }

  fac_str <- paste(
    vapply(des$factor_names, function(fn) {
      sprintf("%s (%s)", fn, paste(des$factors[[fn]], collapse = " vs. "))
    }, character(1L)),
    collapse = " x "
  )
  if (one_cell) fac_str <- "intercept only"
  cell_str <- paste(
    sprintf("%s = %.1f%%", names(dgp$target_cell_probs), dgp$target_cell_probs * 100),
    collapse = ", "
  )

  pareto_txt <- ""
  if (!is.null(x$pareto_frontier) && nrow(x$pareto_frontier) > 1L && isTRUE(x$feasible)) {
    pf <- x$pareto_frontier
    pf_pairs <- paste(sprintf("%d participants x %d items", pf$n_subj, pf$n_item), collapse = "; ")
    pareto_txt <- sprintf(" Non-dominated Pareto-efficient alternatives along the target contour included: %s.", pf_pairs)
  }

  sens_txt <- ""
  if (!is.null(x$sensitivity) && nrow(x$sensitivity) >= 2L) {
    s <- x$sensitivity
    w_all <- s$prob_ci_width_mean_pp[is.finite(s$prob_ci_width_mean_pp)]
    lvl_word <- if (nrow(s) == 3L) "three" else as.character(nrow(s))
    if (length(w_all) > 0L) {
      if (!all(sensitivity_labels(sp, s) %in% "Power")) {
        sens_txt <- sprintf(
          " Across %s random-slope sensitivity levels, mean CI width ranged from %.2f to %.2f percentage points.",
          lvl_word, min(w_all), max(w_all)
        )
      } else {
        p_all <- s$effective_power[is.finite(s$effective_power)]
        if (length(p_all) > 0L) {
          sens_txt <- sprintf(
            " Across %s random-slope sensitivity levels (0.70x optimistic to 1.35x conservative), effective power ranged from %.1f%% to %.1f%% (mean CI width: %.2f to %.2f percentage points).",
            lvl_word, min(p_all) * 100, max(p_all) * 100,
            min(w_all), max(w_all)
          )
        }
      }
    }
  }

  rob_txt <- ""
  if (!is.null(x$robust)) {
    rc <- x$robust
    rob_trials_clause <- if (isTRUE(rc$schedules_differ)) {
      sprintf("scheduled trials at the robust design by scenario: %s", format_scenario_counts(rc$robust_trials_by_scenario))
    } else {
      sprintf("%+d scheduled trials", rc$delta_trials)
    }
    rob_txt <- sprintf(
      " Compared against the standard-assumption plan (`%s`: N_subj = %d, N_item = %d, %s scheduled trials), ensuring robustness across all evaluated scenarios required %+d participants and %+d items (%s).",
      rc$standard_scenario, rc$optimal_standard$n_subj, rc$optimal_standard$n_item,
      format(rc$optimal_standard$n_trials_scheduled, big.mark = ","),
      rc$delta_subj, rc$delta_item, rob_trials_clause
    )
  }

  chance <- if (dgp$chance > 0) {
    sprintf(" accounting for a lower guessing asymptote of g = %.3f", dgp$chance)
  } else {
    " under a canonical logistic link"
  }

  crit <- switch(
    sp$criterion,
    power = sprintf("statistical power >= %.0f%% (alpha = %.2f)", sp$power_min * 100, sp$alpha),
    ci_width = sprintf("interval width <= %.2f %s with >= %.0f%% assurance (AIPE)", sp$ci_width, unit_lbl, sp$ci_assurance * 100),
    both = sprintf(
      "separate thresholds: statistical power >= %.0f%% (alpha = %.2f) and interval width <= %.2f %s (>= %.0f%% assurance)",
      sp$power_min * 100, sp$alpha, sp$ci_width, unit_lbl, sp$ci_assurance * 100
    ),
    joint = sprintf("detection and width <= %.2f %s in the same replication with probability >= %.0f%%",
                    sp$ci_width, unit_lbl, 100 * sp$power_min),
    rope = sprintf("ROPE [%.2f, %.2f] %s exclusion probability >= %.0f%%", sp$rope[1L], sp$rope[2L], unit_lbl, sp$power_min * 100)
  )

  # MC bounds refer to the denominator selected by the failure policy and primary criterion.
  crit_att <- switch(
    sp$criterion,
    power = sprintf("target-scale power = %.1f%% [%.1f%%, %.1f%%]", opt$power * 100, opt$power_mc_lo * 100, opt$power_mc_hi * 100),
    ci_width = sprintf(
      "AIPE width-attainment probability P(CI width <= %.2f %s) = %.1f%% [%.1f%%, %.1f%%]",
      sp$ci_width, unit_lbl, opt$aipe_prob * 100, opt$aipe_mc_lo * 100, opt$aipe_mc_hi * 100
    ),
    rope = sprintf(
      "ROPE [%.2f, %.2f] %s exclusion probability = %.1f%% [%.1f%%, %.1f%%]",
      sp$rope[1L], sp$rope[2L], unit_lbl, opt$rope_excl_prob * 100, opt$rope_mc_lo * 100, opt$rope_mc_hi * 100
    ),
    joint = sprintf(
      "same-replication detection-and-width probability = %.1f%% [%.1f%%, %.1f%%] (power = %.1f%%, width attainment = %.1f%%)",
      opt$joint_prob * 100, opt$joint_mc_lo * 100, opt$joint_mc_hi * 100, opt$power * 100, opt$aipe_prob * 100
    ),
    both = sprintf(
      "target-scale power = %.1f%% [%.1f%%, %.1f%%] and width-attainment probability = %.1f%% [%.1f%%, %.1f%%]",
      opt$power * 100, opt$power_mc_lo * 100, opt$power_mc_hi * 100,
      opt$aipe_prob * 100, opt$aipe_mc_lo * 100, opt$aipe_mc_hi * 100
    )
  )

  sing_clause <- if (is.na(opt$singular_rate)) {
    "boundary singularity check not applicable under regularized estimation"
  } else {
    sprintf("singular-fit rate = %.1f%%", opt$singular_rate * 100)
  }
  opt_mc_lvl <- if ("mc_conf_level_used" %in% names(opt) &&
                    length(opt$mc_conf_level_used) == 1L &&
                    is.finite(opt$mc_conf_level_used)) {
    opt$mc_conf_level_used
  } else if (!is.null(x$search_meta$mc_conf_level_effective) &&
             is.finite(x$search_meta$mc_conf_level_effective)) {
    x$search_meta$mc_conf_level_effective
  } else {
    sp$mc_conf_level
  }
  opt_mc_pct <- 100 * opt_mc_lvl
  opt_mc_str <- if (abs(opt_mc_pct - round(opt_mc_pct)) < 1e-6) {
    sprintf("%.0f%%", opt_mc_pct)
  } else {
    sprintf("%.2f%%", opt_mc_pct)
  }
  conditional <- if (identical(detection, "Power") && sp$failure_policy == "effective") {
    sprintf(" Conditional power among valid fits was %s.", fmt_pct_or_na(opt$conditional_power))
  } else ""
  mc_clause <- sprintf(
    "Monte Carlo decision status (Morris et al., 2019, %s Wilson CI) was `%s`. %s. Valid fits accounted for %.1f%% of simulations (%s).%s",
    opt_mc_str, toupper(opt$decision_status), crit_att, opt$valid_rate * 100, sing_clause, conditional)

  sched_clause <- if (!is.null(x$robust) && isTRUE(x$robust$schedules_differ)) {
    sprintf("scheduled trials by scenario: %s", format_scenario_counts(x$robust$robust_trials_by_scenario))
  } else {
    sprintf("%s scheduled trials", format(opt$n_trials_scheduled, big.mark = ","))
  }
  exp_clause <- if (!is.null(x$robust) && isTRUE(x$robust$expected_differ) && !is.null(x$robust$robust_expected_by_scenario)) {
    sprintf("expected post-attrition observations by scenario: %s", format_scenario_counts(x$robust$robust_expected_by_scenario))
  } else {
    sprintf("%s expected post-attrition observations", format(opt$n_trials_expected, big.mark = ","))
  }

  txt <- paste0(
    "### Sample Size Justification (glmmplanr)\n\n",
    sprintf(
      "We used `glmmplanr` to compare combinations of participants and items for a crossed binary GLMM (seed = %d, separate L'Ecuyer-CMRG random number streams for each design and search phase). We specified a balanced `%s` (%s) design with `%s` contrasts (multiples of %d participants x %d items) and %.1f%% random trial attrition.\n\n",
      x$search_meta$seed, des$allocation, fac_str, des$contrast,
      des$k_subj, des$k_item, des$attrition * 100
    ),
    sprintf(
      "Expected marginal cell accuracies (%s) implied a %s %s of %s. The conditional coefficient for `%s` was %.3f logit (%d-node Gauss-Hermite quadrature%s). Random-effect SDs were %s for participants and %s for items.\n\n",
      cell_str, sp$prob_estimand, prob_label,
      if (is_abs_prob) sprintf("%.2f%%", sp$true_prob_diff_pp) else sprintf("%+.2f percentage points", sp$true_prob_diff_pp),
      sp$effect_input, sp$true_beta, dgp$n_quad, chance,
      fmt_re_sds(dgp$tau_subj),
      fmt_re_sds(dgp$tau_item)
    ),
    sprintf(
      "Targeting %s under `%s` failure accounting (`%s` engine, `%s` search, `prefer = \"%s\"`, %d verification simulations), the selected design meeting the target was N_subj = %d participants and N_item = %d items (%s; %s). %s Mean interval width for the %s %s was %.2f percentage points. Mean interval width for the conditional coefficient was %.3f logit. %s = %s.%s%s%s\n",
      crit, sp$failure_policy, sp$engine, x$search_meta$method, x$prefer, opt$nsim,
      opt$n_subj, opt$n_item,
      sched_clause,
      exp_clause,
      mc_clause, sp$prob_estimand, prob_label, opt$prob_ci_width_mean_pp,
      opt$logit_ci_width_mean, cov_lbl, fmt_pct_or_na(cov_val),
      pareto_txt, rob_txt, sens_txt
    )
  )

  if (!is.null(x$robust) && !is.null(opt$scenario)) {
    txt <- paste(txt, sprintf("The reported estimates and interval width refer to the %s scenario.", opt$scenario))
  }
  if (!is.null(dgp$trial_process)) {
    details <- c(details, trial_description(dgp), "Reported probabilities average over the scheduled positions.")
  }
  txt <- paste(c(txt, details), collapse = " ")
  if (print_output) {
    cat(txt)
    return(invisible(txt))
  }
  txt
}

report_search_method <- function(x, sp, opt, unit_lbl) {
  dgp <- sp$dgp
  des <- dgp$design
  details <- character()
  if (!is.null(x$search_meta$n_grid_verified)) {
    total <- x$search_meta$n_grid_total
    verified <- x$search_meta$n_grid_verified
    details <- sprintf("Final verification covered %d of %d candidate designs.", verified, total)
  }
  excluded <- x$search_meta$excluded_target
  if (NROW(excluded))
    details <- c(details, sprintf("The scheduled target excluded %d allocation(s) before simulation. %s",
      nrow(excluded), paste(unique(excluded$reason), collapse = " ")))
  details <- c(details, sprintf("The selected model-matrix column was `%s`.", sp$effect_col))
  if (any(sp$contrast_weights != coefficient_weights(des, sp$effect_col))) {
    w <- sp$contrast_weights[sp$contrast_weights != 0]
    details <- c(details, sprintf(
      "The probability summary uses custom cell weights (%s). The logit estimate and width refer to the conditional coefficient for `%s`. The decision is based on %s.",
      paste(names(w), w, sep = " = ", collapse = ", "), sp$effect_col, if (sp$scale == "logit") "the conditional coefficient" else "the weighted probability summary"))
  }
  if (sp$criterion %in% c("both", "joint") && !is.null(opt$joint_prob)) {
    rule <- if (sp$criterion == "both") {
      sprintf("Separate thresholds are %.0f%% for detection and %.0f%% for width attainment.", 100 * sp$power_min, 100 * sp$ci_assurance)
    } else {
      sprintf("The same-replication target is %.0f%%.", 100 * sp$power_min)
    }
    details <- c(details, rule, sprintf(
      "Width limit %.2f %s, width attainment %.1f%%, same-replication detection and width attainment %.1f%% (MC interval %.1f to %.1f%%).",
      sp$ci_width, unit_lbl, 100 * opt$aipe_prob, 100 * opt$joint_prob,
      100 * opt$joint_mc_lo, 100 * opt$joint_mc_hi))
  }
  details <- c(details, parameter_report(dgp, x$robust$specs),
               synthesis_effect(sp)$text, analysis_description(sp), sprintf(
    "The target interval level was %g%%.", 100 * (1 - sp$alpha)))
  if (identical(x$search_meta$mc_adjustment, "bonferroni") &&
      !is.null(x$search_meta$mc_conf_level_effective)) {
    details <- c(details, sprintf(
      "Wilson intervals for verification used Bonferroni multiplicity adjustment across %d verified decisions (initial verification level %.2f%%).",
      as.integer(x$search_meta$n_stage2_decisions),
      100 * x$search_meta$mc_conf_level_effective
    ))
  } else if (isTRUE(x$search_meta$n_stage2_decisions > 1L)) {
    details <- c(details, sprintf(
      "Wilson intervals for verification are pointwise across %d verified decisions without simultaneous multiplicity adjustment.",
      as.integer(x$search_meta$n_stage2_decisions)
    ))
  }
  if (isTRUE(x$search_meta$adaptive_pooled)) {
    details <- c(details,
      "Exploratory adaptive top-up pooling was applied; confirm the selected design on a fresh independent seed with validate_design_point().")
  } else if (isTRUE(x$search_meta$topup_rounds > 0L) &&
             identical(x$search_meta$topup_policy, "independent") &&
             !is.null(x$search_meta$topup_mc_conf_level) &&
             is.finite(x$search_meta$topup_mc_conf_level)) {
    seq_mode <- if (identical(x$search_meta$sequential_adjustment, "none")) {
      "without sequential multiplicity adjustment"
    } else if (identical(x$search_meta$sequential_adjustment, "geometric")) {
      "with geometric sequential alpha-spending"
    } else {
      "with a two-stage Bonferroni split"
    }
    details <- c(details, sprintf(
      "Borderline candidates underwent %d independent top-up round(s) %s (latest Wilson level %.2f%%).",
      as.integer(x$search_meta$topup_rounds),
      seq_mode,
      100 * x$search_meta$topup_mc_conf_level
    ))
  }
  details
}

report_search_evidence <- function(details, sp, opt, detection, is_abs_prob) {
  has_null <- !is.na(detection)
  cov_val <- if (sp$scale == "logit") opt$coverage else opt$prob_coverage
  denom <- if (identical(sp$failure_policy, "conditional")) opt$n_valid else opt$nsim
  counts <- c(report_interval_yield(opt$n_valid, opt$nsim, cov_val),
    sprintf("Coverage %s.", report_mc_rate(cov_val, opt$n_valid)),
    if (has_null) sprintf("Detection %s.", report_mc_rate(opt$power, denom)),
    if (!is.null(sp$ci_width) && !is.null(opt$aipe_prob))
      sprintf("Width attainment %s.", report_mc_rate(opt$aipe_prob, denom)),
    if (has_null && !is.null(sp$ci_width) && !is.null(opt$joint_prob))
      sprintf("Detection and width in the same replication %s.", report_mc_rate(opt$joint_prob, denom)),
    if (sp$criterion == "rope") sprintf("ROPE exclusion %s.", report_mc_rate(opt$rope_excl_prob, denom)))
  details <- c(paste(counts, collapse = " "), details)
  val_info <- assess_inferential_validity(cov_val, opt$n_valid, sp$alpha, detection)
  if (identical(detection, "Type I error")) {
    details <- c(details, sprintf(
      "At zero effect the Type I error rate was %.1f%% [%.1f%%, %.1f%%] using %s.",
      100 * opt$power, 100 * opt$power_mc_lo, 100 * opt$power_mc_hi,
      if (sp$failure_policy == "effective") "all simulations" else "valid fits"))
  }
  if (identical(val_info$status, "caution_low_coverage")) {
    details <- c(details, sprintf(
      "Target attainment does not verify inferential validity. Caution: Empirical coverage during verification was %.1f%% (95%% Wilson CI %.1f%% to %.1f%%), below the nominal %.0f%% level; narrow intervals or high detection may reflect underestimated standard errors. Confirm interval coverage%s in independent simulations with validate_design_point() or an external estimator.",
      100 * val_info$cov, 100 * val_info$cov_lo, 100 * val_info$cov_hi, 100 * val_info$nominal,
      if (has_null) " and null Type I error" else ""
    ))
  } else {
    cov_summary <- if (is.finite(val_info$cov)) {
      sprintf("%.1f%% (95%% Wilson CI %.1f%% to %.1f%%)", 100 * val_info$cov, 100 * val_info$cov_lo, 100 * val_info$cov_hi)
    } else {
      "NA"
    }
    if (identical(detection, "Type I error")) {
      details <- c(details, sprintf(
        "Coverage at zero was %s. Confirm coverage and false positives in independent simulations with validate_design_point().",
        cov_summary))
    } else if (has_null) {
      details <- c(details, sprintf(
        "Meeting the power or precision target alone does not verify inferential validity. Coverage at the planned effect was %s. The search did not assess Type I error under the null. Confirm interval coverage and Type I error in independent simulations at the selected design with validate_design_point().",
        cov_summary
      ))
    } else {
      null_st_rep <- probability_contrast_null_status(sp$dgp, sp$contrast_weights, sp$scale, sp$prob_estimand)
      no_null_reason <- if (is_abs_prob) {
        "no zero-difference null applies to an absolute probability target"
      } else if (identical(null_st_rep$kind, "numerical_boundary")) {
        "a zero-contrast null lies beyond reliable double-precision calibration for these extreme relative weights"
      } else {
        "zero lies outside the attainable range of this weighted probability contrast"
      }
      details <- c(details, sprintf(
        "Target attainment status reflects only the specified precision target and does not verify inferential validity (coverage during verification was %s; %s). Confirm interval coverage and width attainment in independent simulations at the selected design with validate_design_point().",
        cov_summary, no_null_reason
      ))
    }
  }
  details
}

report_search_scope <- function(x, sp, opt, has_null) {
  dgp <- sp$dgp
  des <- dgp$design
  details <- character()
  if (!is.null(des$items_per_subject)) {
    details <- c(details, sprintf(
      "Each participant is assigned %2$d distinct items from a bank of %1$d (allocation seed %3$d); reported operating characteristics and validate_design_point() condition on this fixed schedule (vary item_seed across scenarios if item subsets will be re-randomized at execution).",
      opt$n_item, des$items_per_subject, des$item_seed))
  }
  if (isTRUE(des$transition_balance)) details <- c(details, transition_description())
  if (dropout_rate(des) > 0 && !is.null(opt$n_subj_expected)) {
    details <- c(details, sprintf(
      "Recruit %d participants, with %.1f%% participant dropout and %.1f expected to supply observations.",
      opt$n_subj, 100 * dropout_rate(des), opt$n_subj_expected))
  }
  if (des$has_testlet) {
    details <- c(details, sprintf(
      "%d passages with %d items each. The generating participant-by-passage SD is %.2f logit; the analysis uses a shared passage effect.",
      opt$n_item %/% des$testlet_size, des$testlet_size, testlet_interaction_sd(dgp)))
  }
  exp_regimes <- detect_exploratory_regimes(sp)
  if (length(exp_regimes) > 0L) {
    details <- c(details, sprintf(
      "Scope note: This plan uses an exploratory design regime (%s) outside the package's pre-benchmarked complete-presentation regimes; confirm empirical interval coverage%s at the planned sample size via validate_design_point() (and an external estimator when feasible) before pre-registration.",
      paste(exp_regimes, collapse = "; "),
      if (has_null) " and null Type I error" else ""
    ))
  }
  bnd_info <- assess_boundary_sensitivity(x)
  if (!is.null(bnd_info)) {
    ind_clause <- if (bnd_info$n_indeterminate_nearby > 0L) {
      sprintf(" and %d nearby candidate(s) remained indeterminate", bnd_info$n_indeterminate_nearby)
    } else {
      ""
    }
    buf_clause <- if (!is.null(bnd_info$buffer)) {
      sprintf(
        "; a higher-margin verified alternative was %d participants x %d items (%s scheduled trials, MC lower margin %+.1f percentage points)",
        bnd_info$buffer$n_subj, bnd_info$buffer$n_item,
        format(bnd_info$buffer$n_trials_scheduled, big.mark = ","),
        100 * bnd_info$buffer$mc_margin
      )
    } else {
      ""
    }
    details <- c(details, sprintf(
      "Boundary sensitivity: Because the selected candidate's Monte Carlo lower bound cleared the target threshold by %+.1f percentage points%s, the smallest passing (N_subj, N_item) pair can vary across search seeds%s. Report the candidate range alongside the selected design or confirm it on a fresh high-replication seed via validate_design_point().",
      100 * bnd_info$opt_margin, ind_clause, buf_clause
    ))
  }
  details
}

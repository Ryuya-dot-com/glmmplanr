bonferroni_description <- function(meta) {
  n <- meta$n_stage2_decisions
  family <- meta$mc_family_size
  scope <- if (isTRUE(family > n)) {
    sprintf("up to %d decisions (%d made)", family, n)
  } else {
    sprintf("%d verified decisions", n)
  }
  sprintf("Wilson intervals for verification used Bonferroni multiplicity adjustment across %s (initial verification level %.2f%%).",
          scope, 100 * meta$mc_conf_level_effective)
}

#' @rdname print.glmmplanr_design
#' @export
print.glmmplanr_result <- function(x, ...) {
  check_plan_targets(x)
  opt <- x$optimal
  sp_opt <- selected_spec(x)
  cli::cli_h2("Participant and item search")
  excluded <- x$search_meta$excluded_target
  if (NROW(excluded))
    cli::cli_text("Excluded before simulation: {nrow(excluded)} allocation(s). See {.code search_meta$excluded_target} for reasons.")
  cli::cli_text("{analysis_description(sp_opt)}")
  unit_lbl <- switch(sp_opt$scale, logit = "logit", pp = "pp", prob = "prob")

  status_txt <- switch(
    opt$decision_status[1L],
    pass = "PASS (Monte Carlo lower bounds meet the specified targets)",
    indeterminate = "INDETERMINATE / BORDERLINE (MC confidence interval straddles target)",
    fail = if (isTRUE(x$feasible)) {
      "FEASIBLE POINT ESTIMATE (Check MC interval)"
    } else {
      "No confirmed design among evaluated candidates"
    }
  )

  role <- if (identical(opt$decision_status[1L], "pass")) "Design meeting the target" else "Unconfirmed candidate"
  cov_show <- if (sp_opt$scale == "logit") opt$coverage else opt$prob_coverage
  detection <- detection_label(sp_opt)
  reason <- fit_requirement(sp_opt, opt)
  val_info <- assess_inferential_validity(cov_show, opt$n_valid, sp_opt$alpha, detection)
  p_kind <- prob_target_kind(sp_opt)
  acc_line <- switch(
    p_kind,
    absolute = sprintf(
      "Target accuracy (%s): true = %.1f%% | Mean CI width = {.strong %.2f pp}",
      sp_opt$prob_estimand, opt$prob_diff_true_pp, opt$prob_ci_width_mean_pp
    ),
    difference = sprintf(
      "Accuracy diff (%s): true = %+.1f pp | Mean CI width = {.strong %.2f pp}",
      sp_opt$prob_estimand, opt$prob_diff_true_pp, opt$prob_ci_width_mean_pp
    ),
    weighted_contrast = sprintf(
      "Weighted contrast (%s): true = %+.1f pp | Mean CI width = {.strong %.2f pp}",
      sp_opt$prob_estimand, opt$prob_diff_true_pp, opt$prob_ci_width_mean_pp
    )
  )

  sched_txt <- if (!is.null(x$robust) && isTRUE(x$robust$schedules_differ)) {
    sprintf("Scheduled by scenario: %s", format_scenario_counts(x$robust$robust_trials_by_scenario))
  } else {
    sprintf("Scheduled: %s trials", opt$n_trials_scheduled)
  }
  exp_txt <- if (!is.null(x$robust) && isTRUE(x$robust$expected_differ) && !is.null(x$robust$robust_expected_by_scenario)) {
    sprintf("Expected post-attrition by scenario: %s", format_scenario_counts(x$robust$robust_expected_by_scenario))
  } else {
    sprintf("Expected post-attrition: %s", opt$n_trials_expected)
  }

  pow_str <- if (is.na(opt$power)) {
    "NA [NA, NA]"
  } else {
    sprintf("%.1f%% [%.1f%%, %.1f%%]", opt$power * 100, opt$power_mc_lo * 100, opt$power_mc_hi * 100)
  }
  targets <- vapply(plan_rate_names(sp_opt), function(rate) {
    info <- plan_plot_metric(sp_opt, rate)
    observed <- opt[[rate]]
    value <- if (isTRUE(is.finite(observed))) sprintf("%.1f%%", 100 * observed) else "unavailable"
    sprintf("%s %s (target %g%%)", info$label, value, 100 * info$target)
  }, "")
  target_line <- paste(targets, collapse = " and ")
  bullets <- c(
    "Target attainment: {.strong {status_txt}}",
    if (identical(opt$decision_status[1L], "pass"))
      "Search target only. Run {.fn validate_design_point} with a fresh seed and prespecified limits before choosing this allocation.",
    if (!isTRUE(x$feasible)) "{unconfirmed_designs(x)}",
    "{target_line}",
    if (nzchar(reason)) reason,
    "Inferential validity: {val_info$detail}",
    "{role} ({.code prefer = '{x$prefer}'}): N_subj = {.strong {opt$n_subj}}, N_item = {.strong {opt$n_item}} ({sched_txt} | {exp_txt})",
    if (!is.na(detection)) "{detection} ({sp_opt$failure_policy}) = {.strong {pow_str}} (Valid fits: {opt$n_valid}/{opt$nsim})",
    if (identical(detection, "Power") && sp_opt$failure_policy == "effective")
      "Conditional Power = {ifelse(is.na(opt$conditional_power), 'NA', sprintf('%.1f%%', opt$conditional_power * 100))}",
    acc_line,
    "Conditional coefficient {.val {sp_opt$effect_col}}: mean CI width = {sprintf('%.3f', opt$logit_ci_width_mean)} logit",
    "Decision scale: {.val {sp_opt$scale}}"
  )
  exp_regimes <- detect_exploratory_regimes(sp_opt)
  if (length(exp_regimes) > 0L) {
    exp_str <- paste(exp_regimes, collapse = "; ")
    bullets <- c(
      bullets,
      "Validation scope: {.strong EXPLORATORY REGIME} ({exp_str}). Coverage and null Type I error are not pre-benchmarked across schedules; confirm via {.fn validate_design_point}."
    )
  }
  bnd_info <- assess_boundary_sensitivity(x)
  if (!is.null(bnd_info)) {
    buf_str <- if (!is.null(bnd_info$buffer)) {
      sprintf(
        " Higher-margin verified PASS: (%d subj x %d items, margin %+.1f pp).",
        bnd_info$buffer$n_subj, bnd_info$buffer$n_item, 100 * bnd_info$buffer$mc_margin
      )
    } else {
      ""
    }
    bullets <- c(
      bullets,
      sprintf(
        "Boundary sensitivity: Selected PASS is near the threshold (MC lower-bound margin = %+.1f pp); minimum passing (N_subj, N_item) can shift across search seeds.%s Report candidate range or confirm via {.fn validate_design_point}.",
        100 * bnd_info$opt_margin, buf_str
      )
    )
  }
  if (!is.na(detection) && sp_opt$criterion %in% c("both", "joint") && !is.null(opt$joint_prob) && !is.na(opt$joint_prob)) {
    bullets <- c(bullets, sprintf("Detection and width attainment in the same replication = %.1f%% [%.1f%%, %.1f%%]",
      100 * opt$joint_prob, 100 * opt$joint_mc_lo, 100 * opt$joint_mc_hi))
  }
  if (!is.na(opt$aipe_prob)) {
    bullets <- c(
      bullets,
      sprintf(
        "AIPE Assurance P(CI width <= %.2f %s) = %.1f%% [%.1f%%, %.1f%%]",
        x$spec$ci_width, unit_lbl, opt$aipe_prob * 100, opt$aipe_mc_lo * 100, opt$aipe_mc_hi * 100
      )
    )
  }
  if (x$spec$criterion == "rope" && !is.na(opt$rope_excl_prob)) {
    bullets <- c(
      bullets,
      sprintf(
        "ROPE Exclusion P(CI excludes [%.2f, %.2f] %s) = %.1f%% [%.1f%%, %.1f%%]",
        x$spec$rope[1L], x$spec$rope[2L], unit_lbl,
        opt$rope_excl_prob * 100, opt$rope_mc_lo * 100, opt$rope_mc_hi * 100
      )
    )
  }
  if (!is.null(x$pareto_frontier) && nrow(x$pareto_frontier) > 1L && isTRUE(x$feasible)) {
    pf_str <- paste(
      sprintf("(%d subj x %d items)", x$pareto_frontier$n_subj, x$pareto_frontier$n_item),
      collapse = ", "
    )
    bullets <- c(bullets, "Pareto trade-off frontier: {pf_str}")
  }
  sing_str <- if (is.na(opt$singular_rate)) {
    "not applicable (regularized)"
  } else {
    sprintf("%.1f%%", opt$singular_rate * 100)
  }
  bullets <- c(
    bullets,
    "Diagnostics: Singular = {sing_str} | Non-conv/Fail = {sprintf('%.1f%%', opt$nonconv_rate * 100)} (MaxIter = {sprintf('%.1f%%', opt$max_iter_rate * 100)}) | Verification coverage = {ifelse(is.na(cov_show), 'NA', sprintf('%.1f%%', cov_show * 100))}"
  )
  if (nzchar(opt$top_error_reason)) {
    if (grepl("non_pd_hessian", opt$top_error_reason, fixed = TRUE)) {
      bullets <- c(bullets, "Fits that failed the curvature check had no usable interval. {.val {opt$top_error_reason}}")
    } else {
      bullets <- c(bullets, "Most frequent fitting problem: {.val {opt$top_error_reason}}")
    }
  }
  if (!is.null(x$optimal_high_confidence) && opt$decision_status == "indeterminate") {
    hc <- x$optimal_high_confidence
    bullets <- c(
      bullets,
      "Confirmed alternative: N_subj = {hc$n_subj}, N_item = {hc$n_item}."
    )
  }
  if (!is.null(x$robust)) {
    rc <- x$robust
    if (isTRUE(rc$feasible_robust)) {
      rob_trials_txt <- if (isTRUE(rc$schedules_differ)) {
        sprintf("scheduled trials by scenario: %s", format_scenario_counts(rc$robust_trials_by_scenario))
      } else {
        sprintf("%+d scheduled trials", rc$delta_trials)
      }
      bullets <- c(
        bullets,
        "All-scenario robustness increment (vs {.val {rc$standard_scenario}}): {sprintf('%+d', rc$delta_subj)} subjects, {sprintf('%+d', rc$delta_item)} items ({rob_trials_txt})"
      )
    }
  }
  if (isTRUE(x$search_meta$adaptive_pooled)) {
    bullets <- c(
      bullets,
      "Note: Adaptive top-up pooling was used; nominal fixed-sample Wilson coverage is not guaranteed. Confirm the selected design with {.fn validate_design_point}."
    )
  }
  if (isTRUE(x$search_meta$topup_rounds > 0L) &&
      identical(x$search_meta$topup_policy, "independent") &&
      !is.null(x$search_meta$topup_mc_conf_level) &&
      is.finite(x$search_meta$topup_mc_conf_level)) {
    seq_mode <- if (identical(x$search_meta$sequential_adjustment, "none")) {
      "unadjusted"
    } else if (identical(x$search_meta$sequential_adjustment, "geometric")) {
      "geometric alpha-spending"
    } else {
      "two-stage split"
    }
    bullets <- c(
      bullets,
      sprintf(
        "Sequential top-up: %d independent round(s) (%s, latest Wilson level = %.2f%%)",
        as.integer(x$search_meta$topup_rounds),
        seq_mode,
        100 * x$search_meta$topup_mc_conf_level
      )
    )
  }
  if (identical(x$search_meta$mc_adjustment, "bonferroni") &&
      !is.null(x$search_meta$mc_conf_level_effective)) {
    bullets <- c(bullets, bonferroni_description(x$search_meta))
  }
  bullets <- c(
    bullets,
    "Search time: {round(x$search_meta$elapsed_sec, 2)} sec ({nrow(x$evaluated)} point evaluations, method = {.val {x$search_meta$method}})"
  )
  cli::cli_ul(bullets)
  invisible(x)
}

#' @rdname print.glmmplanr_design
#' @export
summary.glmmplanr_result <- function(object, ...) {
  print.glmmplanr_result(object, ...)
  selected <- object$optimal
  if (isTRUE(selected$pattern_nsim > 0L)) {
    scenario <- if (is.null(selected$scenario)) "" else paste0(", ", selected$scenario)
    cli::cli_h3("Response patterns at the selected design{scenario} ({selected$pattern_nsim} replications, {selected$pattern_n_invalid} invalid target fits)")
    maxima <- rep(NA_integer_, length(unit_pattern_names))
    maxima[c(1L, 2L, 4L, 5L)] <- unlist(selected[observed_max_columns], use.names = FALSE)
    print(data.frame(pattern = unit_pattern_names,
      replications = unlist(selected[paste0("n_rep_", unit_pattern_names)], use.names = FALSE),
      invalid_fits = unlist(selected[paste0("n_invalid_", unit_pattern_names)], use.names = FALSE),
      max_observed = maxima), row.names = FALSE)
  }
  if (!is.null(object$verified_pareto) && nrow(object$verified_pareto) > 0L) {
    cli::cli_h3("Verified Non-Dominated Pareto Frontier (N_subj x N_item)")
    cols_vp <- c(
      "n_subj", "n_item", "n_trials_scheduled",
      plan_rate_names(object$spec), "prob_ci_width_mean_pp", "decision_status"
    )
    vp <- object$verified_pareto[, cols_vp, drop = FALSE]
    for (rate in plan_rate_names(object$spec)) vp[[rate]] <- round(vp[[rate]], 3)
    vp$prob_ci_width_mean_pp <- round(vp$prob_ci_width_mean_pp, 2)
    print(vp, row.names = FALSE)
  }
  if (!is.null(object$robust)) {
    cli::cli_h3("Multi-Scenario Robust vs Standard Plan Comparison")
    comparison <- object$robust$comparison
    kind <- scenario_detection(object$robust$specs)
    if (!identical(kind, "Power")) comparison$worst_case_power <- NULL
    print(comparison, row.names = FALSE)
    if (is.na(kind)) cli::cli_inform("No common detection rate. Inspect individual scenarios with {.code as_gt(x, 'robust')}.")
  }
  if (!is.null(object$sensitivity)) {
    cli::cli_h3("Random-Slope Sensitivity Analysis at Selected (N_subj, N_item)")
    s_tbl <- object$sensitivity[, c(
      "scenario", "slope_multiplier", "effective_power", "conditional_power",
      "valid_rate", "prob_ci_width_mean_pp", "logit_ci_width_mean",
      "singular_rate", "coverage", "decision_status"
    )]
    num_cols <- c(
      "effective_power", "conditional_power", "valid_rate",
      "prob_ci_width_mean_pp", "logit_ci_width_mean", "singular_rate", "coverage"
    )
    s_tbl[num_cols] <- lapply(s_tbl[num_cols], round, 3)
    print(s_tbl, row.names = FALSE)
  }
  invisible(object)
}

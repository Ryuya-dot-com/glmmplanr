#' Display Sample Size or Model Comparison Results in a `gt` Table
#'
#' For a sample size search, compare the verified allocations, expected
#' workload, fit diagnostics and available sensitivity results. The Wilson
#' interval describes Monte Carlo uncertainty in the detection rate under
#' the chosen failure policy. The conditional rate uses valid fits only.
#' Mean widths describe the study intervals at level `1 - alpha`, in logits
#' and percentage points. At a true zero contrast, detection estimates the
#' Type I error rate. A conditional decision also requires enough valid fits.
#'
#' Rasch tables summarize precision by design and target. Model comparisons
#' show the performance of each analysis under the supplied generating model.
#'
#' @param x A GLMM optimization, Rasch planning, or stress-test result.
#' @param which Which table section(s) to display for `"glmmplanr_result"`:
#'   `"combined"` (default), `"verified"`, `"pareto"`, `"sensitivity"`, or
#'   `"robust"`.
#' @param ... Reserved for method extensions.
#' @return A `gt_tbl` object created by [gt::gt()].
#' @examples
#' # Reuse the two allocations from the vocabulary study.
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' # Read the search target alongside the uncertainty in power.
#' results_table <- as_gt(plan)
#' if (interactive()) print(results_table)
#' # For the underlying numbers, use the plan directly.
#' as.data.frame(plan)[c("n_subj", "n_item", "power_mc_lo", "power_mc_hi")]
#' @export
as_gt <- function(x, ...) {
  UseMethod("as_gt")
}

selected_spec <- function(plan) {
  scenario <- plan$optimal$scenario
  if (length(scenario) && scenario[1L] %in% names(plan$robust$specs)) {
    return(plan$robust$specs[[as.character(scenario[1L])]])
  }
  plan$spec
}

# The valid-fit requirement precedes the Wilson decision under conditional accounting.
fit_requirement <- function(spec, rows) {
  if (!identical(spec$failure_policy, "conditional")) return(rep("", nrow(rows)))
  ifelse(rows$valid_rate < spec$min_valid_rate,
    sprintf("%d of %d simulations produced valid fits (%.2f%%). The required minimum was %g%%.",
      rows$n_valid, rows$nsim, 100 * rows$valid_rate, 100 * spec$min_valid_rate), "")
}

sensitivity_labels <- function(spec, rows) {
  truth <- switch(spec$scale, logit = rows$true_beta, pp = rows$prob_diff_true_pp,
                  prob = rows$prob_diff_true_pp / 100)
  if (!length(truth)) return(rep(detection_label(spec), nrow(rows)))
  vapply(truth, function(value) detection_label(spec, value), character(1L))
}

assess_inferential_validity <- function(cov, n_valid, alpha, detection = "Power") {
  check <- coverage_diagnostic(cov, n_valid, alpha)
  status <- if (check$low) "caution_low_coverage" else "unverified"
  short <- if (check$low) "Caution: Low Cov." else "Unverified"
  detail <- if (is.na(check$cov)) {
    "UNVERIFIED (no valid fits to inspect coverage; run validate_design_point())"
  } else if (check$low) {
    sprintf(
      "CAUTION (verification coverage %.1f%% [%.1f%%, %.1f%%] is below nominal %.0f%%; SEs may be anti-conservative; verify with validate_design_point())",
      100 * check$cov, 100 * check$cov_lo, 100 * check$cov_hi, 100 * check$nominal
    )
  } else {
    coverage_note(check, detection)
  }
  list(status = status, short_label = short, detail = detail, cov = check$cov,
       cov_lo = check$cov_lo, cov_hi = check$cov_hi, nominal = check$nominal)
}

coverage_note <- function(check, detection) {
  null_note <- if (identical(detection, "Type I error")) {
    "Coverage at zero = %.1f%% [%.1f%%, %.1f%%]. Confirm false positives independently with validate_design_point()"
  } else if (identical(detection, "Power")) {
    "Coverage at the planned effect = %.1f%% [%.1f%%, %.1f%%]; null Type I error not checked; confirm with validate_design_point()"
  } else {
    "Verification coverage = %.1f%% [%.1f%%, %.1f%%]; confirm planned-condition coverage and width attainment on a fresh seed with validate_design_point()"
  }
  sprintf(paste0("UNVERIFIED (", null_note, ")"),
          100 * check$cov, 100 * check$cov_lo, 100 * check$cov_hi)
}

inferential_validity_labels <- function(cov_vec, n_valid_vec, alpha) {
  vapply(seq_along(cov_vec), function(i) {
    assess_inferential_validity(cov_vec[i], n_valid_vec[i], alpha)$short_label
  }, character(1L))
}

detect_exploratory_regimes <- function(spec) {
  dgp <- spec$dgp
  des <- dgp$design
  reasons <- character()
  has_slopes <- (!identical(spec$analysis_re, "intercept_only")) ||
    (length(dgp$tau_subj) > 1L && any(abs(dgp$tau_subj[-1L]) > 1e-12)) ||
    (length(dgp$tau_item) > 1L && any(abs(dgp$tau_item[-1L]) > 1e-12))
  if (!is.null(des$items_per_subject)) {
    if (has_slopes) {
      reasons <- c(
        reasons,
        sprintf("partial item presentation (items_per_subject = %d) with random slopes", des$items_per_subject)
      )
    } else {
      reasons <- c(
        reasons,
        sprintf("partial item presentation (items_per_subject = %d)", des$items_per_subject)
      )
    }
  }
  if (isTRUE(des$has_testlet)) {
    pt_sd <- testlet_interaction_sd(dgp)
    if (pt_sd > 0) {
      reasons <- c(
        reasons,
        sprintf("testlet nesting with participant-by-passage local dependence (SD = %.2f; can inflate Type I error)", pt_sd)
      )
    } else {
      reasons <- c(
        reasons,
        "passage/testlet nesting (small passage counts can inflate asymptotic Wald Type I error)"
      )
    }
  }
  n_colons <- lengths(regmatches(spec$effect_col, gregexpr(":", spec$effect_col, fixed = TRUE)))
  if (isTRUE(n_colons >= 2L)) {
    reasons <- c(reasons, sprintf("higher-order interaction (%s)", spec$effect_input))
  }
  reasons
}

plan_table_rows <- function(x, which, sp_hdr) {
  kinds <- vapply(plan_specs(x), detection_label, character(1L))
  rate_kind <- function(rows) {
    if (length(kinds) == 1L) rep(unname(kinds), nrow(rows)) else unname(kinds[as.character(rows$scenario)])
  }
  ver <- x$verified[order(x$verified$n_item, x$verified$n_subj), , drop = FALSE]

  is_opt <- (ver$n_subj == x$optimal$n_subj) & (ver$n_item == x$optimal$n_item)
  opt_idx <- which(is_opt)
  if (length(opt_idx) > 1L) is_opt[-opt_idx[1L]] <- FALSE

  pareto_keys <- if (!is.null(x$verified_pareto) && nrow(x$verified_pareto) > 0L) {
    paste(x$verified_pareto$n_subj, x$verified_pareto$n_item)
  } else {
    character(0)
  }
  is_par <- paste(ver$n_subj, ver$n_item) %in% pareto_keys

  role_lbl <- ifelse(
    is_opt,
    if (isTRUE(x$feasible)) sprintf("Target met (%s)", x$prefer) else "Unconfirmed candidate",
    ifelse(is_par, "Pareto Frontier", "Candidate")
  )

  fmt_mc_pow <- function(p, lo, hi) {
    ifelse(
      is.na(p),
      "-",
      sprintf("%.1f%% [%.1f, %.1f]", p * 100, lo * 100, hi * 100)
    )
  }

  mc_label <- function(df) {
    level <- df$mc_conf_level_used
    if (is.null(level)) return(rep(NA_character_, nrow(df)))
    ifelse(is.finite(level), sprintf("%.8g%%", level * 100), NA_character_)
  }
  ver_cov <- if (x$spec$scale == "logit") ver$coverage else ver$prob_coverage
  ver_clean <- data.frame(
    section = "Verified Candidates and Pareto Designs",
    label = role_lbl,
    n_subj = ver$n_subj,
    n_item = ver$n_item,
    n_trials_scheduled = ver$n_trials_scheduled,
    n_trials_expected = ver$n_trials_expected,
    decision = toupper(ver$decision_status),
    fit_reason = fit_requirement(sp_hdr, ver),
    rate_kind = rate_kind(ver),
    mc_level = mc_label(ver),
    eff_power_ci = fmt_mc_pow(ver$power, ver$power_mc_lo, ver$power_mc_hi),
    rope_ci = if ("rope_excl_prob" %in% names(ver)) fmt_mc_pow(ver$rope_excl_prob, ver$rope_mc_lo, ver$rope_mc_hi) else rep("-", nrow(ver)),
    conditional_power = ver$conditional_power,
    prob_ci_width_pp = ver$prob_ci_width_mean_pp,
    logit_ci_width = ver$logit_ci_width_mean,
    aipe_prob = ver$aipe_prob,
    joint_prob = if (is.null(ver$joint_prob)) NA_real_ else ver$joint_prob,
    validity_status = inferential_validity_labels(ver_cov, ver$n_valid, x$spec$alpha),
    valid_rate = ver$valid_rate,
    singular_rate = ver$singular_rate,
    coverage = ver_cov,
    stringsAsFactors = FALSE
  )

  pareto_only <- ver_clean[is_par, , drop = FALSE]

  sens_clean <- NULL
  if (!is.null(x$sensitivity)) {
    s <- x$sensitivity
    cap <- paste0(toupper(substring(s$scenario, 1L, 1L)), substring(s$scenario, 2L))
    s_cov <- if (x$spec$scale == "logit") s$coverage else s$prob_coverage
    sens_src_lbl <- attr(s, "source_scenario")
    if ((is.null(sens_src_lbl) || !length(sens_src_lbl)) && "source_scenario" %in% names(s)) {
      sens_src_lbl <- as.character(s$source_scenario[1L])
    }
    sens_scen_tag <- if (!is.null(sens_src_lbl) && length(sens_src_lbl) > 0L &&
                         !is.na(sens_src_lbl[1L]) && nzchar(sens_src_lbl[1L])) {
      sprintf(" [scenario: %s]", sens_src_lbl[1L])
    } else {
      ""
    }
    sens_clean <- data.frame(
      section = sprintf(
        "Random-Slope Sensitivity at (N_subj = %d, N_item = %d)%s",
        x$optimal$n_subj, x$optimal$n_item, sens_scen_tag
      ),
      label = sprintf("%s (%.2fx slope SD)", cap, s$slope_multiplier),
      n_subj = s$n_subj,
      n_item = s$n_item,
      n_trials_scheduled = s$n_trials_scheduled,
      n_trials_expected = s$n_trials_expected,
      decision = toupper(s$decision_status),
      fit_reason = fit_requirement(sp_hdr, s),
      rate_kind = sensitivity_labels(sp_hdr, s),
      mc_level = mc_label(s),
      eff_power_ci = fmt_mc_pow(s$power, s$power_mc_lo, s$power_mc_hi),
      rope_ci = if ("rope_excl_prob" %in% names(s)) fmt_mc_pow(s$rope_excl_prob, s$rope_mc_lo, s$rope_mc_hi) else rep("-", nrow(s)),
      conditional_power = s$conditional_power,
      prob_ci_width_pp = s$prob_ci_width_mean_pp,
      logit_ci_width = s$logit_ci_width_mean,
      aipe_prob = s$aipe_prob,
      joint_prob = if (is.null(s$joint_prob)) NA_real_ else s$joint_prob,
      validity_status = inferential_validity_labels(s_cov, s$n_valid, x$spec$alpha),
      valid_rate = s$valid_rate,
      singular_rate = s$singular_rate,
      coverage = s_cov,
      stringsAsFactors = FALSE
    )
  }

  rob_clean <- NULL
  if (!is.null(x$robust)) {
    se <- x$robust$scenario_evaluations
    rc_verified <- isTRUE(x$robust$feasible_standard) && isTRUE(x$robust$feasible_robust)
    opt_s <- x$robust$optimal_standard
    opt_r <- x$robust$optimal_robust
    pick_rows <- se[
      (se$n_subj == opt_s$n_subj & se$n_item == opt_s$n_item) |
        (se$n_subj == opt_r$n_subj & se$n_item == opt_r$n_item),
      ,
      drop = FALSE
    ]
    if (nrow(pick_rows) > 0L) {
      p_cov <- if (x$spec$scale == "logit") pick_rows$coverage else pick_rows$prob_coverage
      rob_clean <- data.frame(
        section = if (!rc_verified) "Multi-Scenario Candidates (increment undetermined)" else sprintf(
          "Multi-Scenario Robustness (All-Scenario Increment: %+d Subj, %+d Items)",
          x$robust$delta_subj, x$robust$delta_item
        ),
        label = sprintf("%s @ (%d, %d)", pick_rows$scenario, pick_rows$n_subj, pick_rows$n_item),
        n_subj = pick_rows$n_subj,
        n_item = pick_rows$n_item,
        n_trials_scheduled = pick_rows$n_trials_scheduled,
        n_trials_expected = pick_rows$n_trials_expected,
        decision = toupper(pick_rows$decision_status),
        fit_reason = fit_requirement(sp_hdr, pick_rows),
        rate_kind = rate_kind(pick_rows),
        mc_level = mc_label(pick_rows),
        eff_power_ci = fmt_mc_pow(pick_rows$power, pick_rows$power_mc_lo, pick_rows$power_mc_hi),
        rope_ci = if ("rope_excl_prob" %in% names(pick_rows)) fmt_mc_pow(pick_rows$rope_excl_prob, pick_rows$rope_mc_lo, pick_rows$rope_mc_hi) else rep("-", nrow(pick_rows)),
        conditional_power = pick_rows$conditional_power,
        prob_ci_width_pp = pick_rows$prob_ci_width_mean_pp,
        logit_ci_width = pick_rows$logit_ci_width_mean,
        aipe_prob = pick_rows$aipe_prob,
        joint_prob = if (is.null(pick_rows$joint_prob)) NA_real_ else pick_rows$joint_prob,
        validity_status = inferential_validity_labels(p_cov, pick_rows$n_valid, x$spec$alpha),
        valid_rate = pick_rows$valid_rate,
        singular_rate = pick_rows$singular_rate,
        coverage = p_cov,
        stringsAsFactors = FALSE
      )
    }
  }

  if (identical(which, "sensitivity") && is.null(sens_clean)) {
    cli::cli_abort(c(
      "Random-slope sensitivity analysis was not run for {.arg x} (stored {.code sensitivity} is NULL).",
      "i" = "Run {.fn optimize_sample_size} with {.code nsim_sensitivity > 0} on a DGP with non-zero random slopes, or use {.code which = 'verified'} / {.code 'combined'}."
    ))
  }
  if (identical(which, "robust") && is.null(rob_clean)) {
    cli::cli_abort(c(
      "Multi-scenario robustness analysis was not run for {.arg x} (stored {.code robust} is NULL).",
      "i" = "Supply {.arg scenarios} to {.fn optimize_sample_size}, or use {.code which = 'verified'} / {.code 'combined'}."
    ))
  }

  tbl_df <- switch(
    which,
    verified = ver_clean,
    pareto = pareto_only,
    sensitivity = sens_clean,
    robust = rob_clean,
    combined = do.call(rbind, Filter(Negate(is.null), list(ver_clean, rob_clean, sens_clean)))
  )
  list(data = tbl_df, robust = !is.null(rob_clean), sensitivity = !is.null(sens_clean))
}

#' @rdname as_gt
#' @export
as_gt.glmmplanr_result <- function(
  x,
  which = c("combined", "verified", "pareto", "sensitivity", "robust"),
  ...
) {
  which <- match.arg(which)
  check_plan_targets(x)
  sp_hdr <- selected_spec(x)
  rows <- plan_table_rows(x, which, sp_hdr)
  tbl_df <- rows$data
  levels_used <- unique(tbl_df$mc_level)
  single_level <- length(levels_used) == 1L && !is.na(levels_used)
  mc_note <- if (single_level) {
    tbl_df$mc_level <- NULL
    paste(levels_used, "Wilson intervals")
  } else if (all(is.na(levels_used))) {
    tbl_df$mc_level <- NULL
    "Wilson intervals (row levels unavailable in this saved plan)"
  } else {
    "Wilson intervals at the MC level shown in each row"
  }
  if (all(is.na(tbl_df$aipe_prob))) {
    tbl_df$aipe_prob <- tbl_df$joint_prob <- NULL
    has_aipe <- FALSE
  } else {
    has_aipe <- TRUE
  }

  size_cols <- c("n_subj", "n_item", "n_trials_scheduled", "n_trials_expected")

  shown <- unique(tbl_df$rate_kind)
  if (!length(shown)) shown <- detection_label(sp_hdr)
  mixed <- length(shown) > 1L
  show_detection <- any(!is.na(shown))
  rate_label <- if (mixed || !show_detection) "Detection" else shown
  if (!mixed) tbl_df$rate_kind <- NULL
  if (!any(nzchar(tbl_df$fit_reason))) tbl_df$fit_reason <- NULL
  scen_hdr_suffix <- ""
  if (!is.null(x$robust$specs) && !is.null(x$optimal$scenario) &&
      length(x$optimal$scenario) > 0L && (x$optimal$scenario[1L] %in% names(x$robust$specs))) {
    opt_sc <- as.character(x$optimal$scenario[1L])
    scen_hdr_suffix <- sprintf(
      " | scenario = %s [evaluated: %s]",
      opt_sc, paste(names(x$robust$specs), collapse = ", ")
    )
  }

  has_rope <- identical(sp_hdr$criterion, "rope")
  if (!has_rope) {
    tbl_df$rope_ci <- NULL
  }

  crit_hdr <- switch(
    sp_hdr$criterion,
    power = sprintf("criterion = power >= %.0f%%", sp_hdr$power_min * 100),
    ci_width = sprintf("criterion = ci_width <= %g %s (>= %.0f%%)", sp_hdr$ci_width, sp_hdr$scale, sp_hdr$ci_assurance * 100),
    both = sprintf("criterion = power >= %.0f%% & width <= %g %s (>= %.0f%%)", sp_hdr$power_min * 100, sp_hdr$ci_width, sp_hdr$scale, sp_hdr$ci_assurance * 100),
    joint = sprintf("criterion = joint detect & width <= %g %s >= %.0f%%", sp_hdr$ci_width, sp_hdr$scale, sp_hdr$power_min * 100),
    rope = sprintf("criterion = ROPE [%g, %g %s] excl. >= %.0f%%", sp_hdr$rope[1L], sp_hdr$rope[2L], sp_hdr$scale, sp_hdr$power_min * 100)
  )
  if (!is.null(sp_hdr$dgp$trial_process)) scen_hdr_suffix <- paste0(scen_hdr_suffix, " | attentive first-trial values")
  hdr_tail <- paste0(" | ", crit_hdr, scen_hdr_suffix)

  p_kind_gt <- prob_target_kind(sp_hdr)
  gt_sub_fmt <- if (identical(p_kind_gt, "absolute")) {
    "Focal target: %s (%s absolute probability = %.1f%% | cond. beta = %.3f logit | scale = %s | prefer = %s%s)"
  } else if (identical(p_kind_gt, "difference")) {
    "Focal effect: %s (%s diff = %+.1f pp | cond. beta = %.3f logit | scale = %s | prefer = %s%s)"
  } else if (can_define_null_target(sp_hdr)) {
    "Focal effect: %s (%s weighted contrast = %+.1f pp | cond. beta = %.3f logit | scale = %s | prefer = %s%s)"
  } else {
    "Focal target: %s (%s weighted contrast = %+.1f pp | cond. beta = %.3f logit | scale = %s | prefer = %s%s)"
  }
  gt_obj <- gt::gt(tbl_df, groupname_col = "section", rowname_col = "label") |>
    gt::tab_header(
      title = "Two-Dimensional GLMM Sample Size Plan & Trustworthiness Summary",
      subtitle = sprintf(
        gt_sub_fmt,
        sp_hdr$effect_input, sp_hdr$prob_estimand, sp_hdr$true_prob_diff_pp,
        sp_hdr$true_beta, sp_hdr$scale, x$prefer, hdr_tail
      )
    ) |>
    gt::cols_label(
      n_subj = "N_subj",
      n_item = "N_item",
      n_trials_scheduled = "Sched. Trials",
      n_trials_expected = "Exp. Obs",
      decision = "Search Target",
      eff_power_ci = paste(if (sp_hdr$failure_policy == "effective") "Effective" else "Conditional", rate_label, "[MC CI]"),
      conditional_power = paste("Cond.", rate_label),
      prob_ci_width_pp = "Mean width (pp)",
      logit_ci_width = "Mean width (logit)",
      validity_status = "Inferential Validity",
      valid_rate = "Valid",
      singular_rate = "Singular",
      coverage = if (identical(rate_label, "Power")) "H1 Coverage" else "Coverage"
    ) |>
    gt::tab_spanner(
      label = "Balanced Sample Size",
      columns = size_cols
    ) |>
    gt::tab_spanner(
      label = "Inferential Validity & Estimation Health",
      columns = c("validity_status", "coverage", "valid_rate", "singular_rate")
    ) |>
    gt::fmt_number(
      columns = c("n_trials_scheduled", "n_trials_expected"),
      decimals = 0,
      use_seps = TRUE
    ) |>
    gt::fmt_percent(
      columns = c("conditional_power", "valid_rate", "singular_rate", "coverage"),
      decimals = 1
    ) |>
    gt::fmt_number(columns = "prob_ci_width_pp", decimals = 2) |>
    gt::fmt_number(columns = "logit_ci_width", decimals = 3) |>
    gt::sub_missing(missing_text = "-")

  if (mixed) gt_obj <- gt::cols_label(gt_obj, rate_kind = "Detection measures")
  if (!is.null(tbl_df$fit_reason)) gt_obj <- gt::cols_label(gt_obj, fit_reason = "Valid-fit requirement")
  if (!is.null(tbl_df$mc_level)) gt_obj <- gt::cols_label(gt_obj, mc_level = "MC level")
  if (has_rope) {
    rope_lbl <- sprintf(
      "%s ROPE Excl. [%g, %g %s] [MC CI]",
      if (sp_hdr$failure_policy == "effective") "Effective" else "Conditional",
      sp_hdr$rope[1L], sp_hdr$rope[2L], sp_hdr$scale
    )
    gt_obj <- gt::cols_label(gt_obj, rope_ci = rope_lbl)
  }

  dec_cols <- c(
    "decision", "fit_reason", "mc_level", "rate_kind", "eff_power_ci",
    if (has_rope) "rope_ci",
    "conditional_power", "prob_ci_width_pp", "logit_ci_width",
    if (has_aipe) c("aipe_prob", "joint_prob")
  )
  if (has_aipe) {
    gt_obj <- gt_obj |>
      gt::cols_label(aipe_prob = "Width attainment", joint_prob = "Detect and meet width") |>
      gt::fmt_percent(columns = c("aipe_prob", "joint_prob"), decimals = 1)
  }
  gt_obj <- gt_obj |>
    gt::tab_spanner(
      label = if (show_detection) paste0(rate_label, ", Precision & MC Decision") else "Precision & MC Decision",
      columns = intersect(dec_cols, names(tbl_df))
    )

  if (!show_detection) {
    gt_obj <- gt::cols_hide(gt_obj, columns = intersect(c("eff_power_ci", "conditional_power", "joint_prob"), names(tbl_df)))
  }
  gate_note <- if (sp_hdr$failure_policy == "conditional") {
    sprintf(" A valid-fit rate below %g%% gives FAIL regardless of the interval. Rates use valid fits.", 100 * sp_hdr$min_valid_rate)
  } else " Failed fits count as misses."
  opt_sections_note <- if (identical(which, "combined")) {
    omitted <- c(
      if (!rows$robust) "multi-scenario robustness",
      if (!rows$sensitivity) "random-slope sensitivity"
    )
    if (length(omitted) > 0L) {
      sprintf(" Not run in this plan: %s.", paste(omitted, collapse = ", "))
    } else {
      ""
    }
  } else {
    ""
  }
  sing_note <- if (any(is.na(tbl_df$singular_rate))) {
    " Boundary singularity ('Singular') is not applicable ('-') under regularized/Bayesian estimation."
  } else {
    ""
  }
  exp_regimes <- detect_exploratory_regimes(sp_hdr)
  exp_note <- if (length(exp_regimes) > 0L) {
    sprintf(
      " Exploratory regime (%s): nominal coverage and null Type I error are not pre-benchmarked across schedules; confirm at the chosen design via validate_design_point().",
      paste(exp_regimes, collapse = "; ")
    )
  } else {
    ""
  }
  sched_note <- if (!is.null(x$robust) && isTRUE(x$robust$schedules_differ)) {
    sprintf(
      " Scheduled trials differ across scenarios (at selected design: %s).",
      format_scenario_counts(x$robust$robust_trials_by_scenario)
    )
  } else {
    ""
  }
  gt_obj |>
    gt::tab_source_note(
      source_note = sprintf(
        "Target Status uses %s (Morris et al., 2019) for %s: PASS (MC lower >= target), INDETERMINATE (straddles target), FAIL (MC upper < target or a required check failed).%s Confirm interval coverage and, where applicable, false positives independently with validate_design_point().%s%s%s%s Seed = %d.",
        mc_note,
        crit_hdr,
        gate_note,
        opt_sections_note,
        sing_note,
        exp_note,
        sched_note,
        x$search_meta$seed
      )
    )
}

#' @rdname as_gt
#' @export
as_gt.glmmplanr_stress_test <- function(x, ...) {
  df <- as.data.frame(x)
  label <- attr(x, "detection_label")
  if (is.null(label)) label <- "Detection"
  gt::gt(df, rowname_col = "model") |>
    gt::tab_header(
      title = "GLMM Specification Mismatch Stress-Test",
      subtitle = sprintf("Paired simulations under the supplied model (N_subj = %d, N_item = %d)", df$n_subj[1L], df$n_item[1L])
    ) |>
    gt::cols_hide(columns = c("n_subj", "n_item")) |>
    gt::cols_label(
      power = paste(label, "(planned)"),
      conditional_power = paste("Cond.", label),
      valid_rate = "Valid",
      type1_error = "Type I error (null simulation)",
      ci_width_mean = "Mean width (logit)",
      prob_ci_width_mean_pp = "Mean width (pp)",
      coverage = "Coverage",
      singular_rate = "Singular",
      rmse = "RMSE",
      type_m_error = "Type M"
    ) |>
    gt::fmt_percent(
      columns = c("power", "conditional_power", "valid_rate", "type1_error", "coverage", "singular_rate"),
      decimals = 1
    ) |>
    gt::fmt_number(columns = c("ci_width_mean", "rmse"), decimals = 3) |>
    gt::fmt_number(columns = c("prob_ci_width_mean_pp", "type_m_error"), decimals = 2) |>
    gt::sub_missing(missing_text = "-")
}

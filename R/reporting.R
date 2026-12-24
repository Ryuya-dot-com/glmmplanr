#' Display Sample Size or Model Comparison Results in a `gt` Table
#'
#' Formats verified Pareto-frontier sample sizes, scheduled vs. post-attrition
#' trial counts, effective and conditional power with Monte Carlo uncertainty
#' intervals, percentage-point and logit 95% interval widths, convergence /
#' singularity rates, multi-scenario robustness increments, and random-slope
#' sensitivity analyses. At zero effect the detection column gives Type I
#' error. Tables mixing zero and nonzero effects identify the quantity per row.
#' Conditional decisions require the minimum valid-fit rate even when the
#' interval alone would pass.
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
#' table <- as_gt(plan)
#' if (interactive()) print(table)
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
  nominal <- 1.0 - alpha
  if (is.null(cov) || is.null(n_valid) || length(cov) == 0L || length(n_valid) == 0L ||
      !is.finite(cov[1L]) || !is.finite(n_valid[1L]) || n_valid[1L] < 1L) {
    return(list(
      status = "unverified",
      short_label = "Unverified",
      detail = "UNVERIFIED (no valid fits to inspect coverage; run validate_design_point())",
      cov = NA_real_, cov_lo = NA_real_, cov_hi = NA_real_, nominal = nominal
    ))
  }
  cov1 <- cov[1L]
  nv1 <- as.integer(n_valid[1L])
  k_cov <- max(0L, min(nv1, as.integer(round(cov1 * nv1))))
  ci <- wilson_mc_ci(k_cov, nv1, conf_level = 0.95)
  cov_lo <- unname(ci["lo"])
  cov_hi <- unname(ci["hi"])
  if (nv1 >= 20L && is.finite(cov_hi) && cov_hi < (nominal - 0.02)) {
    return(list(
      status = "caution_low_coverage",
      short_label = "Caution: Low Cov.",
      detail = sprintf(
        "CAUTION (verification coverage %.1f%% [%.1f%%, %.1f%%] is below nominal %.0f%%; SEs may be anti-conservative; verify with validate_design_point())",
        100 * cov1, 100 * cov_lo, 100 * cov_hi, 100 * nominal
      ),
      cov = cov1, cov_lo = cov_lo, cov_hi = cov_hi, nominal = nominal
    ))
  }
  null_note <- if (identical(detection, "Type I error")) {
    "Coverage at zero = %.1f%% [%.1f%%, %.1f%%]. Confirm false positives independently with validate_design_point()"
  } else if (identical(detection, "Power")) {
    "Coverage at the planned effect = %.1f%% [%.1f%%, %.1f%%]; null Type I error not checked; confirm with validate_design_point()"
  } else {
    "Verification coverage = %.1f%% [%.1f%%, %.1f%%]; confirm planned-condition coverage and width attainment on a fresh seed with validate_design_point()"
  }
  list(
    status = "unverified",
    short_label = "Unverified",
    detail = sprintf(paste0("UNVERIFIED (", null_note, ")"), 100 * cov1, 100 * cov_lo, 100 * cov_hi),
    cov = cov1, cov_lo = cov_lo, cov_hi = cov_hi, nominal = nominal
  )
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

assess_boundary_sensitivity <- function(x) {
  if (!isTRUE(x$feasible) || is.null(x$optimal) || nrow(x$optimal) == 0L) {
    return(NULL)
  }
  opt <- x$optimal[1L, , drop = FALSE]
  if (!identical(opt$decision_status, "pass")) return(NULL)
  sp <- selected_spec(x)
  margin_of_row <- function(r) {
    switch(
      sp$criterion,
      power = r$power_mc_lo - sp$power_min,
      ci_width = r$aipe_mc_lo - sp$ci_assurance,
      both = pmin(r$power_mc_lo - sp$power_min, r$aipe_mc_lo - sp$ci_assurance),
      joint = r$joint_mc_lo - sp$power_min,
      rope = r$rope_mc_lo - sp$power_min
    )
  }
  opt_margin <- margin_of_row(opt)
  if (!is.finite(opt_margin)) return(NULL)

  ver <- x$verified
  indet_comp <- if (!is.null(ver) && nrow(ver) > 0L) {
    ver[
      ver$decision_status == "indeterminate" &
        ver$n_trials_scheduled >= 0.75 * opt$n_trials_scheduled &
        ver$n_trials_scheduled <= 1.50 * opt$n_trials_scheduled,
      ,
      drop = FALSE
    ]
  } else {
    NULL
  }
  n_indet <- if (is.null(indet_comp)) 0L else nrow(indet_comp)

  near_boundary <- (opt_margin < 0.05) ||
    (!is.null(ver) && any(ver$decision_status == "indeterminate" &
                          ver$n_trials_scheduled >= opt$n_trials_scheduled))
  if (!near_boundary) return(NULL)

  buffer_row <- NULL
  if (!is.null(ver) && nrow(ver) > 0L) {
    pass_more <- ver[
      ver$decision_status == "pass" &
        ver$n_trials_scheduled > opt$n_trials_scheduled,
      ,
      drop = FALSE
    ]
    if (nrow(pass_more) > 0L) {
      m_more <- margin_of_row(pass_more)
      better <- which(is.finite(m_more) & m_more > opt_margin + 0.01)
      if (length(better) > 0L) {
        sub_b <- pass_more[better, , drop = FALSE]
        pref_rk <- integer(nrow(sub_b))
        pref_rk[preference_order(sub_b, prefer = x$prefer)] <- seq_len(nrow(sub_b))
        tr_col <- if ("n_trials_scheduled_max" %in% names(sub_b)) sub_b$n_trials_scheduled_max else sub_b$n_trials_scheduled
        ord <- order(tr_col, pref_rk)
        buffer_row <- sub_b[ord[1L], , drop = FALSE]
        buffer_row$mc_margin <- margin_of_row(buffer_row)
      }
    }
  }

  list(
    opt_margin = opt_margin,
    n_indeterminate_nearby = n_indet,
    buffer = buffer_row
  )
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
      subtitle = sprintf("Paired Monte Carlo evaluation under Maximal DGP (N_subj = %d, N_item = %d)", df$n_subj[1L], df$n_item[1L])
    ) |>
    gt::cols_hide(columns = c("n_subj", "n_item")) |>
    gt::cols_label(
      power = paste(label, "(planned)"),
      conditional_power = paste("Cond.", label),
      valid_rate = "Valid",
      type1_error = "Type I error (null simulation)",
      ci_width_mean = "CI (logit)",
      prob_ci_width_mean_pp = "CI (pp)",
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

style_plot_annotations <- function(p, show_annotations) {
  if (!is.logical(show_annotations) || length(show_annotations) != 1L || is.na(show_annotations)) {
    cli::cli_abort("{.arg show_annotations} must be TRUE or FALSE.")
  }
  if (show_annotations) return(p)
  if (inherits(p, "plotly")) return(plotly::layout(p, title = list(text = "")))
  p + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
}

#' Plot Sample Size Trade-offs and Scenario Comparisons
#'
#' @param x A `"glmmplanr_result"` object.
#' @param type Visualization type:
#'   * `"verified"` (default for exact pairs) compares verified Monte Carlo
#'     rates and mean widths at the evaluated pairs. Intervals quantify
#'     simulation uncertainty. Check the selected design independently.
#'   * `"contour"` (default for ranges) shows the predicted rate for the chosen
#'     criterion. For `"both"`, read power and width attainment separately.
#'     For `"joint"`, the two events must occur in the same study.
#'     ROPE exclusion counts intervals entirely outside the region.
#'     Dashed lines indicate targets where they cross the surface.
#'   * `"pareto"` shows trade-offs among confirmed candidates.
#'     Unevaluated pairs may also be feasible.
#'   * `"surface3d"` shows an interactive `plotly` surface for a range search.
#'     Height and colour show predictions. Grid lines follow evenly spaced
#'     sample sizes and are thinned on dense grids. A black line marks the
#'     target where the surface crosses it. Hover over a grid point to check
#'     whether it was simulated. For a single scenario, verification estimates
#'     are shown separately when available. The diamond marks the selected
#'     estimate, which may differ from the predicted height. For `"both"`,
#'     height shows power and hover text also gives width attainment.
#'   * `"scenarios"` compares verified rates, Monte Carlo intervals and
#'     mean interval widths across the supplied scenarios.
#' @param metric Optional override for `"contour"` and `"surface3d"`.
#'   Choose `"power"` for detection, `"ci_width"` for mean interval width
#'   on the target scale, `"prob_ci_width_pp"` for mean interval width in
#'   percentage points, or `"aipe_prob"` for the probability of meeting
#'   the width limit. Changing the displayed metric leaves decisions unchanged.
#'   At zero effect, `"power"` displays Type I error. When scenarios mix zero
#'   and nonzero effects, examine detection separately in `as_gt(x, "robust")`.
#'   Predicted values alone cannot establish that a design passed.
#'   Check `x$verified` for decisions. Only a selected design meeting
#'   the target receives a diamond. Confirm it with [validate_design_point()].
#' @param show_pareto_frontier Logical; overlay the non-dominated `(N_subj, N_item)`
#'   Pareto frontier on `"contour"` plots (default `TRUE`).
#' @param ... Additional arguments (unused).
#' @param candidates For `"verified"` (all verified pairs by default)
#'   and `"scenarios"`, an optional data frame with `n_subj`
#'   and `n_item` columns giving the verified design pairs to display.
#'   Scenario plots default to the designs selected under the standard scenario and
#'   across all scenarios, with one row of panels if the selections coincide.
#'   Increase the saved figure height when showing many designs.
#' @param show_annotations Logical; show automatic titles, subtitles and
#'   captions (default `FALSE`). Axis labels, legends, facets, and data labels
#'   remain visible.
#' @details Static figures use [ggplot2::theme_bw()]; add [ggplot2::labs()]
#'   to supply your own title or caption. The 3D plot uses a white background
#'   and can be edited with [plotly::layout()].
#' @return A `ggplot` object or `plotly` htmlwidget.
#' @examples
#' # Reuse the two allocations from the vocabulary study.
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' plot(plan, type = "pareto")
#' @export
plot.glmmplanr_result <- function(
  x,
  type = c("contour", "surface3d", "pareto", "scenarios", "verified"),
  metric = c("power", "ci_width", "prob_ci_width_pp", "aipe_prob"),
  show_pareto_frontier = TRUE,
  ...,
  candidates = NULL,
  show_annotations = FALSE
) {
  exact <- !is.null(x$search_meta$allocations)
  if (missing(type) && exact) type <- "verified"
  type <- match.arg(type)
  check_plan_targets(x)
  metric_missing <- missing(metric)
  if (exact && type %in% c("contour", "surface3d"))
    cli::cli_abort("Use the verified plot for exact pairs. A surface could imply untested combinations.")
  if (type %in% c("scenarios", "verified")) {
    if (!metric_missing) cli::cli_abort("This plot uses the planned criterion. Omit metric.")
    p <- plot_scenario_comparison(x, candidates, verified = type == "verified")
  } else {
    if (metric_missing) {
      metric <- plan_rate_names(x$spec)
    } else {
      metric <- match.arg(metric)
      if (metric == "aipe_prob" && is.null(x$spec$ci_width)) {
        cli::cli_abort("{.code metric = 'aipe_prob'} requires a specification with a finite {.arg ci_width} bound.")
      }
    }
    if (type != "pareto" && "power" %in% metric) {
      specs <- plan_specs(x)
      labels <- vapply(specs, detection_label, character(1L))
      if (anyNA(labels)) {
        cli::cli_abort("Detection power is undefined when a target has no attainable zero null. Use {.code metric = 'ci_width'}.")
      }
      if (length(unique(labels)) > 1L) {
        cli::cli_abort("Power and Type I error cannot share a surface. Inspect individual scenarios with {.code as_gt(x, 'robust')}.")
      }
      x$spec <- specs[[1L]]
    }
    p <- switch(type,
      contour = plot_contour_2d(x, metric = metric, show_pareto_frontier = show_pareto_frontier),
      surface3d = plot_surface_3d(x, metric = metric),
      pareto = plot_pareto_curve(x))
  }
  style_plot_annotations(p, show_annotations)
}

# Use the same rates for predicted surfaces and verified scenario results.
# Internal names for joint and ROPE rates are not public metric arguments.
plan_rate_names <- function(spec) {
  switch(spec$criterion,
    power = "power", ci_width = "aipe_prob", both = c("power", "aipe_prob"),
    joint = "joint_prob", rope = "rope_excl_prob"
  )
}

plan_plot_metric <- function(spec, metric) {
  if (metric == "power" && identical(detection_label(spec), "Type I error")) {
    return(list(label = "Type I error", target = spec$alpha, prediction = "pred_power",
                observed = "power", rate = TRUE))
  }
  label <- switch(metric,
    power = "Power", aipe_prob = "Width attainment",
    joint_prob = "Joint attainment", rope_excl_prob = "ROPE exclusion",
    ci_width = sprintf("Mean CI width (%s)", spec$scale),
    prob_ci_width_pp = "Mean CI width (pp)"
  )
  target <- if (metric %in% plan_rate_names(spec)) {
    if (metric == "aipe_prob") spec$ci_assurance else spec$power_min
  } else NA_real_
  list(label = label, target = target,
    prediction = if (metric == "rope_excl_prob") "pred_rope_prob" else paste0("pred_", metric),
    observed = switch(metric, ci_width = "ci_width_mean", prob_ci_width_pp = "prob_ci_width_mean_pp", metric),
    rate = !metric %in% c("ci_width", "prob_ci_width_pp"))
}

plot_scenario_comparison <- function(x, candidates, verified = FALSE) {
  robust <- x$robust
  ev <- robust$scenario_evaluations
  if (verified && is.null(robust)) {
    ev <- x$verified
    ev$scenario <- "Planned"
    robust <- list(standard_scenario = "Planned", specs = list(Planned = x$spec))
  }
  if (verified && is.null(candidates)) candidates <- x$verified[c("n_subj", "n_item")]
  if (is.null(ev) || !nrow(ev)) {
    cli::cli_abort("Scenario plots require a plan computed with multiple {.arg scenarios}.")
  }
  coord <- c("n_subj", "n_item")
  if (is.null(candidates)) {
    candidates <- rbind(robust$optimal_standard[coord], robust$optimal_robust[coord])
  }
  if (!is.data.frame(candidates) || !all(coord %in% names(candidates)) || !nrow(candidates)) {
    cli::cli_abort("Supply verified designs in a data frame with {.field n_subj} and {.field n_item} columns.")
  }
  candidates <- unique(candidates[coord])
  keys <- with(ev, paste(n_subj, n_item))
  chosen <- with(candidates, paste(n_subj, n_item))
  if (!all(chosen %in% keys)) cli::cli_abort("Every candidate must have verified scenario results.")
  ev <- ev[keys %in% chosen, , drop = FALSE]
  label <- function(d) sprintf("%s participants\n%s items in bank", d$n_subj, d$n_item)
  designs <- factor(label(ev), levels = label(candidates))
  presentation <- vapply(seq_len(nrow(ev)), function(i) {
    des <- robust$specs[[as.character(ev$scenario[i])]]$dgp$design
    if (is.null(des)) {
      return(sprintf("%g scheduled trials per participant", ev$n_trials_scheduled[i] / ev$n_subj[i]))
    }
    items <- if (is.null(des$items_per_subject)) ev$n_item[i] else des$items_per_subject
    sprintf("%s items per participant", items)
  }, character(1L))
  scenario <- paste(ev$scenario, presentation, sep = "\n")
  ordered <- order(ev$scenario != robust$standard_scenario, match(ev$scenario, unique(ev$scenario)))
  logit <- identical(x$spec$scale, "logit")
  rate_panels <- lapply(plan_rate_names(x$spec), function(rate) {
    sp <- if (rate == "power") plan_specs(x)[[1L]] else x$spec
    info <- plan_plot_metric(sp, rate)
    prefix <- sub("(_excl)?_prob$", "", rate)
    data.frame(panel = paste(info$label, "(%)"), value = 100 * ev[[rate]],
      lo = 100 * ev[[paste0(prefix, "_mc_lo")]], hi = 100 * ev[[paste0(prefix, "_mc_hi")]],
      target = 100 * info$target)
  })
  width <- data.frame(panel = if (logit) "Mean interval width (logits)" else "Mean interval width (pp)",
    value = if (logit) ev$ci_width_mean else ev$prob_ci_width_mean_pp,
    lo = NA_real_, hi = NA_real_, target = NA_real_)
  points <- data.frame(design = designs, scenario = factor(scenario, levels = rev(unique(scenario[ordered]))),
    decision = ev$decision_status, do.call(rbind, c(rate_panels, list(width))))
  points$panel <- factor(points$panel, levels = unique(points$panel))
  ranges <- points[is.finite(points$value) & is.finite(points$lo) & is.finite(points$hi), ]
  targets <- unique(points[is.finite(points$target), c("panel", "target")])
  p <- ggplot2::ggplot(points, ggplot2::aes(x = .data$value, y = .data$scenario)) +
    ggplot2::geom_vline(data = targets, ggplot2::aes(xintercept = .data$target),
      linetype = "dashed", color = "grey55")
  rate_sample <- if (x$spec$failure_policy == "effective") "all simulated studies" else "valid fits"
  p + ggplot2::geom_segment(data = ranges,
      ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$scenario), color = plot_colours$interval) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$decision, colour = .data$decision), size = 2.8, na.rm = TRUE) +
    ggplot2::geom_text(data = points[!is.finite(points$value), ], x = 0,
      label = "Unavailable", hjust = 0, size = 3) +
    ggplot2::facet_grid(design ~ panel, scales = "free", space = "free_y", switch = "y") +
    ggplot2::expand_limits(x = 0) +
    decision_colours() +
    ggplot2::scale_shape_manual(values = c(pass = 16, indeterminate = 17, fail = 4)) +
    ggplot2::labs(title = "Verified designs across scenarios", x = NULL, y = NULL, shape = "Decision",
      caption = sprintf(paste("Bars show stored Monte Carlo intervals for rates among %s.",
                              "Mean widths use valid fits. Shapes show the plan's criterion decision.", sep = "\n"),
                        rate_sample)) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.spacing.x = ggplot2::unit(1, "lines"), strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 0),
      legend.position = "bottom", plot.title.position = "plot",
      plot.caption.position = "plot", plot.caption = ggplot2::element_text(hjust = 0))
}

#' Plot Fixed-design Validation Results
#'
#' @param x A result from [validate_design_point()].
#' @param type `"rates"` (default) shows planned power, null Type I error, and
#'   interval coverage with Wilson Monte Carlo intervals. For absolute
#'   probability targets it displays coverage and any planned width attainment.
#'   `"patterns"` shows the share of diagnosed studies with at least one
#'   all-correct, all-incorrect, or unobserved participant or item. For the
#'   two extreme scores it also reports the largest observation count seen in
#'   a unit with that pattern. Use [response_patterns()] for counts by unit
#'   in a single dataset.
#' @param metric For `type = "rates"`, leave `NULL` for the overview or select
#'   `"power"` (known nonzero planned effect), `"false_positive"` (verified
#'   zero effects), or `"coverage"` (all available conditions). Individual
#'   plots zoom to include all stored bounds and nominal or planning targets.
#'   The dashed lines do not represent study-specific acceptance limits.
#' @param ... Additional arguments (unused).
#' @inheritParams plot.glmmplanr_result
#' @return An editable `ggplot` object. Dashed lines in the rate plot show
#'   nominal or planning targets. These lines are reference values.
#'   The default theme is [ggplot2::theme_bw()]. Add [ggplot2::labs()] to
#'   supply your own title or caption.
#' @examples
#' des <- design_crossed(list(condition = c("a", "b")))
#' dgp <- calibrate_dgp(des, c(a = 0.4, b = 0.6), subj_sd = 0.3, item_sd = 0.4)
#' spec <- specify_target(dgp, "condition", criterion = "power", engine = "bayes_laplace")
#' val <- validate_design_point(spec, 16, 8, nsim = 5L)
#' plot(val)
#' plot(val, metric = "power")
#' plot(val, metric = "false_positive")
#' plot(val, metric = "coverage")
#' plot(val, type = "patterns")
#' @export
plot.glmmplanr_validation <- function(x, type = c("rates", "patterns"), ...,
                                      show_annotations = FALSE, metric = NULL) {
  type <- match.arg(type)
  if (!is.null(metric)) {
    if (type != "rates") cli::cli_abort("{.arg metric} is only available for rate plots.")
    metric <- match.arg(metric, c("power", "false_positive", "coverage"))
    if (!is.null(attr(x, "validation_key"))) summary(x)
  }
  settings <- attr(x, "validation_settings")
  cols <- c("condition", "nsim", "n_valid", "detection", "detection_lo", "detection_hi",
            "coverage", "coverage_lo", "coverage_hi", "width_attainment", pattern_columns)
  if (is.null(settings) || !nrow(x) || !all(cols %in% names(x)) || anyDuplicated(x$condition)) {
    cli::cli_abort("Plot the complete result from {.fn validate_design_point}.")
  }
  subtitle <- sprintf("%s participants / %s items in bank / %s items per participant",
    settings$n_subj, settings$n_item, settings$items_per_subject)
  if (type == "patterns") return(style_plot_annotations(plot_validation_patterns(x, subtitle), show_annotations))

  condition <- ifelse(x$condition == "null", "Null", "Planned")
  studies <- sprintf("%s\n%s/%s valid fits", condition, x$n_valid, x$nsim)
  make_panel <- function(panel, rate, lo, hi, target) {
    data.frame(panel, studies, rate, lo, hi, target)
  }
  coverage <- make_panel("Interval coverage", x$coverage, x$coverage_lo, x$coverage_hi, 1 - settings$alpha)
  width_bounds <- function(df) {
    if (all(c("width_attainment_lo", "width_attainment_hi") %in% names(df))) {
      list(lo = df$width_attainment_lo, hi = df$width_attainment_hi)
    } else {
      denom <- if (settings$failure_policy == "effective") df$nsim else df$n_valid
      ci <- vapply(seq_len(nrow(df)), function(i) {
        k_i <- if (is.finite(df$width_attainment[i]) && denom[i] > 0L) {
          round(df$width_attainment[i] * denom[i])
        } else {
          NA_integer_
        }
        wilson_mc_ci(k_i, denom[i], settings$mc_conf_level)
      }, numeric(2L))
      list(lo = unname(ci["lo", ]), hi = unname(ci["hi", ]))
    }
  }
  if (settings$has_null) {
    power_target <- if (settings$criterion %in% c("power", "both")) settings$power_min else NA_real_
    row_zero <- vapply(seq_len(nrow(x)), function(i) {
      cnm <- as.character(x$condition[i])
      if (!is.null(settings$zero_truth_verified) && (cnm %in% names(settings$zero_truth_verified))) {
        return(isTRUE(settings$zero_truth_verified[[cnm]]))
      }
      if (identical(cnm, "null") && !is.null(settings$null_verified)) {
        return(isTRUE(settings$null_verified))
      }
      is.finite(x$true_target[i]) && (x$true_target[i] == 0)
    }, logical(1L))
    det_panel <- ifelse(
      row_zero,
      "Type I error",
      ifelse(x$condition == "null", "Null-input detection",
             ifelse(is.finite(x$true_target), "Power", "Planned-input detection"))
    )
    det_target <- ifelse(
      row_zero,
      settings$alpha,
      ifelse(
        x$condition == "null" | is.na(x$true_target),
        NA_real_,
        power_target
      )
    )
    detection <- make_panel(det_panel, x$detection, x$detection_lo, x$detection_hi, det_target)
    points <- rbind(detection, coverage)
    p_idx <- which(x$condition == "planned")
    if (length(p_idx) > 0L) {
      xp <- x[p_idx, , drop = FALSE]
      sp_p <- studies[p_idx]
      if (!is.null(settings$ci_width) && settings$criterion %in% c("ci_width", "both")) {
        wb <- width_bounds(xp)
        points <- rbind(points, data.frame(
          panel = "Width attainment", studies = sp_p,
          rate = xp$width_attainment, lo = wb$lo, hi = wb$hi,
          target = settings$ci_assurance
        ))
      } else if (!is.null(settings$ci_width) && settings$criterion == "joint" &&
                 all(c("joint_attainment", "joint_attainment_lo", "joint_attainment_hi") %in% names(xp))) {
        points <- rbind(points, data.frame(
          panel = "Joint attainment", studies = sp_p,
          rate = xp$joint_attainment, lo = xp$joint_attainment_lo, hi = xp$joint_attainment_hi,
          target = if (row_zero[p_idx] || is.na(xp$true_target)) NA_real_ else settings$power_min
        ))
      } else if (settings$criterion == "rope" &&
                 all(c("rope_attainment", "rope_attainment_lo", "rope_attainment_hi") %in% names(xp))) {
        points <- rbind(points, data.frame(
          panel = "ROPE exclusion", studies = sp_p,
          rate = xp$rope_attainment, lo = xp$rope_attainment_lo, hi = xp$rope_attainment_hi,
          target = settings$power_min
        ))
      }
    }
  } else {
    points <- coverage
    if (!is.null(settings$ci_width)) {
      wb <- width_bounds(x)
      points <- rbind(points, make_panel("Width attainment", x$width_attainment,
        wb$lo, wb$hi, settings$ci_assurance))
    }
    if (settings$criterion == "rope" &&
        all(c("rope_attainment", "rope_attainment_lo", "rope_attainment_hi") %in% names(x))) {
      points <- rbind(points, make_panel("ROPE exclusion", x$rope_attainment,
        x$rope_attainment_lo, x$rope_attainment_hi, settings$power_min))
    }
  }
  if (!is.null(metric)) {
    panel <- switch(metric, power = "Power", false_positive = "Type I error",
                    coverage = "Interval coverage")
    points <- points[points$panel == panel, , drop = FALSE]
    if (!nrow(points)) {
      cli::cli_abort(if (metric == "power") "Power requires a known nonzero planned effect."
        else "A false-positive rate requires a verified zero effect.")
    }
  }
  points$panel <- factor(
    points$panel,
    levels = c("Power", "Type I error", "Null-input detection", "Planned-input detection", "Interval coverage",
               "Width attainment", "Joint attainment", "ROPE exclusion")
  )
  points$studies <- factor(points$studies, levels = rev(unique(studies[order(x$condition != "null")])))
  ranges <- points[is.finite(points$rate) & is.finite(points$lo) & is.finite(points$hi), ]
  targets <- unique(points[is.finite(points$target), c("panel", "target")])
  rate_denom <- if (settings$failure_policy == "effective") "all scheduled studies" else "valid fits"
  rate_label <- if (settings$has_null) {
    "Detection"
  } else if (settings$criterion == "rope") {
    "ROPE exclusion"
  } else {
    "Width attainment"
  }
  caption <- sprintf("%g%% Wilson Monte Carlo intervals.", 100 * settings$mc_conf_level)
  if (is.null(metric) || metric == "coverage") caption <- paste(caption, "Coverage uses valid fits.")
  if (!identical(metric, "coverage") &&
      (settings$has_null || !is.null(settings$ci_width) || settings$criterion == "rope")) {
    caption <- paste(caption, sprintf("%s uses %s.", rate_label, rate_denom), sep = "\n")
  }
  if (nrow(targets)) caption <- paste(caption, "Dashed lines show nominal or planning targets.")
  span <- c(0, 1)
  if (!is.null(metric) && nrow(ranges)) {
    bounds <- range(ranges$lo, ranges$hi, points$rate, targets$target, finite = TRUE)
    pad <- max(.005, .1 * diff(bounds))
    span <- c(max(0, bounds[1] - pad), min(1, bounds[2] + pad))
  }
  p <- ggplot2::ggplot(points, ggplot2::aes(x = .data$rate, y = .data$studies)) +
    ggplot2::geom_vline(data = targets, ggplot2::aes(xintercept = .data$target),
      linetype = "dashed", color = "grey55") +
    ggplot2::geom_segment(data = ranges,
      ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$studies), color = plot_colours$interval) +
    ggplot2::geom_point(size = 2.6, color = plot_colours$point, na.rm = TRUE) +
    ggplot2::geom_text(data = points[!is.finite(points$rate), ], x = mean(span), label = "Unavailable", size = 3) +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(limits = span, labels = function(v) paste0(100 * v, "%")) +
    ggplot2::labs(title = "Fixed-design validation", subtitle = subtitle, x = "Share of studies", y = NULL,
      caption = caption) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title.position = "plot", plot.caption.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0))
  style_plot_annotations(p, show_annotations)
}

plot_validation_patterns <- function(x, subtitle) {
  labels <- rep(c("All correct", "All incorrect", "Unobserved"), 2L)
  units <- rep(c("Participants", "Items"), each = 3L)
  points <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
    diagnosed <- x$pattern_nsim[i]
    counts <- unlist(x[i, paste0("n_rep_", unit_pattern_names)], use.names = FALSE)
    max_obs <- rep(NA_integer_, length(labels))
    max_obs[labels != "Unobserved"] <- unlist(x[i, observed_max_columns], use.names = FALSE)
    details <- paste0(counts, "/", diagnosed, " studies",
      ifelse(!is.na(max_obs) & counts > 0L, paste0(" / max ", max_obs, " responses"), ""))
    data.frame(condition = if (x$condition[i] == "null") "Null" else "Planned",
      pattern = paste0(units, " - ", labels, "\n", details),
      rate = if (diagnosed > 0L) counts / diagnosed else NA_real_)
  }))
  key <- paste(points$condition, points$pattern)
  points$row <- factor(key, levels = rev(key))
  ggplot2::ggplot(points, ggplot2::aes(x = .data$rate, y = .data$row)) +
    ggplot2::geom_point(size = 2.6, color = plot_colours$point, na.rm = TRUE) +
    ggplot2::facet_wrap(~condition, ncol = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(limits = c(0, 1), labels = function(v) paste0(100 * v, "%")) +
    ggplot2::scale_y_discrete(labels = stats::setNames(points$pattern, key)) +
    ggplot2::labs(title = "Response patterns in validation studies", subtitle = subtitle,
      x = "Share of diagnosed studies with at least one such unit", y = NULL,
      caption = "Max responses is the largest observation count in an extreme-scoring unit.") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title.position = "plot", plot.caption.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0))
}

axis_tile_bounds <- function(vals) {
  u <- sort(unique(vals))
  n <- length(u)
  if (n == 1L) {
    lo <- u - 0.5
    hi <- u + 0.5
  } else {
    mids <- 0.5 * (u[-n] + u[-1L])
    lo <- c(u[1L] - 0.5 * (u[2L] - u[1L]), mids)
    hi <- c(mids, u[n] + 0.5 * (u[n] - u[n - 1L]))
  }
  idx <- match(vals, u)
  list(lo = lo[idx], hi = hi[idx], breaks = u, range = c(lo[1L], hi[n]))
}

is_regular_grid_axis <- function(vals) {
  u <- sort(unique(vals))
  if (length(u) <= 2L) return(TRUE)
  d <- diff(u)
  max(abs(d - d[1L])) <= 1e-8 * max(1.0, abs(d[1L]))
}

plot_contour_2d <- function(x, metric = "power", show_pareto_frontier = TRUE) {
  surf <- x$surface
  opt <- x$optimal
  ev <- unique(x$evaluated[c("n_subj", "n_item")])
  pf <- x$pareto_frontier
  info <- lapply(metric, function(m) plan_plot_metric(x$spec, m))
  labels <- vapply(info, function(m) {
    if (!is.finite(m$target)) return(m$label)
    sprintf("%s (target %g%%)", m$label, 100 * m$target)
  }, "")
  panels <- lapply(seq_along(info), function(i) {
    values <- surf[[info[[i]]$prediction]]
    if (is.null(values)) cli::cli_abort("This saved surface lacks {.val {labels[i]}} predictions.")
    data.frame(n_subj = surf$n_subj, n_item = surf$n_item, prediction = values,
      panel = factor(labels[i], levels = labels))
  })
  surf <- do.call(rbind, panels)
  multiple <- length(info) > 1L
  fill_lbl <- if (multiple) "Predicted\nrate" else paste("Predicted", labels, sep = "\n")

  ux <- sort(unique(surf$n_subj))
  uy <- sort(unique(surf$n_item))
  regular_xy <- is_regular_grid_axis(surf$n_subj) && is_regular_grid_axis(surf$n_item)
  use_tiles <- (!regular_xy) || (length(ux) * length(uy) <= 36L)

  if (use_tiles) {
    bx <- axis_tile_bounds(surf$n_subj)
    by <- axis_tile_bounds(surf$n_item)
    surf$xmin <- bx$lo
    surf$xmax <- bx$hi
    surf$ymin <- by$lo
    surf$ymax <- by$hi
    p <- ggplot2::ggplot(
      surf,
      ggplot2::aes(x = .data$n_subj, y = .data$n_item)
    ) +
      ggplot2::geom_rect(
        ggplot2::aes(
          xmin = .data$xmin,
          xmax = .data$xmax,
          ymin = .data$ymin,
          ymax = .data$ymax,
          fill = .data$prediction
        ),
        color = "white",
        linewidth = 0.35,
        alpha = 0.88
      )
    x_lim <- bx$range
    y_lim <- by$range
  } else {
    p <- ggplot2::ggplot(
      surf,
      ggplot2::aes(x = .data$n_subj, y = .data$n_item)
    ) +
      ggplot2::geom_raster(
        ggplot2::aes(fill = .data$prediction),
        interpolate = TRUE,
        alpha = 0.88
      )
    x_lim <- axis_tile_bounds(ux)$range
    y_lim <- axis_tile_bounds(uy)$range
  }

  if (info[[1L]]$rate) {
    p <- p + ggplot2::scale_fill_viridis_c(
      name = fill_lbl,
      limits = c(0, 1),
      labels = function(v) paste0(round(v * 100), "%"),
      option = "viridis"
    )
  } else {
    p <- p + ggplot2::scale_fill_viridis_c(
      name = fill_lbl,
      direction = -1,
      option = "viridis"
    )
  }

  if (multiple) p <- p + ggplot2::facet_wrap(~panel, nrow = 1L)
  # A target is meaningful only on its own rate scale.
  if (length(ux) > 1L && length(uy) > 1L) {
    for (i in seq_along(info)) {
      target <- info[[i]]$target
      z <- panels[[i]]$prediction
      if (is.finite(target) && any(z < target, na.rm = TRUE) && any(z > target, na.rm = TRUE)) {
        p <- p + dashed_target_contour(panels[[i]], target)
      }
    }
  }

  ev$role <- if (isTRUE(x$feasible)) "Evaluated" else "Evaluated (no confirmed design)"
  p <- p + ggplot2::geom_point(data = ev, ggplot2::aes(shape = .data$role),
    size = 2.1, fill = "#440154", color = "white", stroke = 0.5)
  marks <- stats::setNames(21, ev$role[1L])

  if (isTRUE(x$feasible) && isTRUE(show_pareto_frontier) && !is.null(pf) && nrow(pf) > 0L) {
    pf <- pf[order(pf$n_subj, -pf$n_item), , drop = FALSE]
    if (nrow(pf) >= 2L) {
      p <- p + ggplot2::geom_line(data = pf, color = "#21918C", linewidth = 1, linetype = "twodash")
    }
    pf$role <- "Pareto"
    p <- p + ggplot2::geom_point(data = pf, ggplot2::aes(shape = .data$role),
      size = 3, fill = "#5EC962", color = "#440154")
    marks <- c(marks, Pareto = 22)
  }
  if (isTRUE(x$feasible)) {
    opt$role <- "Selected (target met)"
    p <- p + ggplot2::geom_point(data = opt, ggplot2::aes(shape = .data$role),
      size = 4.4, fill = "#FDE725", color = "#440154", stroke = 1)
    marks <- c(marks, "Selected (target met)" = 23)
  }

  designs <- lapply(plan_specs(x), function(sp) sp$dgp$design)
  target_note <- switch(x$spec$criterion,
    power = "Dashed black = target power", ci_width = "Dashed black = target width assurance",
    both = "Dashed black = separate targets for detection and width attainment",
    joint = "Dashed black = target for detection and width in one study",
    rope = "Dashed black = target ROPE exclusion")
  p <- p +
    ggplot2::scale_shape_manual(name = NULL, values = marks, breaks = names(marks)) +
    ggplot2::coord_cartesian(xlim = x_lim, ylim = y_lim, expand = FALSE, clip = "off") +
    ggplot2::labs(
      title = sprintf("Sample size planning for %s", x$spec$effect_input),
      subtitle = if (isTRUE(x$feasible)) sprintf("Target met at %d participants and %d items",
        opt$n_subj, opt$n_item) else "No confirmed design among evaluated candidates",
      x = sprintf("Participants (multiples of %d)", common_balance(designs, "k_subj")),
      y = sprintf("Items (multiples of %d)", common_balance(designs, "k_item")),
      caption = if (identical(metric, plan_rate_names(x$spec))) paste0(target_note, " where crossed.")
        else "The displayed metric does not change the criterion used for selection."
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom",
      legend.box = "vertical", plot.caption = ggplot2::element_text(hjust = 0, size = 9))

  if (length(ux) <= 10L) {
    p <- p + ggplot2::scale_x_continuous(breaks = ux)
  }
  if (length(uy) <= 10L) {
    p <- p + ggplot2::scale_y_continuous(breaks = uy)
  }

  p
}

plot_surface_3d <- function(x, metric = "power") {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    cli::cli_abort(
      "Package {.pkg plotly} is required for {.code plot(..., type = 'surface3d')}. Please install {.pkg plotly}."
    )
  }
  surf <- x$surface
  opt <- x$optimal
  s_vals <- sort(unique(surf$n_subj))
  i_vals <- sort(unique(surf$n_item))

  info <- plan_plot_metric(x$spec, metric[1L])
  z_title <- info$label
  if (is.null(surf[[info$prediction]])) {
    cli::cli_abort("This saved surface lacks {.val {z_title}} predictions.")
  }
  z_opt <- opt[[info$observed]]
  thr_val <- info$target
  # Use one ordering for coordinates, hover text and heights.
  cells <- cbind(match(surf$n_item, i_vals), match(surf$n_subj, s_vals))
  Z_mat <- matrix(NA_real_, nrow = length(i_vals), ncol = length(s_vals))
  Z_mat[cells] <- surf[[info$prediction]]
  hover_txt <- matrix("", nrow = length(i_vals), ncol = length(s_vals))
  fmt <- function(z, digits = 1L) {
    if (info$rate) sprintf("%.*f%%", digits, 100 * z) else sprintf("%.2f", z)
  }
  # The mesh always represents predictions, even at simulated pairs.
  key <- paste(surf$n_subj, surf$n_item)
  v <- x$verified
  vi <- match(key, paste(v$n_subj, v$n_item))
  source <- ifelse(key %in% paste(x$evaluated$n_subj, x$evaluated$n_item),
                   "Screened", "Prediction only")
  source[!is.na(vi)] <- "Simulated in verification"
  if (is.null(x$robust) && !is.null(v[[info$observed]])) {
    observed <- v[[info$observed]][vi]
    ok <- is.finite(observed)
    source[ok] <- paste("Verification estimate", fmt(observed[ok], 2L))
  }
  extra <- if (length(metric) > 1L) {
    z_title <- paste(info$label, "(check width separately)")
    sprintf("<br>Predicted width attainment %.1f%%", 100 * surf$pred_aipe_prob)
  } else ""
  hover_txt[cells] <- sprintf(
    "Participants %d<br>Items %d<br>Scheduled trials %s<br>Predicted %s %s%s<br>%s",
    surf$n_subj, surf$n_item, format(surf$n_trials_scheduled, big.mark = ",", trim = TRUE),
    info$label, fmt(Z_mat[cells]), extra, source)

  # Only draw regularly spaced grid lines at real axis values, thinning dense grids.
  mesh <- function(axis) {
    if (length(axis) < 2L || !is_regular_grid_axis(axis)) return(list(show = FALSE))
    list(show = TRUE, start = min(axis), end = max(axis),
         size = (axis[2L] - axis[1L]) * ceiling((length(axis) - 1L) / 24),
         color = "#273242", width = 1, highlight = FALSE)
  }
  contours <- list(x = mesh(s_vals), y = mesh(i_vals))
  fmt_axis <- if (info$rate) ".0%"
  bar <- list(thickness = 13, len = .68, y = .5, yanchor = "middle",
              tickformat = fmt_axis, outlinewidth = 0)
  fig <- plotly::plot_ly() |>
    plotly::add_surface(
      x = s_vals, y = i_vals, z = Z_mat,
      text = hover_txt, hoverinfo = "text", connectgaps = FALSE, opacity = .98,
      contours = contours, colorbar = bar,
      colorscale = "Viridis", reversescale = !info$rate,
      cmin = if (info$rate) 0, cmax = if (info$rate) 1,
      lighting = list(ambient = .92, diffuse = .3, specular = .04),
      name = z_title
    )
  if (isTRUE(is.finite(thr_val)) && all(dim(Z_mat) > 1L) &&
      any(Z_mat < thr_val, na.rm = TRUE) && any(Z_mat > thr_val, na.rm = TRUE)) {
    # contourLines takes x in rows. Plotly takes x in columns.
    paths <- grDevices::contourLines(s_vals, i_vals, t(Z_mat), levels = thr_val)
    for (k in seq_along(paths)) {
      path <- paths[[k]]
      fig <- plotly::add_trace(fig, type = "scatter3d", mode = "lines",
        x = path$x, y = path$y, z = rep(thr_val, length(path$x)),
        line = list(color = "black", width = 5), hoverinfo = "skip",
        legendgroup = "level", showlegend = k == 1L,
        name = sprintf("%s %g%%", info$label, 100 * thr_val))
    }
  }
  if (isTRUE(x$feasible) && length(z_opt) == 1L && is.finite(z_opt)) {
    fig <- fig |>
      plotly::add_markers(
        x = opt$n_subj, y = opt$n_item, z = z_opt,
        marker = list(size = 5, color = plot_colours$point, symbol = "diamond",
                      line = list(color = "white", width = 2)),
        text = sprintf("Selected in search<br>Participants %d<br>Items %d<br>%s %s",
                       opt$n_subj, opt$n_item, info$label, fmt(z_opt, 2L)),
        hoverinfo = "text", showlegend = TRUE,
        name = sprintf("Selected (%d, %d)", opt$n_subj, opt$n_item)
      )
  }
  ticks <- function(a) a[round(seq(1, length(a), length.out = min(6L, length(a))))]
  axis <- list(showbackground = TRUE, backgroundcolor = "white",
    gridcolor = "#D8DCE1", zerolinecolor = "#B3B3B3", showline = TRUE, linecolor = "black",
    tickfont = list(size = 11))
  fig |>
    plotly::layout(
      title = sprintf("Interactive 3D GLMM Response Surface (%s)", x$spec$effect_input),
      paper_bgcolor = "white", plot_bgcolor = "white", font = list(color = "black"),
      margin = list(l = 4, r = 12, b = 10, t = 34),
      legend = list(orientation = "h", x = .5, xanchor = "center", y = 0, yanchor = "bottom"),
      scene = list(
        bgcolor = "white", aspectmode = "manual", aspectratio = list(x = 1.38, y = 1.12, z = .84),
        camera = list(eye = list(x = 1.32, y = -1.5, z = 1.02),
                      projection = list(type = "orthographic")),
        xaxis = c(list(title = "Participants", tickvals = ticks(s_vals)), axis),
        yaxis = c(list(title = "Items", tickvals = ticks(i_vals)), axis),
        zaxis = c(list(title = z_title, tickformat = fmt_axis), axis)
      )
    )
}

# A dark dashed contour drawn over a white halo stays visible on both the
# light and dark ends of the fill scale.
dashed_target_contour <- function(panel, level) {
  list(
    ggplot2::geom_contour(data = panel, ggplot2::aes(z = .data$prediction), breaks = level,
      color = "white", linewidth = 2.2, alpha = 0.85),
    ggplot2::geom_contour(data = panel, ggplot2::aes(z = .data$prediction), breaks = level,
      color = "#111827", linetype = "dashed", linewidth = 1.0)
  )
}

# Axis breaks for whole-number quantities such as sample sizes and counts.
integer_breaks <- function(limits) {
  b <- pretty(limits)
  b <- b[abs(b - round(b)) < 1e-8]
  if (length(b)) b else round(mean(limits))
}

plot_pareto_curve <- function(x) {
  pf <- x$pareto_frontier
  if (is.null(pf) || !nrow(pf)) {
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = "No confirmed Pareto designs") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                     panel.grid = ggplot2::element_blank()))
  }
  pf <- pf[order(pf$n_subj, -pf$n_item), , drop = FALSE]
  pf$label <- sprintf("(%d, %d)", pf$n_subj, pf$n_item)
  opt <- x$optimal

  p <- ggplot2::ggplot(pf, ggplot2::aes(x = .data$n_subj, y = .data$n_item))
  if (nrow(pf) >= 2L) p <- p + ggplot2::geom_line(color = plot_colours$interval, linewidth = 0.95)
  p +
    ggplot2::geom_point(
      size = 3.2,
      shape = 21,
      fill = plot_colours$accent,
      color = plot_colours$point
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$label),
      hjust = -0.2,
      vjust = -0.6,
      size = 3.1,
      color = "#1f2937"
    ) +
    ggplot2::scale_x_continuous(breaks = integer_breaks, expand = ggplot2::expansion(mult = c(0.08, 0.15))) +
    ggplot2::scale_y_continuous(breaks = integer_breaks, expand = ggplot2::expansion(mult = c(0.08, 0.15))) +
    ggplot2::geom_point(
      data = opt[isTRUE(x$feasible), , drop = FALSE],
      ggplot2::aes(x = .data$n_subj, y = .data$n_item),
      inherit.aes = FALSE,
      shape = 23,
      size = 4.6,
      fill = plot_colours$point,
      color = "white"
    ) +
    ggplot2::labs(
      title = "Non-dominated sample sizes",
      subtitle = sprintf(
        "Selected candidate (%s): N_subj = %d, N_item = %d (%s scheduled trials, MC Status = %s)",
        x$prefer, opt$n_subj, opt$n_item,
        format(opt$n_trials_scheduled, big.mark = ","), toupper(opt$decision_status)
      ),
      x = "Participants",
      y = "Items"
    ) +
    ggplot2::theme_bw(base_size = 11)
}

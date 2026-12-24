valid_target_fit <- function(est, se, converged, status, prob_est, prob_se, scale) {
  valid <- converged & status == "converged" & is.finite(est) & is.finite(se) & se > 0
  if (scale %in% c("pp", "prob")) {
    if (is.null(prob_est) || is.null(prob_se)) return(rep(FALSE, length(valid)))
    valid <- valid & is.finite(prob_est) & is.finite(prob_se) & prob_se > 0
  }
  valid
}

summarize_mc_metrics <- function(
  est,
  se,
  prob_est = NULL,
  prob_se = NULL,
  singular,
  converged,
  status = NULL,
  error_reasons = NULL,
  nobs = NULL,
  spec,
  n_subj,
  n_item,
  nsim,
  engine_use,
  true_override = NULL,
  valid_gate_override = NULL
) {
  des <- spec$dgp$design
  if (!is.null(spec$dgp$trial_process) && is.null(true_override)) {
    s <- generate_design_schedule(des, n_subj, n_item)
    if (s$identifiable) spec <- schedule_target(spec, s) else true_override <- list(target = NA_real_)
  }
  z_crit <- stats::qnorm(1 - spec$alpha / 2)
  truth <- simulation_truth(spec, true_override)
  true_b <- truth$logit
  true_p <- truth$prob
  true_pp_out <- truth$pp

  if (is.null(status)) {
    status <- ifelse(converged, "converged", "non_converged")
  }
  if (is.null(error_reasons)) {
    error_reasons <- rep("", length(est))
  }

  valid_logit <- valid_target_fit(est, se, converged, status, prob_est, prob_se, "logit")
  logit_detection <- sum(abs(est[valid_logit] / se[valid_logit]) > z_crit) / nsim
  valid <- valid_target_fit(est, se, converged, status, prob_est, prob_se, spec$scale)

  n_valid <- sum(valid)
  valid_rate <- n_valid / nsim
  failure_rate <- 1.0 - valid_rate
  max_iter_rate <- mean(status == "max_iter_finite")
  error_rate <- mean(status == "engine_error")
  singular_rate <- if (all(is.na(singular))) NA_real_ else mean(singular, na.rm = TRUE)

  n_sched <- compute_scheduled_trials(des, n_subj, n_item)
  n_subj_expected <- n_subj * (1 - dropout_rate(des)) * (1 - des$attrition^(n_sched / n_subj))
  n_exp <- compute_expected_trials(des, n_subj, n_item)
  n_obs_mean <- if (!is.null(nobs) && length(nobs) > 0L) mean(nobs) else as.numeric(n_exp)

  failures <- fit_failures(valid, error_reasons, status, nsim)
  top_reason <- failures$top
  err_tab <- failures$counts

  if (n_valid == 0L) {
    is_eff <- identical(spec$failure_policy, "effective")
    mc0 <- if (is_eff) {
      wilson_mc_ci(0L, nsim, conf_level = spec$mc_conf_level)
    } else {
      c(lo = NA_real_, hi = NA_real_)
    }
    has_w <- !is.null(spec$ci_width)
    out0 <- data.frame(
      n_subj = as.integer(n_subj),
      n_item = as.integer(n_item),
      n_trials_scheduled = n_sched,
      n_trials_expected = n_exp,
      n_subj_expected = n_subj_expected,
      n_trials = n_exp,
      n_trials_obs_mean = n_obs_mean,
      nsim = as.integer(nsim),
      n_valid = 0L,
      valid_rate = 0.0,
      engine = engine_use,
      scale = spec$scale,
      power = if (is_eff) 0.0 else NA_real_,
      effective_power = 0.0,
      effective_logit_power = logit_detection,
      conditional_power = NA_real_,
      power_mcse = if (is_eff) 0.0 else NA_real_,
      power_mc_lo = unname(mc0["lo"]),
      power_mc_hi = unname(mc0["hi"]),
      ci_width_mean = NA_real_,
      ci_width_q80 = NA_real_,
      ci_width_q_assurance = NA_real_,
      logit_ci_width_mean = NA_real_,
      prob_diff_true_pp = true_pp_out,
      prob_diff_est_pp = NA_real_,
      prob_ci_width_mean_pp = NA_real_,
      prob_coverage = NA_real_,
      aipe_prob = if (has_w && is_eff) 0.0 else NA_real_,
      effective_aipe_prob = if (has_w) 0.0 else NA_real_,
      conditional_aipe_prob = NA_real_,
      aipe_mc_lo = if (has_w) unname(mc0["lo"]) else NA_real_,
      aipe_mc_hi = if (has_w) unname(mc0["hi"]) else NA_real_,
      k_joint = if (has_w) 0L else NA_integer_,
      joint_prob = if (has_w && is_eff) 0.0 else NA_real_,
      joint_mc_lo = if (has_w) unname(mc0["lo"]) else NA_real_,
      joint_mc_hi = if (has_w) unname(mc0["hi"]) else NA_real_,
      rope_excl_prob = if (is_eff) 0.0 else NA_real_,
      effective_rope_prob = 0.0,
      conditional_rope_prob = NA_real_,
      rope_mc_lo = unname(mc0["lo"]),
      rope_mc_hi = unname(mc0["hi"]),
      criterion_met = FALSE,
      decision_status = compute_decision_status(
        spec,
        if (is.null(valid_gate_override)) is_eff else isTRUE(valid_gate_override),
        mc0, mc0, mc0, mc0
      ),
      curtailed = FALSE,
      singular_rate = singular_rate,
      nonconv_rate = failure_rate,
      max_iter_rate = max_iter_rate,
      error_rate = error_rate,
      top_error_reason = top_reason,
      coverage = NA_real_,
      power_nonsingular = NA_real_,
      coverage_nonsingular = NA_real_,
      bias = NA_real_,
      rmse = NA_real_,
      type_m_error = NA_real_,
      type_s_error = NA_real_,
      mc_conf_level_used = spec$mc_conf_level,
      stringsAsFactors = FALSE
    )
    attr(out0, "error_summary") <- err_tab
    return(mask_undefined_detection(out0, spec, true_override))
  }

  e_v <- est[valid]
  s_v <- se[valid]
  logit_lo <- e_v - z_crit * s_v
  logit_hi <- e_v + z_crit * s_v
  logit_width_v <- 2 * z_crit * s_v

  has_prob <- !is.null(prob_est) && !is.null(prob_se) && all(is.finite(prob_est[valid])) &&
    all(is.finite(prob_se[valid]))
  if (has_prob) {
    pe_v <- prob_est[valid]
    ps_v <- prob_se[valid]
    prob_lo <- pe_v - z_crit * ps_v
    prob_hi <- pe_v + z_crit * ps_v
    prob_width_v <- 2 * z_crit * ps_v
    prob_diff_est_pp <- mean(pe_v) * 100.0
    prob_ci_width_mean_pp <- mean(prob_width_v) * 100.0
    prob_cov <- if (is.finite(true_p)) mean((prob_lo <= true_p) & (true_p <= prob_hi)) else NA_real_
  } else {
    pe_v <- rep(NA_real_, n_valid)
    prob_lo <- rep(NA_real_, n_valid)
    prob_hi <- rep(NA_real_, n_valid)
    prob_width_v <- rep(NA_real_, n_valid)
    prob_diff_est_pp <- NA_real_
    prob_ci_width_mean_pp <- NA_real_
    prob_cov <- NA_real_
  }

  # Scale-matched interval bounds & widths for AIPE and ROPE evaluation
  if (spec$scale == "logit") {
    target_lo <- logit_lo
    target_hi <- logit_hi
    target_width_v <- logit_width_v
    true_target <- true_b
    est_target_v <- e_v
  } else if (spec$scale == "prob") {
    target_lo <- prob_lo
    target_hi <- prob_hi
    target_width_v <- prob_width_v
    true_target <- true_p
    est_target_v <- pe_v
  } else {
    target_lo <- prob_lo * 100.0
    target_hi <- prob_hi * 100.0
    target_width_v <- prob_width_v * 100.0
    true_target <- true_p * 100.0
    est_target_v <- pe_v * 100.0
  }

  sig_v <- target_lo > 0 | target_hi < 0
  k_sig <- sum(sig_v)
  effective_power <- k_sig / nsim
  conditional_power <- k_sig / n_valid

  if (!is.null(spec$ci_width)) {
    k_aipe <- sum(target_width_v <= spec$ci_width)
    effective_aipe <- k_aipe / nsim
    conditional_aipe <- k_aipe / n_valid
  } else {
    k_aipe <- NA_integer_
    effective_aipe <- NA_real_
    conditional_aipe <- NA_real_
  }

  rope_excl_v <- (target_lo > spec$rope[2L]) | (target_hi < spec$rope[1L])
  k_rope <- sum(rope_excl_v)
  effective_rope <- k_rope / nsim
  conditional_rope <- k_rope / n_valid

  if (spec$failure_policy == "effective") {
    denom_mc <- nsim
    power_use <- effective_power
    aipe_use <- effective_aipe
    rope_use <- effective_rope
    valid_gate_ok <- TRUE
  } else {
    denom_mc <- n_valid
    power_use <- conditional_power
    aipe_use <- conditional_aipe
    rope_use <- conditional_rope
    valid_gate_ok <- if (is.null(valid_gate_override)) (valid_rate >= spec$min_valid_rate) else isTRUE(valid_gate_override)
  }

  power_mcse <- sqrt(power_use * (1.0 - power_use) / denom_mc)
  mc_pow <- wilson_mc_ci(k_sig, denom_mc, conf_level = spec$mc_conf_level)
  mc_aipe <- if (!is.null(spec$ci_width)) {
    wilson_mc_ci(k_aipe, denom_mc, conf_level = spec$mc_conf_level)
  } else {
    c(lo = NA_real_, hi = NA_real_)
  }
  k_joint <- if (is.null(spec$ci_width)) NA_integer_ else sum(sig_v & target_width_v <= spec$ci_width)
  joint_prob <- k_joint / denom_mc
  mc_joint <- wilson_mc_ci(k_joint, denom_mc, conf_level = spec$mc_conf_level)
  mc_rope <- wilson_mc_ci(k_rope, denom_mc, conf_level = spec$mc_conf_level)

  ci_width_mean <- mean(target_width_v)
  ci_width_q80 <- unname(stats::quantile(target_width_v, probs = 0.80))
  ci_width_q_assurance <- unname(stats::quantile(target_width_v, probs = spec$ci_assurance))
  logit_ci_width_mean <- mean(logit_width_v)

  if (is.finite(true_target)) {
    coverage <- mean((target_lo <= true_target) & (true_target <= target_hi))
    bias <- mean(est_target_v - true_target)
    rmse <- sqrt(mean((est_target_v - true_target)^2))
  } else {
    coverage <- NA_real_
    bias <- NA_real_
    rmse <- NA_real_
  }

  if (all(is.na(singular))) {
    power_nonsing <- NA_real_
    cov_ns <- NA_real_
  } else {
    not_sing <- is.na(singular) | (!singular)
    nonsing_valid <- valid & not_sing
    if (any(nonsing_valid)) {
      ns <- not_sing[valid]
      power_nonsing <- mean(sig_v[ns])
      cov_ns <- if (is.finite(true_target)) mean(target_lo[ns] <= true_target & true_target <= target_hi[ns]) else NA_real_
    } else {
      power_nonsing <- NA_real_
      cov_ns <- NA_real_
    }
  }

  nonzero_truth <- if (!is.null(true_override)) {
    is.finite(true_target) && (true_target != 0)
  } else {
    is.finite(true_target) && !zero_target(spec, true_target)
  }
  if (any(sig_v) && nonzero_truth) {
    e_sig <- est_target_v[sig_v]
    type_m <- mean(abs(e_sig) / abs(true_target))
    type_s <- mean(sign(e_sig) != sign(true_target))
  } else {
    type_m <- NA_real_
    type_s <- NA_real_
  }

  criterion_met <- valid_gate_ok && check_criterion_met(
    spec = spec,
    power = power_use,
    aipe_prob = aipe_use,
    rope_excl_prob = rope_use, joint_prob = joint_prob
  )

  decision_status <- compute_decision_status(
    spec = spec,
    valid_gate_ok = valid_gate_ok,
    mc_pow = mc_pow,
    mc_aipe = mc_aipe,
    mc_rope = mc_rope, mc_joint = mc_joint
  )

  out <- data.frame(
    n_subj = as.integer(n_subj),
    n_item = as.integer(n_item),
    n_trials_scheduled = n_sched,
    n_trials_expected = n_exp,
    n_subj_expected = n_subj_expected,
    n_trials = n_exp,
    n_trials_obs_mean = n_obs_mean,
    nsim = as.integer(nsim),
    n_valid = as.integer(n_valid),
    valid_rate = valid_rate,
    engine = engine_use,
    scale = spec$scale,
    power = power_use,
    effective_power = effective_power,
    effective_logit_power = logit_detection,
    conditional_power = conditional_power,
    power_mcse = power_mcse,
    power_mc_lo = unname(mc_pow["lo"]),
    power_mc_hi = unname(mc_pow["hi"]),
    ci_width_mean = ci_width_mean,
    ci_width_q80 = ci_width_q80,
    ci_width_q_assurance = ci_width_q_assurance,
    logit_ci_width_mean = logit_ci_width_mean,
    prob_diff_true_pp = true_pp_out,
    prob_diff_est_pp = prob_diff_est_pp,
    prob_ci_width_mean_pp = prob_ci_width_mean_pp,
    prob_coverage = prob_cov,
    aipe_prob = aipe_use,
    effective_aipe_prob = effective_aipe,
    conditional_aipe_prob = conditional_aipe,
    aipe_mc_lo = unname(mc_aipe["lo"]),
    aipe_mc_hi = unname(mc_aipe["hi"]),
    k_joint = k_joint, joint_prob = joint_prob,
    joint_mc_lo = unname(mc_joint["lo"]), joint_mc_hi = unname(mc_joint["hi"]),
    rope_excl_prob = rope_use,
    effective_rope_prob = effective_rope,
    conditional_rope_prob = conditional_rope,
    rope_mc_lo = unname(mc_rope["lo"]),
    rope_mc_hi = unname(mc_rope["hi"]),
    criterion_met = criterion_met,
    decision_status = decision_status,
    curtailed = FALSE,
    singular_rate = singular_rate,
    nonconv_rate = failure_rate,
    max_iter_rate = max_iter_rate,
    error_rate = error_rate,
    top_error_reason = top_reason,
    coverage = coverage,
    power_nonsingular = power_nonsing,
    coverage_nonsingular = cov_ns,
    bias = bias,
    rmse = rmse,
    type_m_error = type_m,
    type_s_error = type_s,
    mc_conf_level_used = spec$mc_conf_level,
    stringsAsFactors = FALSE
  )
  attr(out, "error_summary") <- err_tab
  mask_undefined_detection(out, spec, true_override)
}

check_criterion_met <- function(spec, power, aipe_prob, rope_excl_prob, joint_prob = NA_real_) {
  if (is.na(power) && spec$criterion %in% c("power", "both", "joint")) return(FALSE)
  switch(
    spec$criterion,
    power = (power >= spec$power_min),
    ci_width = (!is.na(aipe_prob) && aipe_prob >= spec$ci_assurance),
    both = (power >= spec$power_min) && (!is.na(aipe_prob) && aipe_prob >= spec$ci_assurance),
    joint = (!is.na(joint_prob) && joint_prob >= spec$power_min),
    rope = (!is.na(rope_excl_prob) && rope_excl_prob >= spec$power_min)
  )
}

compute_decision_status <- function(spec, valid_gate_ok, mc_pow, mc_aipe, mc_rope, mc_joint = NULL) {
  if (!isTRUE(valid_gate_ok)) return("fail")
  switch(
    spec$criterion,
    power = classify_mc_threshold(mc_pow["lo"], mc_pow["hi"], spec$power_min),
    ci_width = classify_mc_threshold(mc_aipe["lo"], mc_aipe["hi"], spec$ci_assurance),
    both = {
      d1 <- classify_mc_threshold(mc_pow["lo"], mc_pow["hi"], spec$power_min)
      d2 <- classify_mc_threshold(mc_aipe["lo"], mc_aipe["hi"], spec$ci_assurance)
      if (d1 == "fail" || d2 == "fail") {
        "fail"
      } else if (d1 == "pass" && d2 == "pass") {
        "pass"
      } else {
        "indeterminate"
      }
    },
    joint = classify_mc_threshold(mc_joint["lo"], mc_joint["hi"], spec$power_min),
    rope = classify_mc_threshold(mc_rope["lo"], mc_rope["hi"], spec$power_min)
  )
}

mask_undefined_detection <- function(out, spec, true_override = NULL) {
  if (spec$criterion %in% c("power", "both", "joint") &&
      !identical(detection_label(spec, override = true_override), "Power")) {
    out$criterion_met <- NA
    out$decision_status <- NA_character_
  }
  if ((!can_define_null_target(spec) && !isTRUE(spec$rope_explicit) && spec$criterion != "rope") ||
      !check_rope_range(spec$rope, spec$dgp, spec$contrast_weights, spec$scale, spec$criterion)) {
    out[c("rope_excl_prob", "effective_rope_prob", "conditional_rope_prob",
          "rope_mc_lo", "rope_mc_hi")] <- NA_real_
  }
  if (!can_define_null_target(spec)) {
    cols <- c("power", "effective_power", "effective_logit_power", "conditional_power",
      "power_mcse", "power_mc_lo", "power_mc_hi", "power_nonsingular",
      "joint_prob", "joint_mc_lo", "joint_mc_hi", "type_m_error", "type_s_error")
    out[cols] <- NA_real_
    out$k_joint <- NA_integer_
  }
  out
}

fit_failures <- function(valid, error_reasons, status, nsim) {
  # Summarize backend error / non-convergence reasons
  non_empty_err <- error_reasons[!valid & nzchar(error_reasons)]
  if (length(non_empty_err) > 0L) {
    err_tab <- sort(table(non_empty_err), decreasing = TRUE)
    top_reason <- sprintf("[%d/%d] %s", err_tab[1L], nsim, names(err_tab)[1L])
  } else if (any(!valid)) {
    st_tab <- sort(table(status[!valid]), decreasing = TRUE)
    top_reason <- sprintf("[%d/%d] %s", st_tab[1L], nsim, names(st_tab)[1L])
    err_tab <- st_tab
  } else {
    top_reason <- ""
    err_tab <- table(character(0))
  }
  list(top = top_reason, counts = err_tab)
}

simulation_truth <- function(spec, true_override) {
  if (is.null(true_override))
    return(list(logit = spec$true_beta, prob = spec$true_prob_diff, pp = spec$true_prob_diff_pp))
  target <- true_override$target
  missing <- list(logit = NA_real_, prob = NA_real_, pp = NA_real_)
  if (!is.finite(target)) return(missing)
  switch(spec$scale,
    logit = list(logit = target, prob = NA_real_, pp = NA_real_),
    prob = list(logit = NA_real_, prob = target, pp = target * 100),
    pp = list(logit = NA_real_, prob = target / 100, pp = target))
}

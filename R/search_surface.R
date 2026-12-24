build_surrogate_surface <- function(grid_df, eval_df, spec, evaluated_mask = NULL, prefer = "balanced") {
  surf <- grid_df
  denom_col <- if (spec$failure_policy == "effective") "nsim" else "n_valid"

  gp_power <- fit_monotone_gp_prob(eval_df, grid_df, prob_col = "power", nsim_col = denom_col)
  gp_valid <- fit_monotone_gp_prob(eval_df, grid_df, prob_col = "valid_rate", nsim_col = "nsim")
  gp_width <- fit_monotone_gp_width(eval_df, grid_df, width_col = "ci_width_mean")
  gp_width_pp <- fit_monotone_gp_width(eval_df, grid_df, width_col = "prob_ci_width_mean_pp")

  if (!is.null(spec$ci_width)) {
    gp_aipe <- fit_monotone_gp_prob(eval_df, grid_df, prob_col = "aipe_prob", nsim_col = denom_col)
  } else {
    gp_aipe <- list(
      mean_prob = rep(NA_real_, nrow(grid_df)),
      mean_probit = rep(0, nrow(grid_df)),
      sd_probit = rep(0.5, nrow(grid_df))
    )
  }
  gp_rope <- fit_monotone_gp_prob(eval_df, grid_df, prob_col = "rope_excl_prob", nsim_col = denom_col)

  if (is.null(evaluated_mask)) {
    evaluated_mask <- paste(grid_df$n_subj, grid_df$n_item) %in%
      paste(eval_df$n_subj, eval_df$n_item)
  }

  gp_joint <- if (spec$criterion == "joint") {
    fit_monotone_gp_prob(eval_df, grid_df, prob_col = "joint_prob", nsim_col = denom_col)
  }
  acq_info <- compute_surrogate_acquisition(
    grid_df = grid_df,
    spec = spec,
    gp_power = gp_power,
    gp_aipe = gp_aipe,
    gp_rope = gp_rope, gp_joint = gp_joint,
    gp_valid = gp_valid,
    evaluated_mask = evaluated_mask,
    prefer = prefer
  )

  has_null <- can_define_null_target(spec)
  surf$pred_power <- if (has_null) gp_power$mean_prob else rep(NA_real_, nrow(grid_df))
  surf$pred_power_sd <- if (has_null) gp_power$sd_probit * stats::dnorm(gp_power$mean_probit) else rep(NA_real_, nrow(grid_df))
  surf$pred_valid_rate <- gp_valid$mean_prob
  surf$pred_ci_width <- gp_width$mean_width
  surf$pred_prob_ci_width_pp <- gp_width_pp$mean_width
  surf$pred_joint_prob <- if (!has_null || is.null(gp_joint)) NA_real_ else gp_joint$mean_prob
  surf$pred_aipe_prob <- gp_aipe$mean_prob
  surf$pred_rope_prob <- gp_rope$mean_prob
  surf$prob_feasible <- acq_info$prob_feasible
  surf$preference_score <- acq_info$preference_score
  surf$acquisition <- acq_info$acq
  surf$evaluated <- evaluated_mask

  obs_valid_rate <- rep(NA_real_, nrow(surf))
  obs_criterion_met <- rep(NA, nrow(surf))
  obs_attainment <- rep(NA_real_, nrow(surf))
  if (!is.null(eval_df) && nrow(eval_df) > 0L) {
    ord_ev <- order(eval_df$nsim, seq_len(nrow(eval_df)), decreasing = TRUE)
    ev_best <- eval_df[ord_ev, , drop = FALSE]
    ev_best <- ev_best[!duplicated(paste(ev_best$n_subj, ev_best$n_item)), , drop = FALSE]
    m_idx <- match(paste(surf$n_subj, surf$n_item), paste(ev_best$n_subj, ev_best$n_item))
    hit <- !is.na(m_idx)
    if (any(hit)) {
      if ("valid_rate" %in% names(ev_best)) {
        obs_valid_rate[hit] <- ev_best$valid_rate[m_idx[hit]]
      }
      if ("criterion_met" %in% names(ev_best)) {
        obs_criterion_met[hit] <- as.logical(ev_best$criterion_met[m_idx[hit]])
      }
      obs_attainment[hit] <- attainment_score(ev_best[m_idx[hit], , drop = FALSE], spec)
    }
  }
  surf$obs_valid_rate <- obs_valid_rate
  surf$obs_criterion_met <- obs_criterion_met
  surf$obs_attainment <- obs_attainment

  valid_pred_ok <- if (identical(spec$failure_policy, "conditional")) {
    thr_sm <- smooth_prob_threshold(
      spec$min_valid_rate,
      if (!is.null(gp_valid$n_ref)) gp_valid$n_ref else NA_real_
    ) - 1e-6
    ifelse(
      !is.na(obs_valid_rate),
      obs_valid_rate >= spec$min_valid_rate,
      !is.na(surf$pred_valid_rate) & (surf$pred_valid_rate >= thr_sm)
    )
  } else {
    rep(TRUE, nrow(surf))
  }
  surf$pred_criterion_met <- valid_pred_ok & vapply(seq_len(nrow(surf)), function(i) {
    check_criterion_met(
      spec = spec,
      power = surf$pred_power[i],
      aipe_prob = surf$pred_aipe_prob[i],
      rope_excl_prob = surf$pred_rope_prob[i], joint_prob = surf$pred_joint_prob[i]
    )
  }, logical(1L))

  surf
}

select_diverse_top_acq <- function(surf, k, evaluated_mask) {
  avail <- which(!evaluated_mask & is.finite(surf$acquisition))
  if (length(avail) <= k) return(avail)
  u1 <- normalize_unit(surf$n_subj)
  u2 <- normalize_unit(surf$n_item)

  chosen <- integer(0)
  scores <- surf$acquisition
  for (step in seq_len(k)) {
    best <- which.max(scores)
    if (!is.finite(scores[best])) break
    chosen <- c(chosen, best)
    scores[best] <- -Inf
    d2 <- (u1 - u1[best])^2 + (u2 - u2[best])^2
    scores <- scores * (1 - 0.65 * exp(-d2 / 0.02))
  }
  chosen
}

select_stage2_candidates <- function(surf, spec, prefer = "balanced", n_verify = 4L) {
  n_verify <- max(1L, min(n_verify, nrow(surf)))

  # Combine predicted feasible candidates with observed Stage-1 feasible candidates
  # so boundary smoothing never drops an already-observed passing candidate.
  obs_ok <- if ("obs_criterion_met" %in% names(surf)) {
    !is.na(surf$obs_criterion_met) & surf$obs_criterion_met
  } else {
    rep(FALSE, nrow(surf))
  }
  pf <- extract_pareto_frontier(surf, spec)
  if (nrow(pf) == 0L && any(obs_ok)) {
    pf <- extract_2d_pareto(surf[obs_ok, , drop = FALSE])
  } else if (nrow(pf) > 0L && any(obs_ok)) {
    pf <- extract_2d_pareto(surf[surf$pred_criterion_met | obs_ok, , drop = FALSE])
  }
  if (nrow(pf) > 0L) {
    pf_idx <- match(paste(pf$n_subj, pf$n_item), paste(surf$n_subj, surf$n_item))
    # 1. Best under requested `prefer`
    best_pref <- pf_idx[preference_order(surf[pf_idx, , drop = FALSE], prefer = prefer, tie1 = -surf$prob_feasible[pf_idx])]
    # 2. High-confidence neighbor (`prob_feasible >= 0.80`) along `prefer`
    hc <- which(surf$prob_feasible >= 0.80)
    ord_hc <- if (length(hc) > 0L) {
      hc[preference_order(surf[hc, , drop = FALSE], prefer = prefer, tie1 = -surf$prob_feasible[hc])]
    } else {
      integer(0)
    }
    # 3. Spread points along Pareto frontier (fewer_items end, balanced knee, fewer_subj end)
    spread_idx <- unique(pf_idx[round(seq(1, length(pf_idx), length.out = min(length(pf_idx), n_verify)))])

    pool <- unique(c(
      best_pref[1L],
      if (length(ord_hc) > 0L) ord_hc[1L] else integer(0),
      spread_idx,
      best_pref,
      ord_hc
    ))
    return(pool[seq_len(min(n_verify, length(pool)))])
  }

  plausible <- which(surf$prob_feasible >= 0.35)
  if (length(plausible) > 0L) {
    ord_pl <- plausible[preference_order(surf[plausible, , drop = FALSE], prefer = prefer, tie1 = -surf$prob_feasible[plausible])]
    return(ord_pl[seq_len(min(n_verify, length(ord_pl)))])
  }

  obs_promising <- integer(0)
  if ("obs_attainment" %in% names(surf)) {
    obs_v_ok <- if (identical(spec$failure_policy, "conditional") && "obs_valid_rate" %in% names(surf)) {
      !is.na(surf$obs_valid_rate) & (surf$obs_valid_rate >= spec$min_valid_rate)
    } else {
      !is.na(surf$obs_attainment)
    }
    cand_obs <- which(obs_v_ok & is.finite(surf$obs_attainment))
    if (length(cand_obs) > 0L) {
      pref_obs <- integer(length(cand_obs))
      pref_obs[preference_order(surf[cand_obs, , drop = FALSE], prefer = prefer)] <- seq_along(cand_obs)
      obs_promising <- cand_obs[order(-surf$obs_attainment[cand_obs], pref_obs)]
    }
  }

  p_fallback <- if (isTRUE(spec$criterion %in% c("power", "both"))) {
    ifelse(is.na(surf$pred_power), -Inf, surf$pred_power)
  } else rep(0, nrow(surf))
  pref_rk <- integer(nrow(surf))
  pref_rk[preference_order(surf, prefer = prefer)] <- seq_len(nrow(surf))
  ord <- order(-surf$prob_feasible, -p_fallback, surf$pred_ci_width, pref_rk)
  pool_fb <- unique(c(obs_promising, ord))
  pool_fb[seq_len(min(n_verify, length(pool_fb)))]
}

attainment_score <- function(df, spec) {
  p_val <- ifelse(is.na(df$power), 0.0, df$power)
  a_val <- ifelse(is.na(df$aipe_prob), 0.0, df$aipe_prob)
  r_val <- ifelse(is.na(df$rope_excl_prob), 0.0, df$rope_excl_prob)
  switch(
    spec$criterion,
    power = p_val,
    ci_width = a_val,
    joint = ifelse(is.na(df$joint_prob), 0.0, df$joint_prob),
    both = pmin(p_val / spec$power_min, a_val / spec$ci_assurance),
    rope = r_val
  )
}

#' Extract Exact 2D Non-Dominated Sample-Size Pareto Frontier `(N_subj, N_item)`
#'
#' Keeps feasible `(N_subj, N_item)` pairs where neither `N_subj` nor `N_item`
#' can be reduced without increasing the other while still meeting the target.
#'
#' @noRd
extract_2d_pareto <- function(feas_df) {
  if (is.null(feas_df) || nrow(feas_df) == 0L) {
    return(feas_df)
  }
  ord <- order(feas_df$n_item, feas_df$n_subj)
  d_ord <- feas_df[ord, , drop = FALSE]

  keep <- logical(nrow(d_ord))
  min_subj_so_far <- Inf
  for (i in seq_len(nrow(d_ord))) {
    if (d_ord$n_subj[i] < min_subj_so_far) {
      keep[i] <- TRUE
      min_subj_so_far <- d_ord$n_subj[i]
    }
  }
  out <- d_ord[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}

extract_pareto_frontier <- function(surf, spec) {
  feas <- surf[surf$pred_criterion_met, , drop = FALSE]
  if (nrow(feas) > 0L) {
    return(extract_2d_pareto(feas))
  }
  feas
}

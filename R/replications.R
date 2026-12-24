# Keep one column per quantity. Individual fitted models never accumulate.
collect_replications <- function(nsim, compare, simulate, progress = NULL, block_size = 1L) {
  est <- se <- pest <- pse <- rep(NA_real_, nsim)
  sing <- rep(NA, nsim)
  conv <- rep(FALSE, nsim)
  status <- rep("engine_error", nsim)
  err <- rep("", nsim)
  nobs <- integer(nsim)
  patterns <- empty_pattern_totals
  red_est <- red_se <- red_pest <- red_pse <- red_conv <- red_status <- NULL
  if (compare) {
    red_est <- red_se <- red_pest <- red_pse <- rep(NA_real_, nsim)
    red_conv <- rep(FALSE, nsim)
    red_status <- rep("engine_error", nsim)
  }

  for (k in seq_len(nsim)) {
    ro <- simulate(k)
    est[k] <- ro$primary$est
    se[k] <- ro$primary$se
    pest[k] <- ro$primary$prob_est
    pse[k] <- ro$primary$prob_se
    sing[k] <- ro$sing_init
    conv[k] <- isTRUE(ro$primary$converged)
    status[k] <- ro$primary$status
    err[k] <- ro$primary$error_reason
    nobs[k] <- ro$nobs
    patterns <- combine_pattern_totals(patterns, ro$patterns)
    if (compare && !is.null(ro$reduced)) {
      red_est[k] <- ro$reduced$est
      red_se[k] <- ro$reduced$se
      red_pest[k] <- ro$reduced$prob_est
      red_pse[k] <- ro$reduced$prob_se
      red_conv[k] <- isTRUE(ro$reduced$converged)
      red_status[k] <- ro$reduced$status
    }
    if (!is.null(progress) && (k == nsim || k %% block_size == 0L)) progress(k)
  }

  record <- list(
    nsim = nsim, est = est, se = se, prob_est = pest, prob_se = pse,
    sing = sing, conv = conv, status = status, err = err, nobs = nobs,
    red_est = red_est, red_se = red_se, red_prob_est = red_pest,
    red_prob_se = red_pse, red_conv = red_conv, red_status = red_status
  )
  list(record = record, patterns = patterns)
}

valid_replications <- function(r, scale) {
  valid_target_fit(r$est, r$se, r$conv, r$status, r$prob_est, r$prob_se, scale)
}

summarize_record <- function(r, spec, n_subj, n_item, engine, true_override = NULL,
                             valid_gate_override = NULL) {
  summarize_mc_metrics(
    est = r$est, se = r$se, prob_est = r$prob_est, prob_se = r$prob_se,
    singular = r$sing, converged = r$conv, status = r$status, error_reasons = r$err,
    nobs = r$nobs, spec = spec, n_subj = n_subj, n_item = n_item, nsim = r$nsim,
    engine_use = engine, true_override = true_override, valid_gate_override = valid_gate_override
  )
}

append_reduced_metrics <- function(out, r, spec, n_subj, n_item, engine, true_override = NULL) {
  if (!length(r$red_est)) return(out)
  reduced <- summarize_mc_metrics(
    est = r$red_est, se = r$red_se, prob_est = r$red_prob_est, prob_se = r$red_prob_se,
    singular = rep(FALSE, r$nsim), converged = r$red_conv, status = r$red_status,
    error_reasons = rep("", r$nsim), nobs = r$nobs, spec = spec, n_subj = n_subj,
    n_item = n_item, nsim = r$nsim, engine_use = engine, true_override = true_override
  )
  out$reduced_power <- reduced$power
  out$reduced_ci_width_mean <- reduced$ci_width_mean
  out$reduced_coverage <- reduced$coverage
  out
}

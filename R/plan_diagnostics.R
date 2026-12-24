# A coverage warning is a diagnostic only. It cannot certify a null error rate.
coverage_diagnostic <- function(cov, n_valid, alpha) {
  nominal <- 1 - alpha
  if (!length(cov) || !length(n_valid) || !is.finite(cov[1L]) ||
      !is.finite(n_valid[1L]) || n_valid[1L] < 1L) {
    return(list(cov = NA_real_, cov_lo = NA_real_, cov_hi = NA_real_,
                nominal = nominal, low = FALSE))
  }
  rate <- cov[1L]
  n <- as.integer(n_valid[1L])
  k <- max(0L, min(n, as.integer(round(rate * n))))
  ci <- wilson_mc_ci(k, n, conf_level = 0.95)
  hi <- unname(ci["hi"])
  list(cov = rate, cov_lo = unname(ci["lo"]), cov_hi = hi, nominal = nominal,
       low = n >= 20L && is.finite(hi) && hi < nominal - 0.02)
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

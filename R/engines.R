compact_idx0 <- function(ids) {
  mx <- max(ids)
  present <- logical(mx)
  present[ids] <- TRUE
  map <- cumsum(present)
  list(idx0 = map[ids] - 1L, n = map[mx])
}

#' Fit a Single Simulated Dataset with the Configured GLMM Engine
#'
#' Returns point estimates and standard errors on both the conditional logit
#' scale (`est`, `se`) and the response-probability difference scale
#' (`prob_est`, `prob_se`), along with strict convergence status and captured
#' backend error/warning messages.
#'
#' @noRd
fit_single_dataset <- function(
  df,
  spec,
  engine_use = spec$engine,
  re_structure = spec$analysis_re,
  fast_stage = FALSE,
  stan_control = NULL
) {
  des <- spec$dgp$design
  chance_fit <- if (spec$analysis_link == "match_dgp") spec$dgp$chance else 0.0

  cid <- df$cell_id
  id_chk <- assess_trial_identifiability(cid, des)
  if (!id_chk$ok) {
    return(make_failed_fit("insufficient_data", id_chk$reason))
  }
  X <- des$X_cells[cid, , drop = FALSE]
  if (re_structure == "intercept_only") {
    Z_s <- matrix(1.0, nrow = nrow(df), ncol = 1L, dimnames = list(NULL, "(Intercept)"))
    Z_i <- matrix(1.0, nrow = nrow(df), ncol = 1L, dimnames = list(NULL, "(Intercept)"))
    Z_t <- if (des$has_testlet) {
      matrix(1.0, nrow = nrow(df), ncol = 1L, dimnames = list(NULL, "(Intercept)"))
    } else {
      matrix(0.0, nrow = nrow(df), ncol = 0L)
    }
    corr_mode <- 0L
  } else {
    Z_s <- des$Z_subj_cells[cid, , drop = FALSE]
    Z_i <- des$Z_item_cells[cid, , drop = FALSE]
    Z_t <- if (des$has_testlet) {
      des$Z_testlet_cells[cid, , drop = FALSE]
    } else {
      matrix(0.0, nrow = nrow(df), ncol = 0L)
    }
    corr_mode <- if (re_structure == "maximal") 1L else 0L
  }

  eff_idx <- match(spec$effect_col, colnames(X))

  warm_cpp <- NULL
  fit_response <- function(y) {
    df$y <- y
    if (engine_use %in% c("cpp_laplace", "bayes_laplace")) {
      res <- fit_via_cpp(
        df = df, X = X, Z_s = Z_s, Z_i = Z_i, Z_t = Z_t,
        chance = chance_fit, corr_mode = corr_mode,
        regularized = (engine_use == "bayes_laplace"),
        spec = spec, fast_stage = fast_stage, eff_idx = eff_idx,
        warm = warm_cpp
      )
      if (is.null(warm_cpp) && isTRUE(res$converged)) warm_cpp <<- res
      res
    } else if (engine_use %in% c("lme4_fast", "lme4")) {
      fit_via_lme4(
        df = df, X = X, Z_s = Z_s, Z_i = Z_i, Z_t = Z_t,
        chance = chance_fit, corr_mode = corr_mode,
        nagq = if (engine_use == "lme4_fast") 0L else 1L,
        eff_idx = eff_idx
      )
    } else if (engine_use == "glmmTMB") {
      fit_via_glmmtmb(
        df = df, X = X, Z_s = Z_s, Z_i = Z_i, Z_t = Z_t,
        chance = chance_fit, corr_mode = corr_mode, eff_idx = eff_idx
      )
    } else if (engine_use == "stan_hmc") {
      fit_via_stan_hmc(
        df = df, X = X, Z_s = Z_s, Z_i = Z_i, Z_t = Z_t,
        chance = chance_fit, corr_mode = corr_mode,
        spec = spec, eff_idx = eff_idx, stan_control = stan_control
      )
    } else {
      cli::cli_abort("Unknown engine {.val {engine_use}}.")
    }
  }

  cpp_boot_ctx <- if (engine_use %in% c("cpp_laplace", "bayes_laplace")) {
    cs <- compact_idx0(df$subj_id)
    ci <- compact_idx0(df$item_id)
    ct <- if (ncol(Z_t) > 0L) compact_idx0(df$testlet_id) else list(idx0 = integer(0), n = 0L)
    list(
      X = X, s_idx0 = cs$idx0, Z_s = Z_s, n_s = cs$n,
      i_idx0 = ci$idx0, Z_i = Z_i, n_i = ci$n,
      t_idx0 = ct$idx0, Z_t = Z_t, n_t = ct$n,
      corr_mode = corr_mode, regularized = (engine_use == "bayes_laplace"),
      eff_idx = eff_idx
    )
  } else {
    NULL
  }

  summarize_probability_fit(
    df$y, fit_response, X, Z_s, Z_i, Z_t, df$subj_id, df$item_id, df$testlet_id,
    spec, re_structure, chance_fit, fast_stage, cpp_boot_ctx = cpp_boot_ctx,
    unpenalized_cells = if (engine_use %in% c("cpp_laplace", "lme4_fast", "lme4", "glmmTMB")) cid
  )
}

# Encode the objective once for point fits and all bootstrap refits.
native_corr_mode <- function(mode, regularized, spec) {
  # Keep the same ML solver when removing correlations from a maximal model.
  if (mode == 0L && !regularized && identical(spec$analysis_re, "maximal")) return(3L)
  if (mode == 1L && regularized && identical(spec$corr_density, "matrix")) 2L else mode
}

# Propagate joint uncertainty in beta and random-effect covariance matrices into
# a marginal contrast via either analytical joint delta or pre-allocated C++ / R bootstrap.
summarize_probability_fit <- function(
  y, fit_response, X, Z_s, Z_i, Z_t, subj, item, testlet, spec, re_structure, chance, fast_stage,
  cpp_boot_ctx = NULL, unpenalized_cells = NULL
) {
  refit <- function(response) {
    if (!is.null(unpenalized_cells)) {
      design <- spec$dgp$design
      cell <- cpp_constant_response_cell(response, unpenalized_cells, design$n_cells)
      if (cell > 0L) {
        return(make_failed_fit("separation", sprintf(
          "Separation in fixed-effect cell '%s': only one response category was observed. Its unpenalized cell logit has no finite estimate.",
          design$cells$cell_name[cell])))
      }
    }
    fit_response(response)
  }
  fit <- refit(y)
  # Retry only a numerical failure of a regularized point fit. Keep the
  # original responses, fixed effects, priors and random-effect structure.
  if (isTRUE(cpp_boot_ctx$regularized) && identical(spec$laplace_failure, "stan_hmc") &&
      fit$status %in% c("joint_score_not_converged", "non_pd_hessian",
        "inner_not_converged", "max_iter_finite", "fixed_effect_not_converged")) {
    dat <- data.frame(y = y, subj_id = subj, item_id = item)
    if (ncol(Z_t)) dat$testlet_id <- testlet
    retry_seed <- sample.int(.Machine$integer.max, 1L)
    retry <- fit_via_stan_hmc(dat, X, Z_s, Z_i, Z_t, chance,
      cpp_boot_ctx$corr_mode, spec, cpp_boot_ctx$eff_idx,
      stan_control = list(chains = 4L, iter_warmup = 600L, iter_sampling = 1000L,
        adapt_delta = .95, max_td = 12L, seed = retry_seed))
    retry$laplace_status <- fit$status
    retry$singular <- NA
    return(retry)
  }
  if (!is.null(fit$prob_est)) return(fit)
  n_s_obs <- length(unique(subj))
  n_i_obs <- length(unique(item))
  n_t_obs <- if (ncol(Z_t) > 0L && length(testlet) > 0L) length(unique(testlet)) else 0L

  delta <- function(f, include_joint = TRUE, weights_override = spec$contrast_weights) {
    v_ts <- if (include_joint) f$var_log_tau_subj else NULL
    v_ti <- if (include_joint) f$var_log_tau_item else NULL
    v_tt <- if (include_joint) f$var_log_tau_testlet else NULL
    J_bt <- if (include_joint) f$J_beta_theta else NULL
    if (include_joint && is.null(v_ts) && !is.null(f$Sigma_subj)) {
      v_ts <- rep(1.0 / max(1.0, 0.8 * n_s_obs), nrow(f$Sigma_subj))
      v_ti <- rep(1.0 / max(1.0, 0.8 * n_i_obs), nrow(f$Sigma_item))
      if (!is.null(f$Sigma_testlet) && n_t_obs > 0L) {
        v_tt <- rep(1.0 / max(1.0, 0.8 * n_t_obs), nrow(f$Sigma_testlet))
      }
    }
    estimate_prob_effect_delta(
      f$beta_full, f$vcov_full, f$Sigma_subj, f$Sigma_item, f$Sigma_testlet,
      spec$dgp$design, chance, weights_override, spec$prob_estimand,
      re_structure, spec$dgp$n_quad,
      var_log_tau_subj = v_ts, var_log_tau_item = v_ti,
      var_log_tau_testlet = v_tt, J_beta_theta = J_bt,
      joint_vcov = if (include_joint) f$joint_vcov
    )
  }

  fit$prob_est <- fit$prob_se <- NA_real_
  # A cell-only marginal contrast cannot represent a response-history path.
  if (isTRUE(cpp_boot_ctx$history) || !isTRUE(fit$converged)) return(fit)
  tryCatch({
    point <- delta(fit, include_joint = TRUE)
    fit$prob_est <- point$est
    fit$prob_se <- point$se
    se_method <- if (is.null(spec$prob_se_method)) "bootstrap" else spec$prob_se_method

    if (spec$prob_estimand == "marginal" && spec$scale != "logit" &&
        !fast_stage && identical(se_method, "bootstrap")) {
      B <- if (is.null(spec$prob_boot)) 99L else as.integer(spec$prob_boot)
      w_scale <- max(abs(spec$contrast_weights))
      w_unit <- unname(spec$contrast_weights) / w_scale
      if (!is.null(cpp_boot_ctx)) {
        des <- spec$dgp$design
        Zs_c <- if (re_structure == "intercept_only") matrix(1.0, des$n_cells, 1L) else des$Z_subj_cells
        Zi_c <- if (re_structure == "intercept_only") matrix(1.0, des$n_cells, 1L) else des$Z_item_cells
        Zt_c <- if (des$has_testlet) {
          if (re_structure == "intercept_only") matrix(1.0, des$n_cells, 1L) else des$Z_testlet_cells
        } else {
          matrix(0.0, des$n_cells, 0L)
        }
        q1 <- marginal_quadrature(spec$dgp$n_quad)
        max_em <- if (chance > 0) 400L else 160L
        max_inner <- if (chance > 0) 44L else 22L
        ws_b <- cpp_boot_ctx$ws_ptr
        boot <- if (!is.null(ws_b) && cpp_glmm_workspace_valid(ws_b)) {
          cpp_prob_bootstrap_batch_ws(
            ws_ptr = ws_b,
            n_boot = B,
            cell_id = as.integer(unpenalized_cells),
            beta_hat = fit$beta_full,
            Sigma_subj_hat = fit$Sigma_subj,
            Sigma_item_hat = fit$Sigma_item,
            Sigma_testlet_hat = fit$Sigma_testlet,
            X_cells = des$X_cells,
            Zs_cells = Zs_c,
            Zi_cells = Zi_c,
            Zt_cells = Zt_c,
            contrast_weights = w_unit,
            gh_nodes = q1$nodes,
            gh_weights = q1$weights,
            chance = chance,
            corr_mode = native_corr_mode(cpp_boot_ctx$corr_mode, cpp_boot_ctx$regularized, spec),
            regularized = cpp_boot_ctx$regularized,
            lkj_eta = spec$lkj_eta,
            prior_beta_sd = spec$prior_beta_sd,
            prior_tau_sd = spec$prior_tau_sd,
            max_em_iter = max_em,
            max_pirls_iter = max_inner,
            tol = 1.5e-4,
            eff_idx_1based = cpp_boot_ctx$eff_idx,
            marginal = TRUE
          )
        } else {
          cpp_prob_bootstrap_batch(
            n_boot = B,
            cell_id = as.integer(unpenalized_cells),
            X = cpp_boot_ctx$X,
            subj_idx = cpp_boot_ctx$s_idx0,
            Z_subj = cpp_boot_ctx$Z_s,
            n_subj = cpp_boot_ctx$n_s,
            item_idx = cpp_boot_ctx$i_idx0,
            Z_item = cpp_boot_ctx$Z_i,
            n_item = cpp_boot_ctx$n_i,
            testlet_idx = cpp_boot_ctx$t_idx0,
            Z_testlet = cpp_boot_ctx$Z_t,
            n_testlet = cpp_boot_ctx$n_t,
            beta_hat = fit$beta_full,
            Sigma_subj_hat = fit$Sigma_subj,
            Sigma_item_hat = fit$Sigma_item,
            Sigma_testlet_hat = fit$Sigma_testlet,
            X_cells = des$X_cells,
            Zs_cells = Zs_c,
            Zi_cells = Zi_c,
            Zt_cells = Zt_c,
            contrast_weights = w_unit,
            gh_nodes = q1$nodes,
            gh_weights = q1$weights,
            chance = chance,
            corr_mode = native_corr_mode(cpp_boot_ctx$corr_mode, cpp_boot_ctx$regularized, spec),
            regularized = cpp_boot_ctx$regularized,
            lkj_eta = spec$lkj_eta,
            prior_beta_sd = spec$prior_beta_sd,
            prior_tau_sd = spec$prior_tau_sd,
            max_em_iter = max_em,
            max_pirls_iter = max_inner,
            tol = 1.5e-4,
            eff_idx_1based = cpp_boot_ctx$eff_idx,
            marginal = TRUE
          )
        }
      } else {
        group <- function(Z, id, Sigma) {
          index <- match(id, unique(id))
          list(design = Z %*% safe_chol_lower(Sigma), index = index, n = max(index))
        }
        groups <- list(group(Z_s, subj, fit$Sigma_subj), group(Z_i, item, fit$Sigma_item))
        if (ncol(Z_t)) groups[[3L]] <- group(Z_t, testlet, fit$Sigma_testlet)
        fixed <- drop(X %*% fit$beta_full)
        boot <- replicate(B, {
          eta <- fixed
          for (g in groups) {
            u <- matrix(stats::rnorm(g$n * ncol(g$design)), nrow = g$n)
            eta <- eta + rowSums(g$design * u[g$index, , drop = FALSE])
          }
          y_star <- stats::rbinom(length(y), 1L, mafc_plogis(eta, chance))
          tryCatch({
            f <- refit(y_star)
            if (isTRUE(f$converged)) delta(f, include_joint = FALSE, weights_override = w_unit)$est else NA_real_
          }, error = function(e) NA_real_)
        })
      }
      ok <- is.finite(boot)
      if (sum(ok) < max(2L, ceiling(0.9 * B))) {
        stop(sprintf("Marginal bootstrap: %d/%d valid refits", sum(ok), B))
      }
      se_unit <- stats::sd(boot[ok])
      if (!is.finite(se_unit) || se_unit <= 0) stop("Invalid marginal bootstrap SE")
      fit$prob_se <- w_scale * se_unit
    }
    fit
  }, error = function(e) {
    fit$prob_se <- NA_real_
    fit$error_reason <- conditionMessage(e)
    fit
  })
}

engine_supports_singularity <- function(engine) {
  !(engine %in% c("bayes_laplace", "stan_hmc"))
}

make_failed_fit <- function(status = "engine_error", reason = "", singular = FALSE) {
  list(
    est = NA_real_,
    se = NA_real_,
    prob_est = NA_real_,
    prob_se = NA_real_,
    beta_full = NULL,
    vcov_full = NULL,
    Sigma_subj = NULL,
    Sigma_item = NULL,
    Sigma_testlet = NULL,
    singular = if (is.na(singular)) NA else isTRUE(singular),
    converged = FALSE,
    status = status,
    error_reason = trimws(as.character(reason))
  )
}

fit_via_cpp <- function(
  df, X, Z_s, Z_i, Z_t, chance, corr_mode, regularized, spec, fast_stage, eff_idx,
  warm = NULL
) {
  cs <- compact_idx0(df$subj_id)
  ci <- compact_idx0(df$item_id)
  ct <- if (ncol(Z_t) > 0L) compact_idx0(df$testlet_id) else list(idx0 = integer(0), n = 0L)

  run_cpp_glmm_core(
    y = as.integer(df$y),
    X = X,
    s_idx0 = cs$idx0,
    Z_s = Z_s,
    n_s = cs$n,
    i_idx0 = ci$idx0,
    Z_i = Z_i,
    n_i = ci$n,
    t_idx0 = ct$idx0,
    Z_t = Z_t,
    n_t = ct$n,
    chance = chance,
    corr_mode = corr_mode,
    regularized = regularized,
    spec = spec,
    fast_stage = fast_stage,
    eff_idx = eff_idx,
    warm = warm
  )
}

run_cpp_glmm_core <- function(
  y, X, s_idx0, Z_s, n_s, i_idx0, Z_i, n_i, t_idx0, Z_t, n_t,
  chance, corr_mode, regularized, spec, fast_stage, eff_idx,
  warm = NULL, ws_ptr = NULL
) {
  corr_mode <- native_corr_mode(corr_mode, regularized, spec)
  # Screening changes the replication budget, never the convergence tests.
  max_em <- if (chance > 0) 400L else 160L
  max_inner <- if (chance > 0) 44L else 22L

  err_msg <- ""
  fit <- tryCatch(
    if (!is.null(ws_ptr) && cpp_glmm_workspace_valid(ws_ptr)) {
      cpp_fit_crossed_glmm_ws(
        ws_ptr = ws_ptr,
        y = y,
        chance = chance,
        corr_mode = corr_mode,
        regularized = regularized,
        lkj_eta = spec$lkj_eta,
        prior_beta_sd = spec$prior_beta_sd,
        prior_tau_sd = spec$prior_tau_sd,
        max_em_iter = max_em,
        max_pirls_iter = max_inner,
        tol = 1.5e-4,
        init_beta = if (!is.null(warm)) warm$beta_full else NULL,
        init_Sigma_subj = if (!is.null(warm)) warm$Sigma_subj else NULL,
        init_Sigma_item = if (!is.null(warm)) warm$Sigma_item else NULL,
        init_Sigma_testlet = if (!is.null(warm)) warm$Sigma_testlet else NULL
      )
    } else {
      cpp_fit_crossed_glmm(
        y = y,
        X = X,
        subj_idx = s_idx0,
        Z_subj = Z_s,
        n_subj = n_s,
        item_idx = i_idx0,
        Z_item = Z_i,
        n_item = n_i,
        testlet_idx = t_idx0,
        Z_testlet = Z_t,
        n_testlet = n_t,
        chance = chance,
        corr_mode = corr_mode,
        regularized = regularized,
        lkj_eta = spec$lkj_eta,
        prior_beta_sd = spec$prior_beta_sd,
        prior_tau_sd = spec$prior_tau_sd,
        max_em_iter = max_em,
        max_pirls_iter = max_inner,
        tol = 1.5e-4,
        init_beta = if (!is.null(warm)) warm$beta_full else NULL,
        init_Sigma_subj = if (!is.null(warm)) warm$Sigma_subj else NULL,
        init_Sigma_item = if (!is.null(warm)) warm$Sigma_item else NULL,
        init_Sigma_testlet = if (!is.null(warm)) warm$Sigma_testlet else NULL
      )
    },
    error = function(e) {
      err_msg <<- conditionMessage(e)
      NULL
    }
  )

  if (is.null(fit)) {
    status <- if (startsWith(err_msg, "non_pd_hessian")) "non_pd_hessian" else "engine_error"
    return(make_failed_fit(status, err_msg, singular = if (regularized) NA else FALSE))
  }

  st <- as.character(fit$status)
  conv <- isTRUE(fit$converged) && identical(st, "converged") &&
    is.finite(fit$beta[eff_idx]) && is.finite(fit$se[eff_idx]) && (fit$se[eff_idx] > 0)

  reason_txt <- if (conv) {
    ""
  } else if (identical(st, "joint_score_not_converged")) {
    "Joint fixed-effect and covariance scores did not converge."
  } else if (identical(st, "fixed_effect_not_converged")) {
    "Fixed-effect score failed the final convergence check."
  } else if (identical(st, "max_iter_finite")) {
    score <- fit$covariance_score_norm
    detail <- if (length(score) == 1L && is.finite(score) && score > 0) {
      sprintf(", scaled covariance score=%.2e", score)
    } else ""
    sprintf("max_em_iter (%d) reached before convergence (diff=%.2e%s)",
      max_em, fit$outer_diff, detail)
  } else {
    st
  }

  list(
    est = fit$beta[eff_idx],
    se = fit$se[eff_idx],
    beta_full = as.numeric(fit$beta),
    vcov_full = as.matrix(fit$vcov),
    Sigma_subj = as.matrix(fit$Sigma_subj),
    Sigma_item = as.matrix(fit$Sigma_item),
    Sigma_testlet = if (!is.null(fit$Sigma_testlet)) as.matrix(fit$Sigma_testlet) else NULL,
    var_log_tau_subj = as.numeric(fit$var_log_tau_subj),
    var_log_tau_item = as.numeric(fit$var_log_tau_item),
    var_log_tau_testlet = if (!is.null(fit$var_log_tau_testlet)) as.numeric(fit$var_log_tau_testlet) else NULL,
    J_beta_theta = as.matrix(fit$J_beta_theta),
    joint_vcov = fit$joint_vcov,
    # Separate a numerical rank boundary from a near-singularity warning.
    # Joint ML adds 1e-8 I. The relative tolerance is on factor singular values.
    boundary = if (!regularized && conv && (chance > 0 || corr_mode != 0L)) {
      any(vapply(list(fit$Sigma_subj, fit$Sigma_item, fit$Sigma_testlet), function(S) {
        if (is.null(S)) return(FALSE)
        ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
        min(ev) - 1e-8 <= 1e-8 * max(ev)
      }, logical(1)))
    } else NA,
    singular = if (regularized || is.na(fit$singular)) NA else isTRUE(fit$singular),
    converged = conv,
    status = st,
    error_reason = reason_txt
  )
}

#' Pre-Index Trial Matrices and Cluster Indices Once per (n_subj, n_item) Schedule
#' @noRd
prepare_cpp_schedule_cache <- function(spec, schedule) {
  dgp <- spec$dgp
  des <- dgp$design
  tr <- schedule$trials
  n_tr <- nrow(tr)
  ns <- schedule$n_subj
  ni <- schedule$n_item
  has_t <- isTRUE(des$has_testlet)
  nt <- if (has_t) schedule$n_testlet else 0L

  cid <- tr$cell_id
  sid <- tr$subj_id
  iid <- tr$item_id
  tid <- if (has_t) tr$testlet_id else integer(0)

  s_fac <- as.integer(factor(sid))
  i_fac <- as.integer(factor(iid))
  t_fac <- if (has_t) as.integer(factor(tid)) else integer(0)

  X_full <- des$X_cells[cid, , drop = FALSE]
  p_s <- ncol(des$Z_subj_cells)
  p_i <- ncol(des$Z_item_cells)

  id_reason <- if ("identifiability_reason" %in% names(schedule)) {
    schedule$identifiability_reason
  } else {
    assess_trial_identifiability(cid, des)$reason
  }

  list(
    n_tr = n_tr,
    ns = ns,
    ni = ni,
    has_t = has_t,
    nt = nt,
    p_s = p_s,
    p_i = p_i,
    p_t = if (has_t) ncol(des$Z_testlet_cells) else 0L,
    scalar_dgp = (p_s == 1L && p_i == 1L &&
                    all(des$Z_subj_cells == 1.0) && all(des$Z_item_cells == 1.0)),
    cell_id = cid,
    identifiability_reason = id_reason,
    sid = sid,
    iid = iid,
    tid = tid,
    mu_trial = dgp$mu_cells[cid],
    adjustments = trial_adjustments(dgp, tr),
    zs_dgp = des$Z_subj_cells[cid, , drop = FALSE],
    zi_dgp = des$Z_item_cells[cid, , drop = FALSE],
    zt_dgp = if (has_t) des$Z_testlet_cells[cid, , drop = FALSE] else NULL,
    t_Ls = t(dgp$L_subj),
    t_Li = t(dgp$L_item),
    t_Lt = if (has_t) t(dgp$L_testlet) else NULL,
    chance_dgp = dgp$chance,
    chance_fit = if (spec$analysis_link == "match_dgp") dgp$chance else 0.0,
    design = des,
    participant_testlet_sd = testlet_interaction_sd(dgp),
    X_full = X_full,
    Z_int = matrix(1.0, nrow = n_tr, ncol = 1L),
    Z_empty = matrix(0.0, nrow = n_tr, ncol = 0L),
    eff_idx = match(spec$effect_col, colnames(X_full)),
    s_idx0_full = s_fac - 1L,
    n_s_full = max(s_fac),
    i_idx0_full = i_fac - 1L,
    n_i_full = max(i_fac),
    t_idx0_full = if (has_t) (t_fac - 1L) else integer(0),
    n_t_full = if (has_t) max(t_fac) else 0L,
    ws_env = new.env(parent = emptyenv())
  )
}

get_cached_cpp_ws <- function(cache, re_structure) {
  env <- cache$ws_env
  if (is.null(env)) return(NULL)
  key <- if (re_structure == "intercept_only") "int" else "slope"
  ws <- env[[key]]
  if (!is.null(ws) && cpp_glmm_workspace_valid(ws)) return(ws)
  Z_s <- if (re_structure == "intercept_only") cache$Z_int else cache$zs_dgp
  Z_i <- if (re_structure == "intercept_only") cache$Z_int else cache$zi_dgp
  Z_t <- if (cache$has_t) {
    if (re_structure == "intercept_only") cache$Z_int else cache$zt_dgp
  } else {
    cache$Z_empty
  }
  ws <- cpp_create_glmm_workspace(
    X = cache$X_full,
    subj_idx = cache$s_idx0_full,
    Z_subj = Z_s,
    n_subj = cache$n_s_full,
    item_idx = cache$i_idx0_full,
    Z_item = Z_i,
    n_item = cache$n_i_full,
    testlet_idx = cache$t_idx0_full,
    Z_testlet = Z_t,
    n_testlet = cache$n_t_full
  )
  env[[key]] <- ws
  ws
}

#' Zero-Allocation Response Simulation Matching simulate_dgp_data() Bit-for-Bit
#' @noRd
simulate_fast_y_keep <- function(cache) {
  u_s <- matrix(stats::rnorm(cache$ns * cache$p_s), nrow = cache$ns, ncol = cache$p_s) %*% cache$t_Ls
  u_i <- matrix(stats::rnorm(cache$ni * cache$p_i), nrow = cache$ni, ncol = cache$p_i) %*% cache$t_Li

  eta <- if (isTRUE(cache$scalar_dgp)) {
    cache$mu_trial + u_s[cache$sid, 1L] + u_i[cache$iid, 1L]
  } else {
    cache$mu_trial +
      rowSums(cache$zs_dgp * u_s[cache$sid, , drop = FALSE]) +
      rowSums(cache$zi_dgp * u_i[cache$iid, , drop = FALSE])
  }

  if (cache$has_t) {
    u_t <- matrix(stats::rnorm(cache$nt * cache$p_t), nrow = cache$nt, ncol = cache$p_t) %*% cache$t_Lt
    eta <- eta + rowSums(cache$zt_dgp * u_t[cache$tid, , drop = FALSE]) +
      trial_testlet_effect(cache, cache$ns, cache$nt, cache$sid, cache$tid)
  }

  if (!is.null(cache$history)) return(simulate_repetition(eta, cache))
  prob <- trial_probabilities(eta, cache$chance_dgp, cache$adjustments)
  y <- stats::rbinom(length(prob), size = 1L, prob = prob)

  keep <- observed_trials(cache$design, cache$sid, cache$ns)
  if (!is.null(keep)) {
    list(y = y[keep], keep = keep, nobs = sum(keep))
  } else {
    list(y = y, keep = NULL, nobs = cache$n_tr)
  }
}

#' Fit a Cached Simulated Response Vector Directly via C++ Laplace
#' @noRd
fit_via_cpp_cached <- function(
  sim_dat, cache, spec, regularized, re_structure, fast_stage
) {
  if (re_structure == "intercept_only") {
    Z_s_full <- cache$Z_int
    Z_i_full <- cache$Z_int
    Z_t_full <- if (cache$has_t) cache$Z_int else cache$Z_empty
    corr_mode <- 0L
  } else {
    Z_s_full <- cache$zs_dgp
    Z_i_full <- cache$zi_dgp
    Z_t_full <- if (cache$has_t) cache$zt_dgp else cache$Z_empty
    corr_mode <- if (re_structure == "maximal") 1L else 0L
  }

  if (!is.null(sim_dat$history_terms)) {
    # Histories depend on this response vector. Never reuse a previous X.
    cache$X_full <- cbind(cache$X_full, sim_dat$history_terms)
    cache$ws_env <- NULL
  }
  ws_ptr <- NULL
  if (is.null(sim_dat$keep)) {
    if (!is.null(cache$identifiability_reason)) {
      return(make_failed_fit("insufficient_data", cache$identifiability_reason))
    }
    X <- cache$X_full
    Z_s <- Z_s_full
    Z_i <- Z_i_full
    Z_t <- Z_t_full
    s_idx0 <- cache$s_idx0_full
    n_s <- cache$n_s_full
    i_idx0 <- cache$i_idx0_full
    n_i <- cache$n_i_full
    t_idx0 <- cache$t_idx0_full
    n_t <- cache$n_t_full
    ws_ptr <- get_cached_cpp_ws(cache, re_structure)
  } else {
    kp <- sim_dat$keep
    id_chk <- assess_trial_identifiability(cache$cell_id[kp], cache$design)
    if (!id_chk$ok) {
      return(make_failed_fit("insufficient_data", id_chk$reason))
    }
    X <- cache$X_full[kp, , drop = FALSE]
    Z_s <- Z_s_full[kp, , drop = FALSE]
    Z_i <- Z_i_full[kp, , drop = FALSE]
    Z_t <- Z_t_full[kp, , drop = FALSE]
    cs <- compact_idx0(cache$sid[kp])
    s_idx0 <- cs$idx0
    n_s <- cs$n
    ci <- compact_idx0(cache$iid[kp])
    i_idx0 <- ci$idx0
    n_i <- ci$n
    if (ncol(Z_t) > 0L) {
      ct <- compact_idx0(cache$tid[kp])
      n_t <- ct$n
      t_idx0 <- ct$idx0
    } else {
      n_t <- 0L
      t_idx0 <- integer(0)
    }
  }

  if (!is.null(sim_dat$history_terms) && qr(X)$rank < ncol(X))
    return(make_failed_fit("history_rank_deficient", "History and fixed effects are aliased."))
  warm_cpp <- NULL
  fit_once <- function(y, start) {
    run_cpp_glmm_core(
      y = y,
      X = X,
      s_idx0 = s_idx0,
      Z_s = Z_s,
      n_s = n_s,
      i_idx0 = i_idx0,
      Z_i = Z_i,
      n_i = n_i,
      t_idx0 = t_idx0,
      Z_t = Z_t,
      n_t = n_t,
      chance = cache$chance_fit,
      corr_mode = corr_mode,
      regularized = regularized,
      spec = spec,
      fast_stage = fast_stage,
      eff_idx = cache$eff_idx,
      warm = start,
      ws_ptr = ws_ptr
    )
  }
  fit_response <- function(y) {
    res <- fit_once(y, warm_cpp)
    # Restart a stalled joint line search once from its last finite iterate.
    # Keep the likelihood, priors, score and curvature tests unchanged.
    if (!is.null(cache$history) && identical(res$status, "joint_score_not_converged") &&
        length(res$beta_full) && all(is.finite(res$beta_full))) {
      res <- fit_once(y, res)
      res$restarted <- TRUE
    }
    if (is.null(warm_cpp) && isTRUE(res$converged)) warm_cpp <<- res
    res
  }
  cpp_boot_ctx <- list(
    X = X, s_idx0 = s_idx0, Z_s = Z_s, n_s = n_s,
    i_idx0 = i_idx0, Z_i = Z_i, n_i = n_i,
    t_idx0 = t_idx0, Z_t = Z_t, n_t = n_t,
    corr_mode = corr_mode, regularized = regularized,
    eff_idx = cache$eff_idx, ws_ptr = ws_ptr, history = !is.null(sim_dat$history_terms)
  )
  cid <- if (!regularized) {
    if (is.null(sim_dat$keep)) cache$cell_id else cache$cell_id[sim_dat$keep]
  }
  summarize_probability_fit(
    sim_dat$y, fit_response, X, Z_s, Z_i, Z_t, s_idx0 + 1L, i_idx0 + 1L, t_idx0 + 1L,
    spec, re_structure, cache$chance_fit, fast_stage, cpp_boot_ctx = cpp_boot_ctx,
    unpenalized_cells = cid
  )
}

#' Execute One Monte Carlo Replication (Zero-Alloc C++ Path or External Backend)
#' @noRd
execute_single_replication <- function(
  spec,
  schedule,
  cpp_cache,
  engine_use,
  re_primary,
  fast_stage,
  do_compare,
  data_fn = NULL,
  check_trials = custom_trial_check(schedule$trials)
) {
  if (!is.null(cpp_cache) && is.null(data_fn)) {
    sim_dat <- simulate_fast_y_keep(cpp_cache)
    run <- function(engine, re) fit_via_cpp_cached(
      sim_dat, cpp_cache, spec, engine == "bayes_laplace", re, fast_stage)
    subj <- cpp_cache$sid
    item <- cpp_cache$iid
    if (!is.null(sim_dat$keep)) {
      subj <- subj[sim_dat$keep]
      item <- item[sim_dat$keep]
    }
    y <- sim_dat$y
  } else {
    df_b <- if (is.null(data_fn)) {
      simulate_dgp_data(spec$dgp, schedule = schedule)
    } else {
      validate_custom_data(data_fn(schedule, spec), schedule, check_trials)
    }
    run <- function(engine, re) fit_single_dataset(df_b, spec, engine, re, fast_stage)
    subj <- df_b$subj_id
    item <- df_b$item_id
    y <- df_b$y
  }
  result <- apply_fit_policy(run, engine_use, re_primary, spec$on_singular, do_compare)
  result$nobs <- length(y)
  result$patterns <- replication_patterns(y, subj, item, schedule$n_subj,
    schedule$n_item, result$primary, spec$scale)
  result
}

# A failed optimizer has no ML solution whose rank could justify changing
# the model. Preserve the original diagnosis even if a refit succeeds.
apply_fit_policy <- function(run, engine, re, policy, compare) {
  first <- primary <- run(engine, re)
  assess <- engine_supports_singularity(engine) && isTRUE(first$converged) &&
    !is.na(first$singular)
  initial <- if (assess) isTRUE(first$singular) else NA
  action <- "none"
  if (isTRUE(initial)) {
    if (policy == "reduce_corr" && re == "maximal") {
      primary <- run(engine, "uncorrelated")
      action <- "reduce_corr"
    } else if (policy == "switch_bayes") {
      primary <- run("bayes_laplace", re)
      action <- "switch_bayes"
    } else if (policy == "invalidate") {
      primary <- make_failed_fit("singular_fit", "Singular fit excluded by analysis policy.", TRUE)
      action <- "invalidate"
    }
  }
  reduced <- if (compare) {
    if (isTRUE(initial) || !isTRUE(first$converged)) run(engine, "uncorrelated") else first
  }
  if (!is.null(first$laplace_status)) action <- "stan_hmc"
  list(primary = primary, sing_init = initial, reduced = reduced, action = action,
       initial_status = if (action == "stan_hmc") first$laplace_status else first$status,
       boundary = first$boundary, final_sing = if (isTRUE(primary$converged) &&
         engine_supports_singularity(engine) && action != "switch_bayes") primary$singular else NA)
}

#' Compare Four Analyses of the Same Simulated Binary Responses
#'
#' Simulate from the supplied model, retaining its random slopes and
#' correlations. Each analysis uses the same simulated responses within a
#' replication. Compare three maximum likelihood fits (maximal, uncorrelated
#' slopes and intercepts only) with a regularized maximal Laplace fit.
#' The target is a conditional logit coefficient. Use [validate_design_point()]
#' to check a probability contrast or a different analysis policy.
#'
#' @inheritParams evaluate_design_point
#' @param dgp A `"glmmplanr_dgp"` object.
#' @param effect Focal fixed effect name (e.g., `"exposure:spacing"`).
#' @param include_null If `TRUE` (default), estimate Type I error in a
#'   separate set of simulations with the focal coefficient set to zero
#'   and the random-effect distribution unchanged.
#' @param alpha Significance level (default `0.05`).
#' @param seed Integer RNG seed (default `2026L`).
#' @return A `data.frame` of class `"glmmplanr_stress_test"`, one row per
#'   analysis. Under the planned effect, `power` counts detections among all
#'   attempts, `valid_rate` is the fraction with valid fits, and
#'   `conditional_power` and `coverage` use valid fits. At a zero planned
#'   effect both detection rates describe false positives. Singular fits
#'   are flagged without switching models. The `type1_error` column uses
#'   all attempts in the separate null simulation and is missing when
#'   `include_null = FALSE`. Failed fits count as non-detections in both
#'   all-attempt rates. Check null fit validity separately with
#'   [validate_design_point()] before interpreting a low false-positive rate.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' # Let the effect vary across learners and words.
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      subj_sd = .8, item_sd = .6, slope_sd_ratio = .35,
#'                      corr_structure = .20)
#' comparison <- stress_test_models(dgp, "learning", 24, 12, nsim = 3L)
#' comparison[c("model", "valid_rate", "power", "conditional_power", "type1_error")]
#' # Check valid_rate first. With no valid fits, conditional_power is undefined.
#' # Three simulations per condition illustrate the columns on a logit target.
#' @export
stress_test_models <- function(
  dgp,
  effect,
  n_subj,
  n_item,
  nsim = 200L,
  include_null = TRUE,
  alpha = 0.05,
  seed = 2026L
) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("stress_test_models", environment(), match.call()))
  }
  if (!inherits(dgp, "glmmplanr_dgp")) {
    cli::cli_abort("{.arg dgp} must be a {.cls glmmplanr_dgp} object.")
  }
  if (!rlang::is_bool(include_null)) cli::cli_abort("{.arg include_null} must be TRUE or FALSE.")
  nsim <- validate_positive_int(nsim, "nsim", 1L)
  seed <- validate_integer_seed(seed, "seed")
  candidates <- list(
    list(label = "Maximal ML", engine = "cpp_laplace", re = "maximal"),
    list(label = "Uncorrelated Slopes ML", engine = "cpp_laplace", re = "uncorrelated"),
    list(label = "Intercept-Only ML", engine = "cpp_laplace", re = "intercept_only"),
    list(label = "Regularized Laplace", engine = "bayes_laplace", re = "maximal")
  )

  base_st <- allocate_stage_point_streams(seed, stage_slot = 1L, grid_ids = 1L:2L, stride = 2L)
  streams_alt <- derive_rep_substreams(base_st[[1L]], nsim = nsim, offset = 0L)
  streams_null <- derive_rep_substreams(base_st[[2L]], nsim = nsim, offset = 0L)

  rows <- lapply(candidates, function(cand) {
    sp <- specify_target(
      dgp,
      effect = effect,
      criterion = "power",
      alpha = alpha,
      engine = cand$engine,
      analysis_re = cand$re,
      control = target_control(on_singular = "flag_only")
    )
    alt_res <- evaluate_design_point(
      sp, n_subj = n_subj, n_item = n_item, nsim = nsim,
      engine_use = sp$engine, fast_stage = FALSE, stream_seeds = streams_alt
    )
    out_row <- data.frame(
      model = cand$label,
      n_subj = alt_res$n_subj,
      n_item = alt_res$n_item,
      power = alt_res$power,
      conditional_power = alt_res$conditional_power,
      valid_rate = alt_res$valid_rate,
      type1_error = NA_real_,
      ci_width_mean = alt_res$ci_width_mean,
      prob_ci_width_mean_pp = alt_res$prob_ci_width_mean_pp,
      coverage = alt_res$coverage,
      singular_rate = alt_res$singular_rate,
      rmse = alt_res$rmse,
      type_m_error = alt_res$type_m_error,
      stringsAsFactors = FALSE
    )
    if (isTRUE(include_null)) {
      sp_null <- null_target_spec(sp)
      null_res <- evaluate_design_point(
        sp_null, n_subj = n_subj, n_item = n_item, nsim = nsim,
        engine_use = sp_null$engine, fast_stage = FALSE, stream_seeds = streams_null
      )
      out_row$type1_error <- null_res$power
    }
    attr(out_row, "detection_label") <- detection_label(sp)
    out_row
  })

  res_df <- do.call(rbind, rows)
  attr(res_df, "detection_label") <- attr(rows[[1L]], "detection_label")
  class(res_df) <- c("glmmplanr_stress_test", "data.frame")
  res_df
}

zero_target <- function(spec, truth = spec$true_effect_target) {
  if (isTRUE(spec$calibrated_null)) return(TRUE)
  if (length(truth) != 1L || !is.finite(truth)) return(FALSE)
  scale <- if (identical(spec$scale, "logit")) 1 else {
    max(abs(spec$contrast_weights)) * (if (identical(spec$scale, "pp")) 100 else 1)
  }
  abs(truth) <= 1e-10 * scale
}

detection_label <- function(spec, truth = spec$true_effect_target, override = NULL) {
  if (!can_define_null_target(spec)) return(NA_character_)
  if (!is.null(override)) truth <- override$target
  if (length(truth) != 1L || !is.finite(truth)) return("Detection")
  zero <- if (is.null(override)) zero_target(spec, truth) else truth == 0
  if (zero) "Type I error" else "Power"
}

check_search_target <- function(spec, context = "") {
  # A ranking-only result can contain decisions without a fitted model.
  if (!is.null(spec$dgp)) check_stored_target(spec, context)
  null <- probability_contrast_null_status(spec$dgp, spec$contrast_weights, spec$scale, spec$prob_estimand)
  if (spec$criterion == "rope") {
    # A non-default region is unambiguous even in plans saved before the flag existed.
    explicit <- isTRUE(spec$rope_explicit) ||
      (is.null(spec$rope_explicit) && !identical(as.numeric(spec$rope), default_rope(spec$scale)))
    if (!null$ok && !explicit) {
      cli::cli_abort("{context}Specify an explicit ROPE for a target without a zero-difference null.")
    }
  }
  if (!null$ok && spec$criterion %in% c("power", "both", "joint")) {
    cli::cli_abort(c("{null$reason}", "i" = "{context}Check the target scale and contrast weights."))
  }
  if (spec$criterion %in% c("power", "both", "joint") && zero_target(spec)) {
    cli::cli_abort(c(
      "{context}The planned effect is zero. Detection measures Type I error.",
      "i" = "Use {.fn validate_design_point} to check false positives or specify a nonzero effect for power planning."
    ))
  }
  invisible(null$ok)
}

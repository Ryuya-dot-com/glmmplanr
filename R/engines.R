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
      var_log_tau_testlet = v_tt, J_beta_theta = J_bt
    )
  }

  fit$prob_est <- fit$prob_se <- NA_real_
  if (!isTRUE(fit$converged)) return(fit)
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
        q1 <- gh_quad_1d(spec$dgp$n_quad)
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
            corr_mode = cpp_boot_ctx$corr_mode,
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
            corr_mode = cpp_boot_ctx$corr_mode,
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
  # The corrected diagonal-covariance path uses the same numerical accuracy
  # when screening and confirming: an 85-iteration cap can discard otherwise
  # valid designs. Screening still uses fewer simulations and skips bootstrap.
  coarse_fit <- fast_stage && !(chance == 0 && corr_mode == 0L)
  max_em <- if (coarse_fit) 85L else if (chance > 0) 400L else 160L
  max_inner <- if (coarse_fit) 15L else if (chance > 0) 44L else 22L
  tol_em <- if (coarse_fit) 6.0e-4 else 1.5e-4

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
        tol = tol_em,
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
        tol = tol_em,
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

  warm_cpp <- NULL
  fit_response <- function(y) {
    res <- run_cpp_glmm_core(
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
      warm = warm_cpp,
      ws_ptr = ws_ptr
    )
    if (is.null(warm_cpp) && isTRUE(res$converged)) warm_cpp <<- res
    res
  }
  cpp_boot_ctx <- list(
    X = X, s_idx0 = s_idx0, Z_s = Z_s, n_s = n_s,
    i_idx0 = i_idx0, Z_i = Z_i, n_i = n_i,
    t_idx0 = t_idx0, Z_t = Z_t, n_t = n_t,
    corr_mode = corr_mode, regularized = regularized,
    eff_idx = cache$eff_idx, ws_ptr = ws_ptr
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

# Cache the planned multiplicities across replications. A deliberate change
# to the sampling process is allowed, but flag its first occurrence per run.
custom_trial_check <- function(planned) {
  warned <- FALSE
  keys <- function(x) paste(x$subj_id, x$item_id, x$cell_id)
  planned_keys <- keys(planned)
  ids <- unique(planned_keys)
  counts <- tabulate(match(planned_keys, ids), length(ids))
  function(df) {
    if (warned || !nrow(df)) return(invisible(NULL))
    if (identical(df$subj_id, planned$subj_id) && identical(df$item_id, planned$item_id) &&
        identical(df$cell_id, planned$cell_id)) return(invisible(NULL))
    at <- match(keys(df), ids)
    extra <- sum(is.na(at)) + sum(pmax(tabulate(at, length(ids)) - counts, 0L))
    if (extra > 0L) {
      warned <<- TRUE
      cli::cli_warn(c(
        "{.arg data_fn} returned {extra} excess trial row{?s} for the scheduled subject, item and cell combinations.",
        "i" = "Check for duplicated responses or unplanned assignments. Repeated rows can narrow intervals and inflate detection rates.",
        "i" = "All rows are included. This warning shows the first affected replication."
      ))
    }
  }
}

validate_custom_data <- function(df_b, schedule, check_trials = custom_trial_check(schedule$trials)) {
  if (!is.data.frame(df_b)) {
    cli::cli_abort("{.arg data_fn} must return a {.cls data.frame}.")
  }
  if (!("y" %in% names(df_b))) {
    cli::cli_abort("{.arg data_fn} must return a {.cls data.frame} containing a binary {.field y} column.")
  }
  y_raw <- df_b$y
  if (is.factor(y_raw) || !is.null(dim(y_raw)) || !(is.numeric(y_raw) || is.logical(y_raw))) {
    cli::cli_abort(
      "{.field y} returned by {.arg data_fn} must be a numeric/integer 0/1 (or logical) vector, not {.cls {class(y_raw)[1L]}}."
    )
  }
  if (nrow(df_b) > 0L) {
    if (anyNA(y_raw) || (is.numeric(y_raw) && any(!is.finite(y_raw) | !(y_raw %in% c(0, 1))))) {
      cli::cli_abort("{.field y} returned by {.arg data_fn} must contain only 0 and 1 values.")
    }
    df_b$y <- as.integer(y_raw)
  } else {
    df_b$y <- integer(0)
  }
  recover_scheduled_id <- function(col_val, sched_col, sched_ids, n_units, col_nm, id_nm) {
    if (length(col_val) == 0L) return(integer(0))
    lbl <- as.character(col_val)
    if (anyNA(lbl) || any(!nzchar(lbl))) {
      cli::cli_abort(
        "{.field {col_nm}} returned by {.arg data_fn} cannot contain missing or empty labels."
      )
    }
    sched_lbl <- as.character(sched_col)
    m <- match(lbl, sched_lbl)
    out_id <- sched_ids[m]
    if (anyNA(out_id) && is.factor(sched_col) && length(levels(sched_col)) == n_units) {
      miss <- is.na(out_id)
      out_id[miss] <- match(lbl[miss], levels(sched_col))
    }
    if (anyNA(out_id)) {
      bad_u <- unique(lbl[is.na(out_id)])
      cli::cli_abort(c(
        "{.field {col_nm}} returned by {.arg data_fn} contains label(s) not present in {.code schedule$trials${col_nm}}: {.val {bad_u}}.",
        "i" = "Retain {.field {id_nm}} from {.code schedule$trials} or match scheduled {.field {col_nm}} labels."
      ))
    }
    as.integer(out_id)
  }

  if (!("subj_id" %in% names(df_b)) && ("subj" %in% names(df_b))) {
    df_b$subj_id <- recover_scheduled_id(
      df_b$subj, schedule$trials$subj, schedule$trials$subj_id, schedule$n_subj, "subj", "subj_id"
    )
  }
  if (!("item_id" %in% names(df_b)) && ("item" %in% names(df_b))) {
    df_b$item_id <- recover_scheduled_id(
      df_b$item, schedule$trials$item, schedule$trials$item_id, schedule$n_item, "item", "item_id"
    )
  }
  req_cols <- c("subj_id", "item_id", "cell_id")
  missing_cols <- setdiff(req_cols, names(df_b))
  if (length(missing_cols) > 0L) {
    cli::cli_abort(
      "{.arg data_fn} output is missing required column(s): {.val {missing_cols}}. Start from {.code schedule$trials} or {.code simulate(dgp, schedule = schedule)[[1]]}."
    )
  }
  check_id <- function(name, upper) {
    id <- df_b[[name]]
    if (!is.numeric(id) || any(!is.finite(id)) ||
        any(id != floor(id) | id < 1 | id > upper)) {
      cli::cli_abort("{.field {name}} returned by {.arg data_fn} must contain integer IDs in 1..{upper}.")
    }
    as.integer(id)
  }
  df_b$subj_id <- check_id("subj_id", schedule$n_subj)
  df_b$item_id <- check_id("item_id", schedule$n_item)
  n_cells <- if (is.null(schedule$n_cells)) max(schedule$trials$cell_id) else schedule$n_cells
  df_b$cell_id <- check_id("cell_id", n_cells)
  if (!("subj" %in% names(df_b)) && ("subj_id" %in% names(df_b))) {
    df_b$subj <- factor(sprintf("S%04d", as.integer(df_b$subj_id)))
  }
  if (!("item" %in% names(df_b)) && ("item_id" %in% names(df_b))) {
    df_b$item <- factor(sprintf("I%04d", as.integer(df_b$item_id)))
  }
  if (!is.null(schedule$cells) && is.data.frame(schedule$cells) && !is.null(schedule$factor_names)) {
    for (fn in intersect(schedule$factor_names, names(df_b))) {
      exp_lv <- as.character(schedule$cells[[fn]][df_b$cell_id])
      act_lv <- as.character(df_b[[fn]])
      if (anyNA(act_lv) || any(act_lv != exp_lv)) {
        cli::cli_abort(
          "{.field {fn}} returned by {.arg data_fn} disagrees with {.field cell_id} in {.code schedule$cells}."
        )
      }
    }
  }
  if (isTRUE(schedule$n_testlet > 0L)) {
    expected <- schedule$trials$testlet_id[match(df_b$item_id, schedule$trials$item_id)]
    if (anyNA(expected) && !is.null(schedule$testlet_size) && schedule$testlet_size >= 1L) {
      expected[is.na(expected)] <- ((df_b$item_id[is.na(expected)] - 1L) %/% as.integer(schedule$testlet_size)) + 1L
    }
    if (anyNA(expected)) cli::cli_abort("Custom items must have a passage assignment in {.code schedule$trials}.")
    if (!is.null(df_b$testlet)) {
      labels <- as.character(schedule$trials$testlet)
      supplied <- schedule$trials$testlet_id[match(as.character(df_b$testlet), labels)]
      if (anyNA(supplied) || any(supplied != expected)) {
        cli::cli_abort("{.field testlet} must match the scheduled item-to-passage assignments.")
      }
    }
    if (is.null(df_b$testlet_id)) df_b$testlet_id <- expected
    df_b$testlet_id <- check_id("testlet_id", schedule$n_testlet)
    if (any(df_b$testlet_id != expected)) {
      cli::cli_abort("{.field testlet_id} must match the scheduled item-to-passage assignments.")
    }
    df_b$testlet <- factor(df_b$testlet_id, levels = seq_len(schedule$n_testlet))
  }
  check_trials(df_b)
  df_b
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
    reg_prim <- (engine_use == "bayes_laplace")
    primary <- fit_via_cpp_cached(
      sim_dat, cpp_cache, spec = spec,
      regularized = reg_prim, re_structure = re_primary, fast_stage = fast_stage
    )
    is_sing <- isTRUE(primary$singular)
    sing_init <- if (engine_supports_singularity(engine_use)) is_sing else NA

    if (is_sing && spec$on_singular == "reduce_corr" && re_primary == "maximal") {
      primary <- fit_via_cpp_cached(
        sim_dat, cpp_cache, spec = spec,
        regularized = reg_prim, re_structure = "uncorrelated", fast_stage = fast_stage
      )
    } else if (is_sing && spec$on_singular == "switch_bayes") {
      primary <- fit_via_cpp_cached(
        sim_dat, cpp_cache, spec = spec,
        regularized = TRUE, re_structure = re_primary, fast_stage = fast_stage
      )
    }

    reduced <- if (do_compare) {
      if (is_sing || !isTRUE(primary$converged)) {
        fit_via_cpp_cached(
          sim_dat, cpp_cache, spec = spec,
          regularized = reg_prim, re_structure = "uncorrelated", fast_stage = fast_stage
        )
      } else {
        primary
      }
    } else {
      NULL
    }

    subj <- cpp_cache$sid
    item <- cpp_cache$iid
    if (!is.null(sim_dat$keep)) {
      subj <- subj[sim_dat$keep]
      item <- item[sim_dat$keep]
    }
    patterns <- replication_patterns(sim_dat$y, subj, item, schedule$n_subj, schedule$n_item,
                                     primary, spec$scale)
    return(list(primary = primary, sing_init = sing_init, reduced = reduced, nobs = sim_dat$nobs,
                patterns = patterns))
  }

  df_b <- if (is.null(data_fn)) {
    simulate_dgp_data(spec$dgp, schedule = schedule)
  } else {
    validate_custom_data(data_fn(schedule, spec), schedule, check_trials)
  }
  primary <- fit_single_dataset(
    df_b, spec = spec, engine_use = engine_use,
    re_structure = re_primary, fast_stage = fast_stage
  )
  is_sing <- isTRUE(primary$singular)
  sing_init <- if (engine_supports_singularity(engine_use)) is_sing else NA

  if (is_sing && spec$on_singular == "reduce_corr" && re_primary == "maximal") {
    primary <- fit_single_dataset(
      df_b, spec = spec, engine_use = engine_use,
      re_structure = "uncorrelated", fast_stage = fast_stage
    )
  } else if (is_sing && spec$on_singular == "switch_bayes") {
    primary <- fit_single_dataset(
      df_b, spec = spec, engine_use = "bayes_laplace",
      re_structure = re_primary, fast_stage = fast_stage
    )
  }

  reduced <- if (do_compare) {
    if (is_sing || !isTRUE(primary$converged)) {
      fit_single_dataset(
        df_b, spec = spec, engine_use = engine_use,
        re_structure = "uncorrelated", fast_stage = fast_stage
      )
    } else {
      primary
    }
  } else {
    NULL
  }

  patterns <- replication_patterns(df_b$y, df_b$subj_id, df_b$item_id, schedule$n_subj,
                                   schedule$n_item, primary, spec$scale)
  list(primary = primary, sing_init = sing_init, reduced = reduced, nobs = nrow(df_b),
       patterns = patterns)
}

#' Estimate Performance for One Combination of Participants and Items
#'
#' How often would one allocation detect the planned effect? This evaluates
#' one generating condition. For a separate false-positive check and an
#' overall decision, use [validate_design_point()].
#'
#' @details
#' Simulate `nsim` studies at fixed participant and item counts. Compare
#' rates based on all attempts (`effective_*`) with those based on valid
#' fits (`conditional_*`). Inspect estimation failures and Monte Carlo
#' intervals before interpreting power or precision. For separate checks
#' under the planned effect and the null, see [validate_design_point()].
#' @param spec A `"glmmplanr_spec"` object.
#' @param n_subj Number of subjects.
#' @param n_item Number of items.
#' @param nsim Number of Monte Carlo replications.
#' @param engine_use Estimation backend to execute (`spec$stage1_engine` or
#'   `spec$engine`).
#' @param fast_stage Use the screening settings for faster approximate fits
#'   where supported. Leave `FALSE` for final verification.
#' @param stream_seeds Integer master seed or list of independent seven-integer
#'   L'Ecuyer-CMRG states. Duplicate states among the first `nsim` entries are
#'   rejected. Distinct user-supplied states need not be independent.
#' @param data_fn Optional custom data-generating function `function(schedule, spec)`
#'   returning a trial `data.frame` (starting from `schedule$trials` or
#'   [simulate.glmmplanr_dgp()] with binary `y`, `subj_id`, `item_id`, and `cell_id`)
#'   for evaluating structural misspecification such as ability-dependent
#'   dropout, item-specific guessing, or non-normal random effects. Default
#'   `NULL` uses the model in `spec$dgp`.
#'   IDs must be positive integers within the scheduled subject, item and cell
#'   ranges. Rows may be omitted or reordered. Extra occurrences of a subject,
#'   item and cell combination trigger a warning on the first affected
#'   replication per condition. All rows are fitted. Check for duplicate
#'   responses before interpreting precision or detection rates.
#'   For testlet designs, omitted `testlet_id` values are recovered from
#'   the scheduled item-to-passage mapping; supplied `testlet_id` or `testlet`
#'   columns must agree with that mapping.
#' @param verbose If `TRUE`, show completed replications and estimated time
#'   remaining. Parallel runs update after groups of replications return.
#'   A long model fit or bootstrap can delay the next update. Progress
#'   within a checkpoint block is saved only when the block is complete.
#' @param workers Positive integer. By default one process runs the
#'   replications in order. For built-in simulations with `bayes_laplace`,
#'   `cpp_laplace`, `lme4` or `lme4_fast`, set `workers = 2L` to split
#'   replications across two local R processes using mirai. Each needs
#'   memory for its own study and model. Short runs can take longer.
#'   Use one worker for a custom generator, other engines or an outer
#'   parallel loop. Replication seeds and checkpoint blocks are independent
#'   of the worker count.
#' @param checkpoint Optional directory for a single run. By default no
#'   files are written. With the built-in data generator and `bayes_laplace`
#'   or `cpp_laplace`, completed groups of 25 simulations and the final
#'   partial group are saved. Rerun the same call with the same directory
#'   to resume. Use a new directory for each independent run. Only read
#'   your own trusted checkpoints. Keep the same R and package build.
#' @param keep_estimates If TRUE, retain each target estimate, standard
#'   error and validity flag in the `estimates` attribute. Fixed-design
#'   validation stores these by condition in its settings for [compare_alpha()].
#' @param true_target Optional finite numeric scalar (or `NA`) on `spec$scale`
#'   giving the true target effect when `data_fn` modifies the data-generating
#'   process. When `data_fn` is supplied and `true_target` is `NULL`,
#'   truth-dependent diagnostics (`coverage`, `prob_coverage`, `bias`, `rmse`,
#'   `type_m_error`, `type_s_error`, and `prob_diff_true_pp`) are returned as
#'   `NA_real_` rather than evaluated against `spec$true_effect_target`.
#' @return A single-row `data.frame` summarizing all evaluation and diagnostic
#'   layers. `power` is the rate at which the target interval excludes zero.
#'   At zero this estimates Type I error. For a custom generator with unknown
#'   truth it is a detection rate. In both cases `criterion_met` and
#'   `decision_status` are missing for power, both and joint criteria.
#'   `effective_logit_power` counts significant conditional coefficients among all
#'   replications. Error counts are in `attr(res, "error_summary")`.
#'   Absolute probability targets without a zero-difference null have `NA`
#'   detection-power and joint detection/width fields; precision and coverage
#'   remain available.
#'   `pattern_nsim` and `pattern_n_invalid` count diagnosed replications and
#'   invalid target fits. For each subject/item pattern (all correct, all
#'   incorrect, unobserved), `n_rep_*` counts replications with any such unit
#'   and `n_invalid_*` counts those with an invalid target fit. `max_obs_*`
#'   gives the largest observed response count for an all-correct or
#'   all-incorrect unit (0 if absent). See [response_patterns()] for unit counts.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80),
#'                        prob_se_method = "joint_delta")
#' result <- evaluate_design_point(spec, n_subj = 48, n_item = 24,
#'                                 nsim = 40L, stream_seeds = 417L)
#' result[c("nsim", "n_valid", "power", "power_mc_lo", "power_mc_hi")]
#' # The interval describes uncertainty in simulated power. It is not
#' # an interval for the 10-point gain itself.
#' @export
evaluate_design_point <- function(
  spec,
  n_subj,
  n_item,
  nsim = 100L,
  engine_use = spec$engine,
  fast_stage = FALSE,
  stream_seeds = 1L,
  data_fn = NULL,
  verbose = FALSE,
  true_target = NULL,
  keep_estimates = FALSE,
  checkpoint = NULL,
  workers = 1L
) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("evaluate_design_point", environment(), match.call()))
  }
  if (!inherits(spec, "glmmplanr_spec")) {
    cli::cli_abort("{.arg spec} must be a {.cls glmmplanr_spec} object.")
  }
  if (!is.null(data_fn) && !is.function(data_fn)) {
    cli::cli_abort("{.arg data_fn} must be NULL or a function of {.code (schedule, spec)}.")
  }
  if (!rlang::is_bool(fast_stage)) cli::cli_abort("{.arg fast_stage} must be TRUE or FALSE.")
  if (!rlang::is_bool(keep_estimates)) cli::cli_abort("keep_estimates must be TRUE or FALSE.")
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  n_subj <- validate_positive_int(n_subj, "n_subj", 1L)
  n_item <- validate_positive_int(n_item, "n_item", 1L)
  nsim <- validate_positive_int(nsim, "nsim", 1L)
  workers <- point_workers(workers, nsim, engine_use, data_fn)
  if (!is.list(stream_seeds)) {
    stream_seeds <- validate_integer_seed(stream_seeds, "stream_seeds")
    base_st <- allocate_stage_point_streams(stream_seeds, stage_slot = 1L, grid_ids = 1L, stride = 1L)
    stream_seeds <- derive_rep_substreams(base_st[[1L]], nsim = nsim, offset = 0L)
  } else {
    if (length(stream_seeds) < nsim) {
      cli::cli_abort("{.arg stream_seeds} list must contain at least {.arg nsim} substream seeds.")
    }
    # R versions with binom.kind encode the binomial generator in the hundred-thousands place.
    kinds <- c(7L, 107L, 207L, 407L, 507L)
    kinds <- c(kinds, kinds + 10000L)
    if ("binom.kind" %in% names(formals(base::RNGkind))) {
      kinds <- c(kinds, kinds + 100000L)
    }
    # Signed R integers encode unsigned states modulo 2^32 - 209 and 2^32 - 22853.
    states <- lapply(stream_seeds[seq_len(nsim)], function(s) {
      if (!is.integer(s) || length(s) != 7L || anyNA(s) || !is.null(dim(s)) ||
          !s[1L] %in% kinds || all(s[2:4] == 0L) || all(s[5:7] == 0L) ||
          any(s[2:4] < 0L & s[2:4] >= -209L) || any(s[5:7] < 0L & s[5:7] >= -22853L)) {
        cli::cli_abort("Each entry of {.arg stream_seeds} must be a valid seven-integer L'Ecuyer-CMRG state.")
      }
      as.integer(s)[-1L]
    })
    if (anyDuplicated(states)) {
      cli::cli_abort("Duplicate RNG states in {.arg stream_seeds}. Use independent substreams or a single integer seed.")
    }
  }
  true_override <- NULL
  if (!is.null(true_target)) {
    if (is.null(data_fn)) {
      cli::cli_abort(
        "{.arg true_target} can only be supplied with a custom {.arg data_fn}; built-in simulations use the calibrated truth in {.arg spec}."
      )
    }
    if ((!is.numeric(true_target) && !identical(true_target, NA)) ||
        !is.null(dim(true_target)) || length(true_target) != 1L ||
        (is.numeric(true_target) && !is.na(true_target) && !is.finite(true_target))) {
      cli::cli_abort("{.arg true_target} must be NULL, NA, or a single finite number on the {.val {spec$scale}} scale.")
    }
    true_override <- list(target = as.numeric(true_target))
  } else if (!is.null(data_fn)) {
    true_override <- list(target = NA_real_)
  }

  schedule <- generate_design_schedule(spec$dgp$design, n_subj = n_subj, n_item = n_item)
  check_trials <- if (!is.null(data_fn)) custom_trial_check(schedule$trials)
  re_primary <- if (fast_stage && !is.null(spec$stage1_re)) spec$stage1_re else spec$analysis_re
  cpp_cache <- if (workers == 1L && is.null(data_fn) && engine_use %in% c("cpp_laplace", "bayes_laplace")) {
    prepare_cpp_schedule_cache(spec, schedule)
  } else {
    NULL
  }

  est_vec <- rep(NA_real_, nsim)
  se_vec <- rep(NA_real_, nsim)
  pest_vec <- rep(NA_real_, nsim)
  pse_vec <- rep(NA_real_, nsim)
  sing_vec <- rep(NA, nsim)
  conv_vec <- rep(FALSE, nsim)
  status_vec <- rep("engine_error", nsim)
  err_vec <- rep("", nsim)
  nobs_vec <- rep(0L, nsim)
  patterns <- empty_pattern_totals

  do_compare <- (spec$on_singular == "flag_and_compare") && (re_primary == "maximal")
  red_est_vec <- rep(NA_real_, nsim)
  red_se_vec <- rep(NA_real_, nsim)
  red_pest_vec <- rep(NA_real_, nsim)
  red_pse_vec <- rep(NA_real_, nsim)
  red_conv_vec <- rep(FALSE, nsim)
  red_status_vec <- rep("engine_error", nsim)

  pb_id <- if (isTRUE(verbose) && nsim >= 2L) {
    cli::cli_progress_bar(
      format = "Simulating ({n_subj}x{n_item}) {cli::pb_bar} {cli::pb_current}/{cli::pb_total} [{cli::pb_percent} | ETA: {cli::pb_eta}]",
      total = nsim,
      clear = FALSE
    )
  } else {
    NULL
  }
  progress <- if (!is.null(pb_id)) function(done) cli::cli_progress_update(id = pb_id, set = done)

  simulate_one <- function(b) {
    with_rng_stream(
      stream_seeds[[b]],
      execute_single_replication(
        spec = spec,
        schedule = schedule,
        cpp_cache = cpp_cache,
        engine_use = engine_use,
        re_primary = re_primary,
        fast_stage = fast_stage,
        do_compare = do_compare,
        data_fn = data_fn, check_trials = check_trials
      )
    )
  }
  if (!is.null(checkpoint)) {
    key <- open_checkpoint(checkpoint, spec, data_fn, engine_use,
      list("point", n_subj, n_item, nsim, engine_use, fast_stage, stream_seeds[seq_len(nsim)]))
  }
  # A worker constructs its own workspace. Never serialize an external pointer.
  simulate_batch <- function(indices) {
    if (workers == 1L) return(lapply(indices, function(i) point_row(simulate_one(i))))
    groups <- split_indices(length(indices), min(length(indices), workers))
    jobs <- lapply(groups, function(group) list(
      spec = spec, n_subj = n_subj, n_item = n_item, engine = engine_use,
      re = re_primary, fast = fast_stage, compare = do_compare,
      streams = stream_seeds[indices[group]]
    ))
    parts <- run_parallel_tasks(jobs, simulate_point_group, workers, "mirai",
                                require_workers = TRUE)
    do.call(c, unname(parts))
  }
  simulate_block <- function(indices) {
    if (is.null(progress)) return(simulate_batch(indices))
    point_progress_batches(indices, workers, simulate_batch, progress)
  }
  # Use the same block boundaries when a run resumes with a different pool.
  size <- if (!is.null(checkpoint)) 25L else if (workers == 1L) 1L else 25 * workers
  if (workers > 1L && start_point_pool(workers))
    on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)
  for (b in seq_len(nsim)) {
    if (workers == 1L && is.null(checkpoint)) {
      rep_out <- simulate_one(b)
    } else {
      offset <- (b - 1L) %% size
      if (offset == 0L) {
        indices <- seq.int(b, min(b + size - 1, nsim))
        block <- if (is.null(checkpoint)) simulate_block(indices) else
          checkpoint_block(checkpoint, key, indices, simulate_block, verbose)
      }
      rep_out <- block[[offset + 1L]]
    }
    est_vec[b] <- rep_out$primary$est
    se_vec[b] <- rep_out$primary$se
    pest_vec[b] <- rep_out$primary$prob_est
    pse_vec[b] <- rep_out$primary$prob_se
    sing_vec[b] <- rep_out$sing_init
    conv_vec[b] <- isTRUE(rep_out$primary$converged)
    status_vec[b] <- rep_out$primary$status
    err_vec[b] <- rep_out$primary$error_reason
    nobs_vec[b] <- rep_out$nobs
    patterns <- combine_pattern_totals(patterns, rep_out$patterns)

    if (do_compare && !is.null(rep_out$reduced)) {
      red_est_vec[b] <- rep_out$reduced$est
      red_se_vec[b] <- rep_out$reduced$se
      red_pest_vec[b] <- rep_out$reduced$prob_est
      red_pse_vec[b] <- rep_out$reduced$prob_se
      red_conv_vec[b] <- isTRUE(rep_out$reduced$converged)
      red_status_vec[b] <- rep_out$reduced$status
    }
    # Include reused blocks and count the final batch only after a successful save.
    if (!is.null(progress) && (b == nsim || b %% size == 0L)) progress(b)
  }

  out <- summarize_mc_metrics(
    est = est_vec,
    se = se_vec,
    prob_est = pest_vec,
    prob_se = pse_vec,
    singular = sing_vec,
    converged = conv_vec,
    status = status_vec,
    error_reasons = err_vec,
    nobs = nobs_vec,
    spec = spec,
    n_subj = schedule$n_subj,
    n_item = schedule$n_item,
    nsim = nsim,
    engine_use = engine_use,
    true_override = true_override
  )

  if (do_compare) {
    red_sum <- summarize_mc_metrics(
      est = red_est_vec,
      se = red_se_vec,
      prob_est = red_pest_vec,
      prob_se = red_pse_vec,
      singular = rep(FALSE, nsim),
      converged = red_conv_vec,
      status = red_status_vec,
      error_reasons = rep("", nsim),
      nobs = nobs_vec,
      spec = spec,
      n_subj = schedule$n_subj,
      n_item = schedule$n_item,
      nsim = nsim,
      engine_use = engine_use,
      true_override = true_override
    )
    out$reduced_power <- red_sum$power
    out$reduced_ci_width_mean <- red_sum$ci_width_mean
    out$reduced_coverage <- red_sum$coverage
  }

  out[pattern_columns] <- as.list(patterns)
  if (keep_estimates) {
    mult <- if (spec$scale == "pp") 100 else 1
    attr(out, "estimates") <- data.frame(
      estimate = if (spec$scale == "logit") est_vec else mult * pest_vec,
      std_error = if (spec$scale == "logit") se_vec else mult * pse_vec,
      valid = valid_target_fit(est_vec, se_vec, conv_vec, status_vec, pest_vec, pse_vec, spec$scale))
  }
  out
}

probability_contrast_null_status <- function(dgp, weights, scale, prob_estimand = "marginal") {
  if (identical(scale, "logit")) {
    return(list(ok = TRUE, kind = "ok", reason = NULL))
  }
  weights <- align_cell_weights(dgp$design, weights, arg = "weights")
  if (!(any(weights > 0) && any(weights < 0))) {
    return(list(
      ok = FALSE,
      kind = "single_sign",
      reason = "An absolute probability target has no between-condition null difference."
    ))
  }
  w_scale <- max(abs(weights))
  w_unit <- weights / w_scale
  g <- dgp$chance
  a <- dgp$position_distribution
  floor_p <- g
  ceiling_p <- 1
  if (!is.null(a)) {
    rate <- drop(a$weights %*% a$lapse)
    floor_p <- (1 - rate) * g + rate * a$q
    ceiling_p <- (1 - rate) + rate * a$q
  }
  lower_u <- sum(pmin(w_unit, 0) * ceiling_p) + sum(pmax(w_unit, 0) * floor_p)
  upper_u <- sum(pmax(w_unit, 0) * ceiling_p) + sum(pmin(w_unit, 0) * floor_p)
  mult <- if (identical(scale, "pp")) 100.0 else 1.0
  lower <- lower_u * w_scale * mult
  upper <- upper_u * w_scale * mult
  fmt_b <- if (min(abs(c(lower, upper))) >= 0.01 && max(abs(c(lower, upper))) < 1e4) "%.2f" else "%.4g"
  if (lower_u >= 0.0 || upper_u <= 0.0) {
    return(list(
      ok = FALSE,
      kind = "zero_unattainable",
      lower = lower,
      upper = upper,
      reason = sprintf(
        paste0("Zero is outside the attainable probability contrast (", fmt_b, " to ", fmt_b, " %s) for chance = %.4g and the supplied contrast weights."),
        lower, upper, scale, g
      )
    ))
  }
  X <- dgp$design$X_cells
  direction <- tryCatch(drop(qr.solve(X, w_unit)), error = function(e) NULL)
  if (is.null(direction) || any(!is.finite(direction))) {
    return(list(
      ok = FALSE,
      kind = "zero_unattainable",
      reason = "Zero is outside the attainable probability contrast for this design and weights."
    ))
  }
  contrast_at <- function(shift) {
    trial <- dgp
    trial$beta <- dgp$beta + shift * direction
    true_prob_effect(trial, w_unit, prob_estimand)
  }
  limit <- 1.0
  while (limit < 1024.0 && (contrast_at(-limit) >= 0.0 || contrast_at(limit) <= 0.0)) {
    limit <- 2.0 * limit
  }
  f_lo <- contrast_at(-limit)
  f_hi <- contrast_at(limit)
  if (!is.finite(f_lo) || !is.finite(f_hi) || !(f_lo < 0.0 && f_hi > 0.0)) {
    return(list(
      ok = FALSE,
      kind = "numerical_boundary",
      lower = lower,
      upper = upper,
      reason = sprintf(
        paste0("Zero lies within or on the machine-precision boundary of the contrast range (", fmt_b, " to ", fmt_b, " %s), where a zero-contrast null cannot be bracketed reliably in double precision for chance = %.4g and these extreme relative weights."),
        lower, upper, scale, g
      )
    ))
  }
  rt <- tryCatch(
    stats::uniroot(contrast_at, c(-limit, limit), f.lower = f_lo, f.upper = f_hi, tol = .Machine$double.eps, maxiter = 2000L),
    error = function(e) NULL
  )
  if (is.null(rt) || !is.finite(rt$root)) {
    return(list(
      ok = FALSE,
      kind = "numerical_boundary",
      lower = lower,
      upper = upper,
      reason = "Zero lies too close to the probability boundary for reliable double-precision null calibration under these extreme relative weights."
    ))
  }
  trial_null <- dgp
  trial_null$beta <- dgp$beta + rt$root * direction
  p_null <- dgp_cell_probabilities(trial_null, "marginal")
  resid_tol <- min(1e-8, 0.01 * min(-lower_u, upper_u))
  unit_null_resid <- abs(true_prob_effect(trial_null, w_unit, prob_estimand))
  if (!is.finite(unit_null_resid) || unit_null_resid > resid_tol || any(p_null <= floor_p | p_null >= ceiling_p)) {
    return(list(
      ok = FALSE,
      kind = "numerical_boundary",
      lower = lower,
      upper = upper,
      reason = sprintf(
        paste0("In double precision, the required null probabilities round to their limits. Zero lies within the theoretical contrast range (", fmt_b, " to ", fmt_b, " %s) for chance = %.4g."),
        lower, upper, scale, g
      )
    ))
  }
  list(ok = TRUE, kind = "ok", reason = NULL, limit = limit, direction = direction, shift = rt$root)
}

prob_target_kind <- function(spec) {
  w <- spec$contrast_weights
  if (length(w) == 0L ||
      (all(is.finite(w)) && all(w >= -1e-12) && abs(sum(w) - 1.0) <= 1e-8)) {
    return("absolute")
  }
  if (all(is.finite(w)) && any(abs(w) > 0)) {
    w_u <- w / max(abs(w))
    if (any(w_u > 0) && any(w_u < 0) && abs(sum(w_u)) <= 1e-8) {
      return("difference")
    }
  }
  "weighted_contrast"
}

can_define_null_target <- function(spec) {
  if (!is.null(spec$has_null_target)) return(isTRUE(spec$has_null_target))
  if (identical(spec$scale, "logit")) return(TRUE)
  if (!is.null(spec$dgp)) {
    est <- if (is.null(spec$prob_estimand)) "marginal" else spec$prob_estimand
    return(probability_contrast_null_status(spec$dgp, spec$contrast_weights, spec$scale, est)$ok)
  }
  w <- spec$contrast_weights
  all(is.finite(w)) && any(w > 0) && any(w < 0)
}

null_target_spec <- function(spec) {
  dgp <- spec$dgp
  X <- dgp$design$X_cells
  if (spec$scale == "logit") {
    dgp$beta[[spec$effect_col]] <- 0
  } else {
    w <- align_cell_weights(dgp$design, spec$contrast_weights, arg = "contrast_weights")
    if (!any(w > 0) || !any(w < 0)) {
      cli::cli_abort(c(
        "A probability-scale null requires finite contrast weights of both signs (a difference between conditions).",
        "i" = "For a single-condition or absolute probability precision target, validate interval coverage and width attainment under the planned condition via {.fn validate_design_point} or {.fn evaluate_design_point}."
      ))
    }
    null_st <- probability_contrast_null_status(dgp, w, spec$scale, spec$prob_estimand)
    if (!null_st$ok) {
      cli::cli_abort(null_st$reason)
    }
    dgp$beta <- dgp$beta + null_st$shift * null_st$direction
  }
  cells <- dgp$design$cells$cell_name
  dgp$mu_cells <- stats::setNames(drop(X %*% dgp$beta), cells)
  dgp$target_cell_probs <- dgp$achieved_cell_probs <-
    stats::setNames(dgp_cell_probabilities(dgp, "marginal"), cells)
  spec$dgp <- dgp
  spec$true_beta <- unname(dgp$beta[[spec$effect_col]])
  spec$true_prob_diff <- true_prob_effect(dgp, spec$contrast_weights, spec$prob_estimand)
  spec$true_prob_diff_pp <- 100 * spec$true_prob_diff
  spec$true_effect_target <- switch(spec$scale, logit = spec$true_beta,
    prob = spec$true_prob_diff, pp = spec$true_prob_diff_pp)
  if (identical(spec$scale, "logit") && abs(spec$true_effect_target) > 1e-8) {
    cli::cli_abort("Failed to calibrate a zero target contrast.")
  }
  spec$calibrated_null <- TRUE
  spec
}

#' Check One Allocation Before Recruiting
#'
#' @description
#' Can the selected plan meet the study target while keeping false positives
#' under control? Use a fresh seed and limits chosen before the check.
#' Start with `print(check)` or `summary(check)$decision`.
#'
#' * `meets_limits` means this allocation passed the specified checks under
#'   the supplied assumptions. Check any remaining scenarios and constraints.
#' * `hold` means evidence is missing or inconclusive. Inspect the reason
#'   before changing participant or item counts. Omitting `limits` prevents
#'   a positive decision.
#' * `revise` means a check failed. Review the model if coverage is poor.
#'   Reconsider allocations if the power target failed.
#'
#' **Which limit applies?** Check the observed fraction of valid fits
#' in each condition against `min_valid_rate`. Among valid intervals
#' under the planned effect, the lower confidence bound for coverage must
#' reach `min_coverage`. Under a zero effect, the upper bound for false
#' positives must stay at or below `max_null_detection`.
#'
#' Run `example("validate_design_point")` to check one allocation without
#' searching. The example uses the widths of two assumed 95% probability
#' ranges to set the participant and item intercept SDs. Their endpoints
#' can shift during calibration. Use [calibrate_dgp()] for details.
#' To edit the example, open
#' `system.file("examples", "one-allocation.R", package = "glmmplanr")`.
#' Pass the complete result to [report_plan()] to report the current limits.
#'
#' @details
#' Evaluates the complete analysis specified by `spec` under the planned
#' effect and a null on the same target scale, using disjoint random streams.
#' On the probability scale the null shifts cell logits along the supplied
#' contrast until its probability difference is zero, holding the covariance
#' structure fixed. On the logit scale it sets the focal coefficient to zero.
#' For partial item presentation (`items_per_subject`), validation conditions
#' on the fixed schedule determined by `design$item_seed` while drawing fresh
#' participant/item effects, missingness, and responses; evaluate multiple
#' `item_seed` values if item assignment will be re-randomized at execution.
#'
#' Use `summary(spec, nsim = 500)` to inspect the amount of work before
#' fitting. Set `verbose = TRUE` for progress and estimated time remaining.
#' A checkpoint resumes the prespecified check with the original seed and
#' limits. It cannot increase the budget or provide independent confirmation.
#' @inheritParams evaluate_design_point
#' @param seed Integer seed for fixed-size validation. Use a fresh seed for
#'   each independent confirmation. Validation now uses alternating null and
#'   planned substreams of the initial stream, separate from search streams.
#'   Reusing a validation seed repeats the same simulation sequence.
#' @param true_target Optional numeric vector on `spec$scale` giving known true
#'   target values when a custom `data_fn` modifies the data-generating process
#'   (e.g., `c(null = 0, planned = 12)` or `c(planned = 12)`). Cannot be
#'   supplied when `data_fn` is `NULL`. When `data_fn` is supplied and
#'   `true_target` is `NULL`, `true_target` and `coverage` are set to `NA_real_`
#'   because the custom generator's true targets are unverified.
#' @param limits Optional named numeric vector of prespecified validation
#'   limits. Supply `min_valid_rate` (observed valid fraction in every
#'   condition), `min_coverage` (planned coverage lower bound among valid
#'   intervals), and, when a null exists, `max_null_detection` (upper bound
#'   on null detection under the specified failure policy). All are
#'   proportions. Omit the last entry for an absolute probability. These
#'   additional checks do not change the planned criterion or simulation.
#' @return A data frame of class `glmmplanr_validation` with two rows
#'   (`"null"` and `"planned"`) for contrasts with an attainable zero null
#'   or logit targets, or one `"planned"` row when no zero null exists on the
#'   probability scale (e.g., an absolute probability target or asymmetric
#'   weights under nonzero guessing), including the true target, planned
#'   `decision_status` under the same denominator and criterion as
#'   [optimize_sample_size()], and the valid-fit count (`n_valid`).
#'   Read `detection` as the false positive rate under a verified zero
#'   null and as power under a nonzero planned effect. Among valid fits,
#'   `coverage` measures how often the interval contains the true target.
#'   The other rates are `width_attainment` (interval within the width limit),
#'   `joint_attainment` (detection and width in the same study), and
#'   `rope_attainment` (interval entirely outside the specified region).
#'   ROPE rates are missing when the region is unattainable or a probability
#'   target without a zero null has no explicit region. A zero planned effect
#'   has no power-based decision. Read its detection rate as Type I error.
#'   If the planned truth is unknown, detection is descriptive and power-based
#'   decisions are missing.
#'   Each rate has Wilson Monte Carlo bounds ending in `_lo` and `_hi`.
#'   Without a width limit, width and joint attainment are unavailable.
#'   Coverage can still be evaluated when the true target is known.
#'   Response-pattern counts follow [evaluate_design_point()].
#'   Use [plot.glmmplanr_validation()] to display these results. The
#'   `validation_settings` attribute includes the seed, target specification
#'   and limits. Save the complete result with [saveRDS()] for
#'   [summary.glmmplanr_validation()] and [report_plan()]. Save any custom
#'   generator separately. Use a fresh seed after selecting a candidate.
#' @example inst/examples/one-allocation.R
#' @export
validate_design_point <- function(
  spec,
  n_subj,
  n_item,
  nsim = 200L,
  seed = 2026L,
  data_fn = NULL,
  verbose = FALSE,
  true_target = NULL,
  limits = NULL,
  keep_estimates = FALSE,
  checkpoint = NULL,
  workers = 1L
) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("validate_design_point", environment(), match.call()))
  }
  if (!inherits(spec, "glmmplanr_spec")) cli::cli_abort("Supply a target specification.")
  if (!is.null(data_fn) && !is.function(data_fn)) {
    cli::cli_abort("{.arg data_fn} must be NULL or a function of {.code (schedule, spec)}.")
  }
  if (!is.null(true_target) && is.null(data_fn)) {
    cli::cli_abort(
      "{.arg true_target} can only be supplied with a custom {.arg data_fn}; built-in simulations use the calibrated truth in {.arg spec}."
    )
  }
  if (!rlang::is_bool(verbose)) cli::cli_abort("{.arg verbose} must be TRUE or FALSE.")
  n_subj <- validate_positive_int(n_subj, "n_subj", 1L)
  n_item <- validate_positive_int(n_item, "n_item", 1L)
  nsim <- validate_positive_int(nsim, "nsim", 1L)
  workers <- point_workers(workers, nsim, spec$engine, data_fn)
  seed <- validate_integer_seed(seed, "seed")
  if (!is.null(spec$dgp$trial_process)) {
    spec <- schedule_target(spec, generate_design_schedule(spec$dgp$design, n_subj, n_item))
  }
  validation <- validation_streams(seed, nsim)
  has_null <- can_define_null_target(spec)
  if (!is.null(limits)) {
    required <- c("min_valid_rate", "min_coverage", if (has_null) "max_null_detection")
    if (!is.numeric(limits) || !is.null(dim(limits)) || anyDuplicated(names(limits)) ||
        !setequal(names(limits), required) || any(!is.finite(limits)) ||
        any(limits <= 0 | limits > 1) || (has_null && limits[["max_null_detection"]] == 1)) {
      cli::cli_abort("{.arg limits} must give one positive proportion for each of {.val {required}}. The null ceiling must be below one.")
    }
  }
  if (has_null) {
    specs <- list(null = null_target_spec(spec), planned = spec)
  } else {
    p_kind <- prob_target_kind(spec)
    null_st_v <- probability_contrast_null_status(
      spec$dgp, spec$contrast_weights, spec$scale,
      if (is.null(spec$prob_estimand)) "marginal" else spec$prob_estimand
    )
    if (identical(p_kind, "absolute")) {
      cli::cli_inform(c(
        "i" = "Target {.val {spec$effect_input}} on the {.val {spec$scale}} scale estimates an absolute probability rather than a between-condition difference.",
        "i" = "No zero-difference null applies; validating interval coverage and width attainment under the {.val planned} condition only."
      ))
    } else if (identical(null_st_v$kind, "numerical_boundary")) {
      cli::cli_inform(c(
        "i" = "{null_st_v$reason}",
        "i" = "Validating precision and coverage under the {.val planned} condition only."
      ))
    } else {
      cli::cli_inform(c(
        "i" = "Zero lies outside the attainable probability contrast for {.val {spec$effect_input}} on the {.val {spec$scale}} scale.",
        "i" = "No zero-contrast null exists under this guessing floor and weights; validating precision and coverage under the {.val planned} condition only."
      ))
    }
    specs <- list(planned = spec)
  }
  true_targets <- resolve_validation_truth(true_target, specs, data_fn, spec$scale)
  if (!is.null(checkpoint))
    open_checkpoint(checkpoint, spec, data_fn, spec$engine,
                    list("validation", n_subj, n_item, nsim, seed, limits, names(specs)))
  if (verbose || interactive()) {
    work <- summary(spec, nsim = nsim)
    if (verbose || work$bootstrap_refits > 0)
      cli::cli_inform("Planned studies: {work$studies}. Bootstrap refits if all primary fits succeed: {work$bootstrap_refits}.")
  }
  if (workers > 1L && start_point_pool(workers))
    on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)
  rows <- lapply(seq_along(specs), function(i) {
    cond_nm <- names(specs)[i]
    sp <- specs[[i]]
    tt_i <- unname(true_targets[[cond_nm]])
    if (isTRUE(verbose)) {
      cli::cli_inform("Validating {.val {cond_nm}} condition at ({n_subj} x {n_item})...")
    }
    ev <- evaluate_design_point(
      sp, n_subj, n_item, nsim,
      stream_seeds = validation[[cond_nm]],
      workers = workers,
      data_fn = data_fn,
      verbose = verbose,
      keep_estimates = keep_estimates,
      checkpoint = if (!is.null(checkpoint)) file.path(checkpoint, cond_nm),
      true_target = if (is.null(data_fn)) NULL else tt_i
    )
    cover <- if (is.finite(ev$coverage)) {
      wilson_mc_ci(round(ev$coverage * ev$n_valid), ev$n_valid, sp$mc_conf_level)
    } else {
      c(lo = NA_real_, hi = NA_real_)
    }
    row <- data.frame(
      condition = cond_nm,
      scale = sp$scale,
      true_target = tt_i,
      nsim = nsim,
      n_valid = ev$n_valid,
      valid_rate = ev$valid_rate,
      decision_status = if (identical(cond_nm, "planned")) ev$decision_status else NA_character_,
      detection = ev$power,
      detection_lo = if (is.na(ev$power)) NA_real_ else ev$power_mc_lo,
      detection_hi = if (is.na(ev$power)) NA_real_ else ev$power_mc_hi,
      coverage = ev$coverage,
      coverage_lo = unname(cover["lo"]),
      coverage_hi = unname(cover["hi"]),
      width_attainment = ev$aipe_prob,
      width_attainment_lo = if (is.na(ev$aipe_prob)) NA_real_ else ev$aipe_mc_lo,
      width_attainment_hi = if (is.na(ev$aipe_prob)) NA_real_ else ev$aipe_mc_hi,
      joint_attainment = ev$joint_prob,
      joint_attainment_lo = if (is.na(ev$joint_prob)) NA_real_ else ev$joint_mc_lo,
      joint_attainment_hi = if (is.na(ev$joint_prob)) NA_real_ else ev$joint_mc_hi,
      rope_attainment = ev$rope_excl_prob,
      rope_attainment_lo = if (is.na(ev$rope_excl_prob)) NA_real_ else ev$rope_mc_lo,
      rope_attainment_hi = if (is.na(ev$rope_excl_prob)) NA_real_ else ev$rope_mc_hi,
      top_error_reason = ev$top_error_reason,
      singular_rate = ev$singular_rate,
      ev[pattern_columns],
      stringsAsFactors = FALSE
    )
    if (keep_estimates) attr(row, "estimates") <- attr(ev, "estimates")
    row
  })
  zero_truth_verified <- stats::setNames(vapply(names(specs), function(cnm) {
    sp_c <- specs[[cnm]]
    tt_c <- unname(true_targets[[cnm]])
    override <- if (!is.null(data_fn)) list(target = tt_c)
    identical(detection_label(sp_c, tt_c, override), "Type I error")
  }, logical(1L)), names(specs))
  null_verified <- if ("null" %in% names(zero_truth_verified)) {
    isTRUE(zero_truth_verified[["null"]])
  } else {
    FALSE
  }
  design <- spec$dgp$design
  # These formulas only reference design columns. Do not save their construction frames.
  for (key in c("fixed_rhs", "subj_rhs", "item_rhs", "testlet_rhs")) {
    if (!is.null(design[[key]])) environment(spec$dgp$design[[key]]) <- baseenv()
  }
  if (keep_estimates) {
    estimates <- stats::setNames(lapply(rows, attr, "estimates"), names(specs))
    for (i in seq_along(rows)) attr(rows[[i]], "estimates") <- NULL
  }
  out <- do.call(rbind, rows)
  settings <- list(n_subj = n_subj, n_item = n_item,
      seed = seed, spec = spec, custom_data = !is.null(data_fn), limits = limits,
      items_per_subject = if (is.null(design$items_per_subject)) n_item else design$items_per_subject,
      has_null = has_null, null_verified = null_verified,
      zero_truth_verified = zero_truth_verified,
      alpha = spec$alpha, mc_conf_level = spec$mc_conf_level,
      failure_policy = spec$failure_policy, criterion = spec$criterion, power_min = spec$power_min,
      ci_width = spec$ci_width, ci_assurance = spec$ci_assurance, rope = spec$rope)
  if (keep_estimates) settings$estimates <- estimates
  structure(out, class = c("glmmplanr_validation", "data.frame"),
    validation_settings = settings, validation_key = validation_key(out, settings))
}

resolve_validation_truth <- function(true_target, specs, data_fn, scale) {
  cond_nms <- names(specs)
  if (is.null(true_target)) {
    if (is.null(data_fn)) {
      return(vapply(specs, `[[`, numeric(1L), "true_effect_target"))
    }
    cli::cli_inform(c(
      "i" = "Custom {.arg data_fn} supplied without {.arg true_target}: true target effects are unverified ({.code NA}), so coverage is {.code NA} and null-row detection is not labeled as nominal Type I error.",
      "i" = "Supply {.arg true_target} on the {.val {scale}} scale (e.g., {.code c(null = 0, planned = ...)} or {.code c(planned = ...)}) when the custom generator's true targets are known."
    ))
    return(stats::setNames(rep(NA_real_, length(cond_nms)), cond_nms))
  }
  if ((!is.numeric(true_target) && !all(is.na(true_target))) ||
      !is.null(dim(true_target)) || !length(true_target) ||
      any(!is.na(true_target) & !is.finite(as.numeric(true_target)))) {
    cli::cli_abort("{.arg true_target} must contain finite numbers (or NA) on the {.val {scale}} scale.")
  }
  nms <- names(true_target)
  if (!is.null(nms) && any(nzchar(nms))) {
    if (any(!nzchar(nms)) || anyDuplicated(nms) || !all(nms %in% cond_nms)) {
      cli::cli_abort("Names of {.arg true_target} must be unique entries from {.val {cond_nms}}.")
    }
    out <- stats::setNames(rep(NA_real_, length(cond_nms)), cond_nms)
    out[nms] <- as.numeric(true_target)
    return(out)
  }
  if (length(true_target) != length(cond_nms)) {
    cli::cli_abort(
      "Supply {.arg true_target} of length {length(cond_nms)} matching {.val {cond_nms}}, or a named vector (e.g., {.code c(planned = ...)} or {.code c(null = 0, planned = ...)})."
    )
  }
  stats::setNames(as.numeric(true_target), cond_nms)
}

#' Compare Analysis Models for Data with Correlated Random Effects
#'
#' Generates paired datasets from the maximal correlated data-generating process
#' (optionally under a null focal effect to inspect Type I error inflation) and
#' compares competing analysis strategies side by side on the logit scale.
#' Use [validate_design_point()] to validate the actual target and analysis.
#'
#' @inheritParams evaluate_design_point
#' @param dgp A `"glmmplanr_dgp"` object.
#' @param effect Focal fixed effect name (e.g., `"exposure:spacing"`).
#' @param include_null Logical; if `TRUE` (default), also evaluates empirical
#'   Type I error when the focal conditional effect is zeroed out while keeping
#'   all maximal random slopes active.
#' @param alpha Significance level (default `0.05`).
#' @param seed Integer RNG seed (default `2026L`).
#' @return A `data.frame` of class `"glmmplanr_stress_test"`. At a zero
#'   planned effect, `power` and `conditional_power` describe false positives
#'   under the planned input. `type1_error` uses a separate null simulation.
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
  null <- probability_contrast_null_status(spec$dgp, spec$contrast_weights, spec$scale, spec$prob_estimand)
  if (spec$criterion == "rope") {
    check_rope_range(spec$rope, spec$dgp, spec$contrast_weights, spec$scale, spec$criterion, context)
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

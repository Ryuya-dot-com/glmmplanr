#' Build a Response Model from Expected Accuracy
#'
#' @description
#' Use `design$cells$cell_name` to name the average probabilities.
#' Enter `0.60` for 60% correct. Review the mapping in
#' `summary(dgp)$cell_diagnostics`. Use [specify_target()] to choose
#' a comparison.
#'
#' A three-choice test can use `chance = 1/3` if the planned model includes
#' that fixed guessing floor. For ordinary logistic regression use `chance = 0`.
#' The example assumes no random slopes. Check plausible variation in the
#' effect across learners and words before adopting a design.
#'
#' Run `example("calibrate_dgp")` to check the two probabilities.
#'
#' @details
#' Numerically inverts researcher-specified marginal cell response probabilities
#' \eqn{P(Y = 1 \mid X)} into data-generating conditional fixed-effect
#' coefficients \eqn{\beta} on the guessing-adjusted logit scale using
#' one-dimensional Gauss-Hermite quadrature over the combined normal random-effect
#' variance per cell and `nleqslv`. Averaging over random effects pulls
#' each cell probability toward \eqn{(1 + g)/2}, the midpoint between
#' the chosen guessing floor and one. Contrasts across cells can change
#' in either direction when the random-effect variances differ.
#'
#' The reduction to a single normal variance per cell is exact. The integral
#' is evaluated numerically and checked against adaptive integration.
#' @param design A `"glmmplanr_design"` object created by [design_crossed()].
#' @param trial_process Optional [trial_process()] for simulation. With this
#'   option, inputs and prior checks describe attentive responses at position
#'   one. To average over the scheduled trials, supply both a schedule and
#'   named contrast weights to [predict()][predict.glmmplanr_dgp].
#' @param cell_probs Numeric vector of target marginal accuracy probabilities
#'   (one per design cell), strictly inside `(chance, 1)`. Use the names in
#'   `design$cells$cell_name` (e.g., `c(incidental_massed = 0.50, ...)`).
#'   Unnamed vectors must follow that exact order. Matrices and arrays are
#'   rejected.
#' @param chance Guessing probability (lower asymptote \eqn{g \in [0, 1)},
#'   default `0`). Use `0` for an ordinary binary logit model -- including
#'   recall, production, yes/no or old/new judgments (even though there are two
#'   response options), and multiple-choice tasks analyzed with standard
#'   `lme4::glmer(..., family = binomial())`. Set `chance = 1/m` (e.g., `1/3`
#'   for 3AFC, `0.25` for 4AFC) only when you intend to model and analyze a
#'   fixed lower guessing asymptote \eqn{g + (1 - g)\,\mathrm{logit}^{-1}(\eta)}.
#' @param subj_sd Participant SDs on the conditional logit scale. Supply
#'   an intercept SD or all SDs in `colnames(design$Z_subj_cells)` order
#'   or by name. Required unless you supply `subj_prob_range`.
#' @param item_sd Item SDs on the same scale. For a single SD supply the
#'   intercept SD. For a vector, use the names or order given by
#'   `colnames(design$Z_item_cells)`. Required unless you supply
#'   `item_prob_range`.
#' @param subj_prob_range Optional numeric vector `c(low, high)` giving the 95%
#'   subject accuracy range used to specify the intercept SD via its width on
#'   the adjusted logit scale. Both endpoints must lie in `(chance, 1)`.
#'   Vary just the participant intercept, holding other random effects at
#'   zero. Calibration sets the location from `cell_probs`,
#'   so the fitted endpoints can shift. Ignored when `subj_sd` is supplied.
#' @param item_prob_range Optional numeric vector `c(low, high)` giving the 95%
#'   item accuracy range used in the same way. Ignored if `item_sd` is
#'   supplied directly.
#' @param slope_sd_ratio Numeric scalar or vector specifying the ratio of random
#'   slope SDs to the corresponding random intercept SD (default `0`, i.e.,
#'   random intercepts only unless you explicitly specify a positive ratio such
#'   as `0.35` or pass full SD vectors in `subj_sd` / `item_sd`). The same
#'   ratio applies to each grouping factor, including testlets. A full SD
#'   vector overrides the ratio for that group. If slope sets differ,
#'   use an unnamed scalar ratio or supply full SD vectors.
#' @param corr_structure Correlation specification for random effects: a single
#'   equicorrelation scalar \eqn{\rho} (default `0.20`), `"zero"` (uncorrelated
#'   random effects), a correlation matrix, or a named list
#'   `list(subj = ..., item = ...)`. Include `testlet` in the list for
#'   a testlet design. Match each positive-definite matrix to all columns
#'   of the corresponding random-effects design, including zero-SD terms.
#'   A zero SD forces the associated covariances to zero.
#' @param control Use `plan_control(stage = "calibration")` for numerical settings
#'   (`n_quad`, `check_nsim`, `seed`). For testlets, set `testlet_sd`
#'   or `testlet_prob_range`. Use `participant_testlet_sd` for variation
#'   specific to a participant and passage.
#'
#' @seealso `dgp_from(from = "parameters")` for conditional logit coefficients.
#' @return An S3 object of class `"glmmplanr_dgp"` containing the calibrated
#'   conditional parameter vector `beta`, naive uncalibrated benchmarks,
#'   random-effect covariance matrices (`Sigma_subj`, `Sigma_item`,
#'   `Sigma_testlet`) and Cholesky factors, solver diagnostics, and prior
#'   predictive check results.
#'
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' # The SDs describe differences among learners and words on the logit scale.
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' predict(dgp)
#' # The expected gain is 70% minus 60%, or 10 percentage points.
#' # Compare a model with varying effects. The ratio is illustrative.
#' varying <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                          chance = 1/3, subj_sd = .8, item_sd = .6,
#'                          slope_sd_ratio = .35)
#' predict(varying)
#' # The averages stay the same. The slope SDs are .28 and .21 logits.
#' c(learner = unname(varying$tau_subj[2]), word = unname(varying$tau_item[2]))
#' @export
calibrate_dgp <- function(
  design,
  cell_probs,
  chance = 0,
  subj_sd = NULL,
  item_sd = NULL,
  subj_prob_range = NULL,
  item_prob_range = NULL,
  slope_sd_ratio = 0,
  corr_structure = 0.20,
  control = plan_control(stage = "calibration"),
  trial_process = NULL
) {
  build_calibrated_dgp(
    design, cell_probs = cell_probs, chance = chance, subj_sd = subj_sd, item_sd = item_sd,
    subj_prob_range = subj_prob_range, item_prob_range = item_prob_range,
    slope_sd_ratio = slope_sd_ratio, corr_structure = corr_structure,
    control = control, trial_process = trial_process
  )
}

build_calibrated_dgp <- function(
  design,
  cell_probs = NULL,
  beta_input = NULL,
  chance = 0,
  subj_sd = NULL,
  item_sd = NULL,
  subj_prob_range = NULL,
  item_prob_range = NULL,
  slope_sd_ratio = 0,
  corr_structure = 0.20,
  control = plan_control(stage = "calibration"),
  trial_process = NULL
) {
  if (!inherits(control, "glmmplanr_calibrate_control")) {
    cli::cli_abort("{.arg control} must be created by {.code plan_control(stage = 'calibration')}.")
  }
  if (uses_box_muller()) {
    if (is.null(control$seed)) control$seed <- sample.int(.Machine$integer.max, 1L)
    return(isolated_seeded_call("build_calibrated_dgp", environment(), match.call()))
  }
  testlet_sd <- control$testlet_sd
  testlet_prob_range <- control$testlet_prob_range
  participant_testlet_sd <- control$participant_testlet_sd
  n_quad <- control$n_quad
  check_nsim <- control$check_nsim
  seed <- control$seed

  if (!inherits(design, "glmmplanr_design")) {
    cli::cli_abort("{.arg design} must be a {.cls glmmplanr_design} object.")
  }
  checked_coefficient_names(design$X_cells)
  if (participant_testlet_sd > 0 && !design$has_testlet) {
    cli::cli_abort("{.arg participant_testlet_sd} must be nonnegative and requires a testlet design when positive.")
  }
  if (!is.null(trial_process) && !inherits(trial_process, "glmmplanr_trial_process"))
    cli::cli_abort("Supply a trial process created with trial_process().")
  h <- trial_process$carryover
  if (!is.null(h)) {
    cells <- as.character(design$cells$cell_name)
    if (!setequal(if (is.matrix(h)) rownames(h) else names(h), cells))
      cli::cli_abort("Name carryover shifts for every design cell in {.code design$cells$cell_name}.")
    trial_process$carryover <- if (is.matrix(h)) h[cells, cells, drop = FALSE] else h[cells]
  }
  validate_chance(chance)

  invert <- is.null(beta_input)
  if (invert) target_probs <- align_cell_probs(design, cell_probs, chance)

  # Resolve subject and item random-effect SD vectors
  p_subj <- ncol(design$Z_subj_cells)
  p_item <- ncol(design$Z_item_cells)

  subj_re_map <- build_effect_map(design$subj_rhs, design$cells, design$Z_subj_cells)
  item_re_map <- build_effect_map(design$item_rhs, design$cells, design$Z_item_cells)

  tau_subj <- resolve_re_sds(
    prob_range = subj_prob_range,
    direct_sd = subj_sd,
    n_re = p_subj,
    slope_sd_ratio = slope_sd_ratio,
    chance = chance,
    re_names = colnames(design$Z_subj_cells),
    label = "subj",
    re_map = subj_re_map
  )
  tau_item <- resolve_re_sds(
    prob_range = item_prob_range,
    direct_sd = item_sd,
    n_re = p_item,
    slope_sd_ratio = slope_sd_ratio,
    chance = chance,
    re_names = colnames(design$Z_item_cells),
    label = "item",
    re_map = item_re_map
  )

  corr_subj_spec <- if (is.list(corr_structure) && !is.null(corr_structure$subj)) {
    corr_structure$subj
  } else {
    corr_structure
  }
  corr_item_spec <- if (is.list(corr_structure) && !is.null(corr_structure$item)) {
    corr_structure$item
  } else {
    corr_structure
  }

  R_subj <- build_corr_matrix(p_subj, corr_subj_spec, colnames(design$Z_subj_cells), "subj", re_map = subj_re_map)
  R_item <- build_corr_matrix(p_item, corr_item_spec, colnames(design$Z_item_cells), "item", re_map = item_re_map)

  Sigma_subj <- diag(tau_subj, nrow = p_subj) %*% R_subj %*% diag(tau_subj, nrow = p_subj)
  Sigma_item <- diag(tau_item, nrow = p_item) %*% R_item %*% diag(tau_item, nrow = p_item)
  dimnames(Sigma_subj) <- list(colnames(design$Z_subj_cells), colnames(design$Z_subj_cells))
  dimnames(Sigma_item) <- list(colnames(design$Z_item_cells), colnames(design$Z_item_cells))

  L_subj <- safe_chol_lower(Sigma_subj)
  L_item <- safe_chol_lower(Sigma_item)

  if (design$has_testlet) {
    p_testlet <- ncol(design$Z_testlet_cells)
    testlet_re_map <- build_effect_map(design$testlet_rhs, design$cells, design$Z_testlet_cells)
    if (is.null(testlet_prob_range) && is.null(testlet_sd)) {
      testlet_sd <- 0.5 * unname(tau_item[1L])
    }
    tau_testlet <- resolve_re_sds(
      prob_range = testlet_prob_range,
      direct_sd = testlet_sd,
      n_re = p_testlet,
      slope_sd_ratio = slope_sd_ratio,
      chance = chance,
      re_names = colnames(design$Z_testlet_cells),
      label = "testlet",
      re_map = testlet_re_map
    )
    corr_testlet_spec <- if (is.list(corr_structure) && !is.null(corr_structure$testlet)) {
      corr_structure$testlet
    } else {
      corr_structure
    }
    R_testlet <- build_corr_matrix(
      p_testlet, corr_testlet_spec, colnames(design$Z_testlet_cells), "testlet",
      re_map = testlet_re_map
    )
    Sigma_testlet <- diag(tau_testlet, nrow = p_testlet) %*% R_testlet %*%
      diag(tau_testlet, nrow = p_testlet)
    dimnames(Sigma_testlet) <- list(
      colnames(design$Z_testlet_cells), colnames(design$Z_testlet_cells)
    )
    L_testlet <- safe_chol_lower(Sigma_testlet)
  } else {
    tau_testlet <- numeric(0)
    R_testlet <- NULL
    Sigma_testlet <- NULL
    L_testlet <- NULL
  }

  # Cell-specific random-effect total SDs along subject and item(+testlet) axes
  var_subj_cell <- rowSums((design$Z_subj_cells %*% Sigma_subj) * design$Z_subj_cells)
  var_item_cell <- rowSums((design$Z_item_cells %*% Sigma_item) * design$Z_item_cells)
  if (design$has_testlet) {
    var_testlet_cell <- rowSums(
      (design$Z_testlet_cells %*% Sigma_testlet) * design$Z_testlet_cells
    )
  } else {
    var_testlet_cell <- rep(0, design$n_cells)
  }
  var_testlet_cell <- var_testlet_cell + participant_testlet_sd^2
  sd_subj_cell <- sqrt(pmax(var_subj_cell, 0))
  sd_item_tot_cell <- sqrt(pmax(var_item_cell + var_testlet_cell, 0))

  # Integrate supplied coefficients or invert the target cell probabilities.
  # Independent normal participant, item, and testlet effects sum to N(0, sd_total^2) in each cell.
  if (!is.numeric(n_quad) || length(n_quad) != 1L || !is.finite(n_quad) ||
      n_quad < 1 || n_quad != floor(n_quad)) {
    cli::cli_abort("{.arg n_quad} must be a positive integer.")
  }
  sd_total <- sqrt(sd_subj_cell^2 + sd_item_tot_cell^2)
  X_cells <- design$X_cells

  if (invert) {
    # Analytical starting point using logistic-normal attenuation approximation
    c_att <- (16 * sqrt(3)) / (15 * pi)
    eta_naive_mafc <- mafc_qlogis(target_probs, chance = chance)
    eta_init <- eta_naive_mafc * sqrt(1 + (c_att^2) * (var_subj_cell + var_item_cell + var_testlet_cell))
    beta_init <- as.numeric(qr.solve(X_cells, eta_init))
  }

  eval_marginal <- function(beta_vec) {
    mu_cell <- as.numeric(X_cells %*% beta_vec)
    # Vectorized across cells (M x Q)
    linpred <- outer(mu_cell, rep.int(1, length(quad1d$weights))) +
      outer(sd_total, quad1d$nodes)
    p_inner <- stats::plogis(linpred)
    probs <- chance + (1 - chance) * as.numeric(p_inner %*% quad1d$weights)
    probs - target_probs
  }

  eval_jacobian <- function(beta_vec) {
    mu_cell <- as.numeric(X_cells %*% beta_vec)
    linpred <- outer(mu_cell, rep.int(1, length(quad1d$weights))) +
      outer(sd_total, quad1d$nodes)
    p_inner <- stats::plogis(linpred)
    deriv_inner <- (1 - chance) * p_inner * (1 - p_inner)
    d_mu <- as.numeric(deriv_inner %*% quad1d$weights)
    X_cells * d_mu
  }

  requested_nodes <- n_quad
  repeat {
    quad1d <- gh_quad_1d(n_quad)
    if (invert) {
      sol <- nleqslv::nleqslv(beta_init, eval_marginal, jac = eval_jacobian,
        method = "Newton", control = list(ftol = 1e-13, xtol = 1e-13, maxit = 200L))
      max_err <- max(abs(sol$fvec))
      if (!is.finite(max_err) || max_err > 1e-7) {
        cli::cli_abort("Marginal inversion failed (maximum solver residual {signif(max_err, 4)}). Check the target probabilities and SDs.")
      }
      beta <- sol$x
    } else {
      beta <- beta_input
    }
    mu <- drop(X_cells %*% beta)
    reference <- vapply(seq_along(mu), function(i) {
      stats::integrate(function(z) mafc_plogis(mu[i] + sd_total[i] * z, chance) *
        stats::dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
    }, numeric(1))
    reported <- drop(mafc_plogis(mu + outer(sd_total, quad1d$nodes), chance) %*% quad1d$weights)
    if (!invert) {
      if (any(reference <= chance | reference >= 1))
        cli::cli_abort("Supplied coefficients imply probabilities at the numerical boundary. Check the scale of {.arg beta}.")
      target_probs <- stats::setNames(reference, design$cells$cell_name)
      eta_naive_mafc <- mafc_qlogis(target_probs, chance = chance)
    }
    integration_error <- max(abs(reference - target_probs), abs(reported - reference))
    if (integration_error <= 1e-10) break
    if (n_quad >= 256L) {
      if (integration_error <= 1e-7) break
      cli::cli_abort("Quadrature differs from adaptive integration by {signif(integration_error, 4)} at {n_quad} nodes. Increase {.arg n_quad} or review the random-effect scales.")
    }
    if (invert) beta_init <- beta
    n_quad <- min(256L, 2L * n_quad)
  }

  beta <- stats::setNames(beta, colnames(X_cells))
  beta_naive_mafc <- stats::setNames(
    as.numeric(qr.solve(X_cells, eta_naive_mafc)),
    colnames(X_cells)
  )
  beta_naive_logit <- stats::setNames(
    as.numeric(qr.solve(X_cells, stats::qlogis(target_probs))),
    colnames(X_cells)
  )
  mu_cells <- stats::setNames(as.numeric(X_cells %*% beta), design$cells$cell_name)
  achieved_probs <- stats::setNames(reference, design$cells$cell_name)

  dgp_obj <- structure(
    list(
      design = design,
      target_cell_probs = target_probs,
      trial_process = trial_process,
      achieved_cell_probs = achieved_probs,
      chance = chance,
      beta = beta,
      beta_naive_mafc = beta_naive_mafc,
      beta_naive_logit = beta_naive_logit,
      mu_cells = mu_cells,
      tau_subj = tau_subj,
      tau_item = tau_item,
      tau_testlet = tau_testlet,
      participant_testlet_sd = participant_testlet_sd,
      R_subj = R_subj,
      R_item = R_item,
      R_testlet = R_testlet,
      Sigma_subj = Sigma_subj,
      Sigma_item = Sigma_item,
      Sigma_testlet = Sigma_testlet,
      L_subj = L_subj,
      L_item = L_item,
      L_testlet = L_testlet,
      slope_sd_ratio = slope_sd_ratio,
      corr_structure = corr_structure,
      subj_prob_range = subj_prob_range,
      item_prob_range = item_prob_range,
      n_quad = as.integer(n_quad),
      solver_info = list(
        requested_nodes = requested_nodes,
        integration_error = integration_error,
        iterations = if (invert) sol$iter else 0L,
        max_abs_residual = if (invert) max_err else NA_real_,
        termcd = if (invert) sol$termcd else NA_integer_,
        message = if (invert) sol$message else "Integrated supplied conditional coefficients."
      )
    ),
    class = "glmmplanr_dgp"
  )

  dgp_obj$prior_check <- compute_prior_predictive_check(
    dgp_obj, n_draws = check_nsim, seed = seed
  )
  dgp_obj
}

align_cell_probs <- function(design, cell_probs, chance) {
  M <- design$n_cells
  if (!is.numeric(cell_probs) || length(cell_probs) != M || anyNA(cell_probs)) {
    cli::cli_abort(
      "{.arg cell_probs} must be a numeric vector of length {M} matching the design cells: {.val {design$cells$cell_name}}."
    )
  }
  if (any(cell_probs <= chance) || any(cell_probs >= 1)) {
    hints <- c(
      "All {.arg cell_probs} must strictly exceed {.arg chance} ({round(chance, 4)}) and be < 1."
    )
    if (any(cell_probs > 1)) {
      hints <- c(hints, "i" = "Enter probabilities on the 0-1 scale (e.g., {.code 0.60} for 60%), not percentages.")
    }
    if (chance > 0 && any(cell_probs <= chance)) {
      hints <- c(
        hints,
        "i" = "With {.arg chance} = {round(chance, 4)}, every expected cell probability must exceed the guessing floor. For yes/no judgments or multiple-choice tasks analyzed with standard {.code lme4::glmer(..., family = binomial())}, set {.code chance = 0}."
      )
    }
    cli::cli_abort(hints)
  }

  align_named_cell_vector(design, cell_probs, arg = "cell_probs", require_nonzero = FALSE)
}

resolve_single_re_name <- function(nm, re_names, re_map, arg_desc) {
  nm_t <- trimws(nm)
  if (nm_t %in% re_names) return(nm_t)
  if (!is.null(re_map)) {
    if (nm_t %in% names(re_map)) {
      cols <- re_map[[nm_t]]
      if (length(cols) == 1L) return(cols[1L])
      cli::cli_abort(
        "Random-effect term {.val {nm}} in {arg_desc} spans {length(cols)} columns ({.val {cols}}); name each column explicitly."
      )
    }
    if (grepl(":", nm_t, fixed = TRUE)) {
      parts <- sort(trimws(strsplit(nm_t, ":", fixed = TRUE)[[1L]]))
      for (cand in names(re_map)) {
        if (grepl(":", cand, fixed = TRUE) &&
            identical(sort(trimws(strsplit(cand, ":", fixed = TRUE)[[1L]])), parts)) {
          cols <- re_map[[cand]]
          if (length(cols) == 1L) return(cols[1L])
          cli::cli_abort(
            "Random-effect term {.val {nm}} in {arg_desc} spans {length(cols)} columns ({.val {cols}}); name each column explicitly."
          )
        }
      }
    }
  }
  cli::cli_abort(c(
    "Unknown random-effect name {.val {nm}} in {arg_desc}.",
    "i" = "Expected random-effect terms: {.val {re_names}}"
  ))
}

align_re_named_vector <- function(vec, target_names, re_map, arg_desc) {
  nms <- names(vec)
  if (is.null(nms)) return(as.numeric(vec))
  if (any(is.na(nms) | !nzchar(trimws(nms)))) {
    cli::cli_abort(
      "Named {arg_desc} must name every element (or leave all elements unnamed in {.val {target_names}} order)."
    )
  }
  resolved <- vapply(
    nms,
    resolve_single_re_name,
    character(1L),
    re_names = target_names,
    re_map = re_map,
    arg_desc = arg_desc,
    USE.NAMES = FALSE
  )
  if (anyDuplicated(resolved) || !setequal(resolved, target_names)) {
    cli::cli_abort(c(
      "Names of {arg_desc} must match {.val {target_names}} without duplicates.",
      "x" = "Provided: {.val {nms}}"
    ))
  }
  idx <- match(target_names, resolved)
  as.numeric(vec[idx])
}

resolve_re_sds <- function(
  prob_range,
  direct_sd,
  n_re,
  slope_sd_ratio,
  chance,
  re_names,
  label,
  re_map = NULL
) {
  arg_desc <- sprintf("`%s_sd`", label)
  if (!is.null(direct_sd)) {
    if (!is.numeric(direct_sd) || !is.null(dim(direct_sd)) ||
        any(!is.finite(direct_sd)) || any(direct_sd < 0)) {
      cli::cli_abort("{.arg {label}_sd} must contain non-negative numeric SD values.")
    }
    if (length(direct_sd) == 1L) {
      nms1 <- names(direct_sd)
      if (!is.null(nms1)) {
        if (is.na(nms1[1L]) || !nzchar(trimws(nms1[1L])) ||
            !identical(resolve_single_re_name(nms1[1L], re_names, re_map, arg_desc), "(Intercept)")) {
          cli::cli_abort(
            "A length-1 {.arg {label}_sd} specifies the random intercept SD ({.val (Intercept)}); supply all {n_re} random-effect SDs ({.val {re_names}}) to set slopes directly."
          )
        }
      }
      tau0 <- unname(as.numeric(direct_sd))
      tau <- build_tau_from_ratio(tau0, n_re, slope_sd_ratio, re_names = re_names, re_map = re_map)
    } else if (length(direct_sd) == n_re) {
      tau <- align_re_named_vector(direct_sd, re_names, re_map, arg_desc)
    } else {
      cli::cli_abort(
        "{.arg {label}_sd} must have length 1 (intercept SD) or {n_re} (all RE terms: {.val {re_names}})."
      )
    }
  } else if (!is.null(prob_range)) {
    tau0 <- prob_range_to_sd(prob_range, chance = chance)
    tau <- build_tau_from_ratio(tau0, n_re, slope_sd_ratio, re_names = re_names, re_map = re_map)
  } else {
    cli::cli_abort(
      "Supply either {.arg {label}_prob_range} or {.arg {label}_sd} to define {label} random-effect variability."
    )
  }
  stats::setNames(tau, re_names)
}

build_tau_from_ratio <- function(tau0, n_re, slope_sd_ratio, re_names = NULL, re_map = NULL) {
  if (n_re == 1L) return(as.numeric(tau0))
  if (!is.numeric(slope_sd_ratio) || !is.null(dim(slope_sd_ratio)) ||
      any(!is.finite(slope_sd_ratio)) || any(slope_sd_ratio < 0)) {
    cli::cli_abort("{.arg slope_sd_ratio} must be non-negative numeric.")
  }
  if (length(slope_sd_ratio) == 1L) {
    nms_r <- names(slope_sd_ratio)
    if (!is.null(nms_r) && n_re > 2L) {
      cli::cli_abort(
        "Named {.arg slope_sd_ratio} must supply all {n_re - 1L} slope ratios ({.val {re_names[-1L]}}) or be an unnamed scalar."
      )
    }
    if (!is.null(nms_r) && n_re == 2L && !is.null(re_names)) {
      slope_sd_ratio <- align_re_named_vector(
        slope_sd_ratio, re_names[-1L], re_map, "`slope_sd_ratio`"
      )
    }
    c(tau0, rep(tau0 * unname(as.numeric(slope_sd_ratio)), n_re - 1L))
  } else if (length(slope_sd_ratio) == n_re - 1L) {
    ratios <- if (!is.null(re_names)) {
      align_re_named_vector(slope_sd_ratio, re_names[-1L], re_map, "`slope_sd_ratio`")
    } else {
      as.numeric(slope_sd_ratio)
    }
    c(tau0, tau0 * ratios)
  } else {
    cli::cli_abort(
      "{.arg slope_sd_ratio} must have length 1 or {n_re - 1L} (matching the number of random slopes)."
    )
  }
}

build_corr_matrix <- function(n_re, corr_spec, re_names, label, re_map = NULL) {
  if (n_re == 1L) {
    if (is.matrix(corr_spec)) {
      if (!all(dim(corr_spec) == c(1L, 1L)) || !is.numeric(corr_spec) ||
          !is.finite(corr_spec[1L, 1L]) || abs(corr_spec[1L, 1L] - 1.0) > 1e-8) {
        cli::cli_abort("Correlation matrix for {label} must be 1 x 1 with unit diagonal.")
      }
      rn1 <- rownames(corr_spec)
      cn1 <- colnames(corr_spec)
      if (!is.null(rn1)) align_re_named_vector(stats::setNames(1.0, rn1), re_names, re_map, sprintf("correlation matrix rownames for `%s`", label))
      if (!is.null(cn1)) align_re_named_vector(stats::setNames(1.0, cn1), re_names, re_map, sprintf("correlation matrix colnames for `%s`", label))
    }
    R <- matrix(1, nrow = 1L, ncol = 1L, dimnames = list(re_names, re_names))
    return(R)
  }
  if (identical(corr_spec, "zero") || identical(corr_spec, 0)) {
    R <- diag(1, nrow = n_re)
  } else if (is.numeric(corr_spec) && length(corr_spec) == 1L && !is.matrix(corr_spec)) {
    rho <- as.numeric(corr_spec)
    min_rho <- -1 / (n_re - 1L) + 1e-6
    if (is.na(rho) || rho <= min_rho || rho >= 1) {
      cli::cli_abort(
        "Equicorrelation {.arg corr_structure} ({rho}) for {label} ({n_re} RE terms) must lie strictly in ({round(min_rho, 3)}, 1) for positive definiteness."
      )
    }
    R <- matrix(rho, nrow = n_re, ncol = n_re)
    diag(R) <- 1
  } else if (is.matrix(corr_spec)) {
    if (!is.numeric(corr_spec) || !all(dim(corr_spec) == c(n_re, n_re)) || any(!is.finite(corr_spec))) {
      cli::cli_abort(
        "Correlation matrix for {label} must be a finite numeric {n_re} x {n_re} matrix."
      )
    }
    R <- corr_spec
    rn <- rownames(R)
    cn <- colnames(R)
    if (!is.null(rn) || !is.null(cn)) {
      res_r <- if (!is.null(rn)) {
        if (any(is.na(rn) | !nzchar(trimws(rn)))) {
          cli::cli_abort("Row names of correlation matrix for {label} cannot be partial or empty.")
        }
        vapply(rn, resolve_single_re_name, character(1L),
               re_names = re_names, re_map = re_map,
               arg_desc = sprintf("correlation matrix for `%s`", label), USE.NAMES = FALSE)
      } else {
        NULL
      }
      res_c <- if (!is.null(cn)) {
        if (any(is.na(cn) | !nzchar(trimws(cn)))) {
          cli::cli_abort("Column names of correlation matrix for {label} cannot be partial or empty.")
        }
        vapply(cn, resolve_single_re_name, character(1L),
               re_names = re_names, re_map = re_map,
               arg_desc = sprintf("correlation matrix for `%s`", label), USE.NAMES = FALSE)
      } else {
        NULL
      }
      active_res <- if (!is.null(res_r)) res_r else res_c
      if (!is.null(res_r) && !is.null(res_c) && !identical(res_r, res_c)) {
        cli::cli_abort(
          "Row and column names of correlation matrix for {label} must list the same random-effect terms in the same order."
        )
      }
      if (anyDuplicated(active_res) || !setequal(active_res, re_names)) {
        cli::cli_abort(
          "Dimension names of correlation matrix for {label} must match {.val {re_names}} without duplicates."
        )
      }
      idx <- match(re_names, active_res)
      R <- R[idx, idx, drop = FALSE]
    }
    if (max(abs(R - t(R))) > 1e-8 || max(abs(diag(R) - 1)) > 1e-8) {
      cli::cli_abort("Correlation matrix for {label} must be symmetric with unit diagonal.")
    }
    ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 1e-8) {
      cli::cli_abort("Correlation matrix for {label} must be strictly positive definite.")
    }
  } else {
    cli::cli_abort(
      "Unsupported {.arg corr_structure} for {label}; use a scalar rho, {.val zero}, or a correlation matrix."
    )
  }
  dimnames(R) <- list(re_names, re_names)
  R
}

safe_chol_lower <- function(Sigma) {
  p <- nrow(Sigma)
  if (all(Sigma == 0)) {
    return(matrix(0, nrow = p, ncol = p, dimnames = dimnames(Sigma)))
  }
  # Handle semi-definite zero-variance slopes cleanly via pivoted Cholesky
  ch <- suppressWarnings(chol(Sigma, pivot = TRUE))
  piv <- attr(ch, "pivot")
  rnk <- attr(ch, "rank")
  if (rnk < p) {
    ch[(rnk + 1L):p, ] <- 0
  }
  inv_piv <- order(piv)
  U <- ch[, inv_piv, drop = FALSE]
  L_out <- t(U)
  dimnames(L_out) <- dimnames(Sigma)
  L_out
}

#' Prior-Predictive Sanity Check of Calibrated DGP
#' @noRd
compute_prior_predictive_check <- function(dgp, n_draws = 4000L, seed = 1L) {
  streams <- make_lecuyer_streams(seed, 1L)
  with_rng_stream(streams[[1L]], {
    des <- dgp$design
    p_s <- ncol(des$Z_subj_cells)
    p_i <- ncol(des$Z_item_cells)
    u_s <- matrix(stats::rnorm(n_draws * p_s), nrow = n_draws, ncol = p_s) %*% t(dgp$L_subj)
    u_i <- matrix(stats::rnorm(n_draws * p_i), nrow = n_draws, ncol = p_i) %*% t(dgp$L_item)
    if (des$has_testlet) {
      p_t <- ncol(des$Z_testlet_cells)
      u_t <- matrix(stats::rnorm(n_draws * p_t), nrow = n_draws, ncol = p_t) %*% t(dgp$L_testlet)
    }

    local_effect <- draw_testlet_intercepts(dgp, n_draws)
    cell_summary <- lapply(seq_len(des$n_cells), function(c_idx) {
      zs <- des$Z_subj_cells[c_idx, ]
      zi <- des$Z_item_cells[c_idx, ]
      eta_draw <- dgp$mu_cells[c_idx] + as.numeric(u_s %*% zs) + as.numeric(u_i %*% zi)
      if (des$has_testlet) {
        zt <- des$Z_testlet_cells[c_idx, ]
        eta_draw <- eta_draw + as.numeric(u_t %*% zt)
      }
      prob_draw <- mafc_plogis(eta_draw + local_effect, chance = dgp$chance)
      data.frame(
        cell = des$cells$cell_name[c_idx],
        target_prob = unname(dgp$target_cell_probs[c_idx]),
        quad_prob = unname(dgp$achieved_cell_probs[c_idx]),
        mc_mean_prob = mean(prob_draw),
        q025_prob = unname(stats::quantile(prob_draw, 0.025)),
        q500_prob = unname(stats::quantile(prob_draw, 0.500)),
        q975_prob = unname(stats::quantile(prob_draw, 0.975)),
        near_floor_pct = mean(prob_draw < (dgp$chance + 0.03)) * 100,
        near_ceil_pct = mean(prob_draw > 0.97) * 100,
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, cell_summary)
  })
}

#' Check the Response Probabilities Implied by a Calibrated Model
#'
#' Compare the intended and implied average probabilities in each condition.
#' Inspect the corresponding conditional coefficients and how much they
#' differ from converting the probabilities directly to logits. Use the
#' plot to see how response probabilities vary across participants and items.
#' The draws vary the random effects at fixed model parameters. Their
#' quantiles describe heterogeneity, not uncertainty about the mean.
#' For a model calibrated with [trial_process()], these checks describe
#' attentive responses on the first trial. See [trial_process()] for a
#' contrast averaged over the schedule.
#'
#' @param dgp A `"glmmplanr_dgp"` object (or `"glmmplanr_spec"` / `"glmmplanr_result"`).
#' @param plot Logical; if `TRUE` (default), includes a plot showing
#'   cell-level probability distributions and guessing floor.
#' @param n_draws Number of Monte Carlo draws per cell for density plotting
#'   (default `3000L`).
#' @param seed Integer seed for the plot draws. Use `NULL` to draw a master seed
#'   from the caller's random stream. Ignored when `plot = FALSE`.
#' @param object A calibrated model from [calibrate_dgp()].
#' @param x A calibrated model or a saved result from `check_dgp()`.
#' @param ... For `plot(dgp)`, optional plot arguments to `check_dgp()`, including
#'   `n_draws`, `seed`, and `show_annotations`. Reserved for other methods.
#' @inheritParams plot.glmmplanr_result
#' @return A visible S3 list of class `glmmplanr_dgp_check` with the data frames
#'   `coefficients`, `cell_diagnostics`, `marginal_effects`, and `plot` (a ggplot
#'   or `NULL`). `marginal_effects` gives each non-intercept model-matrix
#'   contrast of the integrated cell probabilities in percentage points, using
#'   the design coding. With two binary factors coded -0.5/+0.5 the interaction
#'   is the full difference in differences.
#'   Its print method displays the tables and, interactively, the plot.
#'   In `cell_diagnostics`, `quad_prob` averages over the random effects and
#'   `conditional_prob` gives the response probability with all random effects
#'   set to zero. Both include the specified guessing floor.
#'   The plot uses [ggplot2::theme_bw()]. The dashed line marks the target
#'   marginal probability. A dotted line marks a positive guessing floor.
#'   `summary(dgp)` returns the diagnostic tables without drawing new values.
#'   `plot(dgp)` returns the prior-predictive plot. `plot(check)` retrieves
#'   the figure already stored in a diagnostic created with `plot = TRUE`.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' diagnostics <- check_dgp(dgp, plot = FALSE)
#' diagnostics$cell_diagnostics[c("cell", "quad_prob", "conditional_prob")]
#' # Compare quad_prob with .60 and .70. The conditional column sets
#' # participant and item effects to zero, so its values can differ.
#' plot(dgp, n_draws = 100L)
#' @export
check_dgp <- function(dgp, plot = TRUE, n_draws = 3000L, seed = 42L,
                      show_annotations = FALSE) {
  if (isTRUE(plot) && uses_box_muller()) {
    if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
    return(isolated_seeded_call("check_dgp", environment(), match.call()))
  }
  if (inherits(dgp, "glmmplanr_result")) dgp <- dgp$spec$dgp
  if (inherits(dgp, "glmmplanr_spec")) dgp <- dgp$dgp
  if (!inherits(dgp, "glmmplanr_dgp")) {
    cli::cli_abort("{.arg dgp} must be a {.cls glmmplanr_dgp}, {.cls glmmplanr_spec}, or {.cls glmmplanr_result} object.")
  }

  coef_df <- data.frame(
    term = names(dgp$beta),
    calibrated_beta = unname(dgp$beta),
    naive_mafc_beta = unname(dgp$beta_naive_mafc),
    naive_std_logit = unname(dgp$beta_naive_logit),
    attenuation_ratio = ifelse(
      abs(dgp$beta_naive_mafc) > 1e-8,
      unname(dgp$beta / dgp$beta_naive_mafc),
      NA_real_
    ),
    stringsAsFactors = FALSE
  )

  p_out <- NULL
  if (isTRUE(plot)) {
    streams <- make_lecuyer_streams(seed, 1L)
    draw_df <- with_rng_stream(streams[[1L]], {
      des <- dgp$design
      p_s <- ncol(des$Z_subj_cells)
      p_i <- ncol(des$Z_item_cells)
      u_s <- matrix(stats::rnorm(n_draws * p_s), nrow = n_draws, ncol = p_s) %*% t(dgp$L_subj)
      u_i <- matrix(stats::rnorm(n_draws * p_i), nrow = n_draws, ncol = p_i) %*% t(dgp$L_item)
      u_t <- if (des$has_testlet) {
        p_t <- ncol(des$Z_testlet_cells)
        matrix(stats::rnorm(n_draws * p_t), nrow = n_draws, ncol = p_t) %*% t(dgp$L_testlet)
      } else {
        NULL
      }
      local_effect <- draw_testlet_intercepts(dgp, n_draws)
      dfs <- lapply(seq_len(des$n_cells), function(c_idx) {
        eta <- dgp$mu_cells[c_idx] +
          as.numeric(u_s %*% des$Z_subj_cells[c_idx, ]) +
          as.numeric(u_i %*% des$Z_item_cells[c_idx, ])
        if (des$has_testlet) {
          eta <- eta + as.numeric(u_t %*% des$Z_testlet_cells[c_idx, ])
        }
        data.frame(
          cell = factor(des$cells$cell_name[c_idx], levels = des$cells$cell_name),
          prob = mafc_plogis(eta + local_effect, chance = dgp$chance),
          target = unname(dgp$target_cell_probs[c_idx])
        )
      })
      do.call(rbind, dfs)
    })

    targets_df <- data.frame(
      cell = factor(dgp$design$cells$cell_name, levels = dgp$design$cells$cell_name),
      target = unname(dgp$target_cell_probs)
    )

    p_out <- ggplot2::ggplot(draw_df, ggplot2::aes(x = .data$prob, fill = .data$cell)) +
      ggplot2::geom_density(alpha = 0.55, color = "#1f2937", linewidth = 0.4) +
      ggplot2::geom_vline(
        data = targets_df,
        ggplot2::aes(xintercept = .data$target),
        linetype = "dashed",
        linewidth = 0.7,
        color = "#111827"
      ) +
      ggplot2::facet_wrap(~ cell, ncol = 2L) +
      ggplot2::scale_fill_viridis_d(begin = .05, end = .9) +
      ggplot2::scale_x_continuous(limits = c(0, 1), labels = function(x) paste0(round(x * 100), "%")) +
      ggplot2::labs(
        title = "Prior-Predictive Trial Accuracy Distribution by Condition Cell",
        subtitle = sprintf(
          "Dashed line = target marginal accuracy | Lower guessing asymptote g = %.3f",
          dgp$chance
        ),
        x = "Response Probability P(Y = 1 | subj, item)",
        y = "Prior-Predictive Density"
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(legend.position = "none")

    if (dgp$chance > 0) {
      p_out <- p_out + ggplot2::geom_vline(
        xintercept = dgp$chance,
        linetype = "dotted",
        color = plot_colours$point,
        linewidth = 0.7
      )
    }
    p_out <- style_plot_annotations(p_out, show_annotations)
  }

  out <- list(
    coefficients = coef_df,
    marginal_effects = data.frame(term = coef_df$term[-1L],
      effects_pp = 100 * unname(qr.solve(dgp$design$X_cells,
        dgp_cell_probabilities(dgp, "marginal"))[-1L])),
    cell_diagnostics = data.frame(dgp$prior_check,
      conditional_prob = dgp_cell_probabilities(dgp, "conditional")),
    plot = p_out
  )
  class(out) <- "glmmplanr_dgp_check"
  out
}

#' @rdname check_dgp
#' @method summary glmmplanr_dgp
#' @export
summary.glmmplanr_dgp <- function(object, ...) {
  check_dgp(object, plot = FALSE)
}

#' @rdname check_dgp
#' @method plot glmmplanr_dgp
#' @export
plot.glmmplanr_dgp <- function(x, ...) {
  check_dgp(x, plot = TRUE, ...)$plot
}

#' @rdname check_dgp
#' @method plot glmmplanr_dgp_check
#' @export
plot.glmmplanr_dgp_check <- function(x, ...) {
  if (is.null(x$plot)) {
    cli::cli_abort("No figure was saved with this check. Use {.code plot(dgp)} on the calibrated model.")
  }
  x$plot
}

#' @rdname print.glmmplanr_design
#' @export
print.glmmplanr_dgp_check <- function(x, ...) {
  cli::cli_h2("glmmplanr DGP Calibration & Prior-Predictive Check")
  cli::cli_h3("Conditional Fixed-Effect Coefficients (Logit Scale)")
  cf <- x$coefficients
  cf[, -1L] <- lapply(cf[, -1L], round, 4)
  print(cf, row.names = FALSE)
  cli::cli_h3("Marginal and Conditional Cell Probabilities")
  cd <- x$cell_diagnostics
  cd[, -1L] <- lapply(cd[, -1L], round, 4)
  print(cd, row.names = FALSE)
  if (NROW(x$marginal_effects)) {
    cli::cli_h3("Design contrasts in population accuracy (percentage points)")
    print(x$marginal_effects, digits = 4, row.names = FALSE)
  }
  if (!is.null(x$plot) && interactive()) {
    print(x$plot)
  }
  invisible(x)
}

testlet_interaction_sd <- function(dgp) {
  if (is.null(dgp$participant_testlet_sd)) 0 else dgp$participant_testlet_sd
}

draw_testlet_intercepts <- function(dgp, n) {
  sd <- testlet_interaction_sd(dgp)
  if (sd == 0) 0 else stats::rnorm(n, sd = sd)
}

trial_testlet_effect <- function(dgp, ns, nt, sid, tid) {
  if (testlet_interaction_sd(dgp) == 0) return(0)
  draw_testlet_intercepts(dgp, ns * nt)[sid + (tid - 1L) * ns]
}

simulate_dgp_data <- function(dgp, schedule = NULL, n_subj = NULL, n_item = NULL) {
  if (!inherits(dgp, "glmmplanr_dgp")) {
    cli::cli_abort("{.arg dgp} must be a {.cls glmmplanr_dgp} object.")
  }
  des <- dgp$design
  if (is.null(schedule)) {
    if (is.null(n_subj) || is.null(n_item)) {
      cli::cli_abort("Supply either {.arg schedule} or both {.arg n_subj} and {.arg n_item}.")
    }
    schedule <- generate_design_schedule(des, n_subj = n_subj, n_item = n_item)
  } else {
    validate_schedule_for_design(schedule, des)
  }
  draw_dgp_trials(dgp, schedule)
}

validate_schedule_for_design <- function(schedule, des) {
  if (!is.list(schedule) || !is.data.frame(schedule$trials)) {
    cli::cli_abort("{.arg schedule} must be a schedule returned by {.fn generate_design_schedule}.")
  }
  tr <- schedule$trials
  req <- c("subj_id", "item_id", "cell_id")
  if (!all(req %in% names(tr))) {
    cli::cli_abort("{.code schedule$trials} must contain columns {.val {req}}.")
  }
  ns <- schedule$n_subj
  ni <- schedule$n_item
  if (!is.numeric(ns) || length(ns) != 1L || !is.finite(ns) || ns != floor(ns) || ns < 1L ||
      !is.numeric(ni) || length(ni) != 1L || !is.finite(ni) || ni != floor(ni) || ni < 1L) {
    cli::cli_abort("{.arg schedule} must contain positive integer {.field n_subj} and {.field n_item}.")
  }
  ns <- as.integer(ns)
  ni <- as.integer(ni)
  if (ns %% des$k_subj != 0L) {
    cli::cli_abort(
      "{.code schedule$n_subj} ({ns}) must be a multiple of {des$k_subj} for {.code dgp$design}."
    )
  }
  if (ni %% des$k_item != 0L) {
    cli::cli_abort(
      "{.code schedule$n_item} ({ni}) must be a multiple of {des$k_item} for {.code dgp$design}."
    )
  }
  if (!is.null(des$items_per_subject) && ni < as.integer(des$items_per_subject)) {
    cli::cli_abort(
      "{.code schedule$n_item} ({ni}) must be at least {.arg items_per_subject} ({des$items_per_subject})."
    )
  }
  sid <- tr$subj_id
  iid <- tr$item_id
  if (!is.numeric(sid) || any(!is.finite(sid)) || any(sid != floor(sid) | sid < 1L | sid > ns)) {
    cli::cli_abort("{.code schedule$trials$subj_id} must contain integer IDs in 1..{ns}.")
  }
  if (!is.numeric(iid) || any(!is.finite(iid)) || any(iid != floor(iid) | iid < 1L | iid > ni)) {
    cli::cli_abort("{.code schedule$trials$item_id} must contain integer IDs in 1..{ni}.")
  }
  sid <- as.integer(sid)
  iid <- as.integer(iid)
  if ("subj" %in% names(tr)) {
    if (is.factor(tr$subj) && !identical(levels(tr$subj), as.character(seq_len(ns)))) {
      cli::cli_abort("{.code schedule$trials$subj} factor levels must match {.code 1:{ns}}.")
    }
    if (anyNA(tr$subj) || any(as.character(tr$subj) != as.character(sid))) {
      cli::cli_abort("{.code schedule$trials$subj} disagrees with {.code schedule$trials$subj_id}.")
    }
  }
  if ("item" %in% names(tr)) {
    if (is.factor(tr$item) && !identical(levels(tr$item), as.character(seq_len(ni)))) {
      cli::cli_abort("{.code schedule$trials$item} factor levels must match {.code 1:{ni}}.")
    }
    if (anyNA(tr$item) || any(as.character(tr$item) != as.character(iid))) {
      cli::cli_abort("{.code schedule$trials$item} disagrees with {.code schedule$trials$item_id}.")
    }
  }
  if (!is.null(schedule$n_cells) && as.integer(schedule$n_cells) != des$n_cells) {
    cli::cli_abort(c(
      "{.arg schedule} has {schedule$n_cells} cell(s), whereas {.code dgp$design} has {des$n_cells} cell(s).",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  sched_has_t <- isTRUE(schedule$n_testlet > 0L) || ("testlet_id" %in% names(tr))
  if (!identical(sched_has_t, isTRUE(des$has_testlet))) {
    cli::cli_abort(c(
      "Testlet nesting of {.arg schedule} does not match {.code dgp$design}.",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if (isTRUE(des$has_testlet)) {
    if (!("testlet_id" %in% names(tr)) || is.null(schedule$n_testlet) || schedule$n_testlet < 1L) {
      cli::cli_abort("{.arg schedule} is missing required testlet assignments for {.code dgp$design}.")
    }
    if (!is.null(schedule$testlet_size) && as.integer(schedule$testlet_size) != des$testlet_size) {
      cli::cli_abort("{.arg schedule} testlet size ({schedule$testlet_size}) does not match {.code dgp$design} ({des$testlet_size}).")
    }
    exp_nt <- ni %/% des$testlet_size
    if (as.integer(schedule$n_testlet) != exp_nt) {
      cli::cli_abort("{.code schedule$n_testlet} ({schedule$n_testlet}) does not match {exp_nt} for {ni} items of testlet size {des$testlet_size}.")
    }
    tid <- tr$testlet_id
    exp_tid <- ((iid - 1L) %/% des$testlet_size) + 1L
    if (!is.numeric(tid) || any(!is.finite(tid)) || any(tid != floor(tid) | as.integer(tid) != exp_tid)) {
      cli::cli_abort("{.code schedule$trials$testlet_id} disagrees with scheduled item-to-testlet nesting.")
    }
    if ("testlet" %in% names(tr)) {
      if (anyNA(tr$testlet) || any(as.character(tr$testlet) != as.character(exp_tid))) {
        cli::cli_abort("{.code schedule$trials$testlet} disagrees with {.code schedule$trials$testlet_id}.")
      }
    }
  }
  if (!is.null(schedule$factor_names) &&
      !identical(as.character(schedule$factor_names), as.character(des$factor_names))) {
    cli::cli_abort(c(
      "Experimental factors in {.arg schedule} ({.val {schedule$factor_names}}) do not match {.code dgp$design} ({.val {des$factor_names}}).",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if (!is.null(schedule$allocation) && !identical(as.character(schedule$allocation), as.character(des$allocation))) {
    cli::cli_abort(c(
      "Allocation mode of {.arg schedule} ({.val {schedule$allocation}}) does not match {.code dgp$design} ({.val {des$allocation}}).",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if (!is.null(schedule$between_subj) &&
      !identical(as.character(schedule$between_subj), as.character(des$between_subj))) {
    cli::cli_abort(c(
      "{.arg between_subj} factors in {.arg schedule} ({.val {schedule$between_subj}}) do not match {.code dgp$design} ({.val {des$between_subj}}).",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if (!is.null(schedule$between_item) &&
      !identical(as.character(schedule$between_item), as.character(des$between_item))) {
    cli::cli_abort(c(
      "{.arg between_item} factors in {.arg schedule} ({.val {schedule$between_item}}) do not match {.code dgp$design} ({.val {des$between_item}}).",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if ("items_per_subject" %in% names(schedule)) {
    sched_ips <- if (is.null(schedule$items_per_subject)) as.integer(ni) else as.integer(schedule$items_per_subject)
    des_ips <- if (is.null(des$items_per_subject)) as.integer(ni) else as.integer(des$items_per_subject)
    if (!identical(sched_ips, des_ips)) {
      cli::cli_abort(c(
        "{.arg items_per_subject} in {.arg schedule} ({.val {schedule$items_per_subject}}) does not match {.code dgp$design} ({.val {des$items_per_subject}}).",
        "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
      ))
    }
  }
  exp_n_tr <- compute_scheduled_trials(des, as.integer(ns), as.integer(ni))
  if (nrow(tr) != exp_n_tr) {
    cli::cli_abort(c(
      "{.arg schedule} has {nrow(tr)} scheduled trial(s), whereas {.code dgp$design} at ({ns}, {ni}) schedules {exp_n_tr} trial(s).",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if (!is.null(schedule$cells) && is.data.frame(schedule$cells) && ("cell_name" %in% names(schedule$cells))) {
    sched_cells <- as.character(schedule$cells$cell_name)
    dgp_cells <- as.character(des$cells$cell_name)
    if (!identical(sched_cells, dgp_cells)) {
      cli::cli_abort(c(
        "Cell ordering/definitions in {.arg schedule} ({.val {sched_cells}}) do not match {.code dgp$design} ({.val {dgp_cells}}).",
        "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule} so cell IDs and factor contrasts align."
      ))
    }
  }
  cid <- tr$cell_id
  if (!is.numeric(cid) || any(!is.finite(cid)) || any(cid != floor(cid) | cid < 1L | cid > des$n_cells)) {
    cli::cli_abort("{.code schedule$trials$cell_id} must contain integer IDs in 1..{des$n_cells}.")
  }
  cid <- as.integer(cid)
  missing_fn <- setdiff(des$factor_names, names(tr))
  if (length(missing_fn) > 0L) {
    cli::cli_abort(c(
      "{.code schedule$trials} is missing factor column(s) required by {.code dgp$design}: {.val {missing_fn}}.",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  extra_fn <- setdiff(
    names(tr),
    c("subj", "item", "testlet", "subj_id", "item_id", "testlet_id", "list_id", "cell_id", "trial_id", "trial_position", "block_id", "first_look", "schedule_id", "y", des$factor_names)
  )
  if (length(des$factor_names) == 0L && length(extra_fn) > 0L) {
    cli::cli_abort(c(
      "{.code schedule$trials} contains factor column(s) ({.val {extra_fn}}) absent from intercept-only {.code dgp$design}.",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  for (fn in des$factor_names) {
    col_v <- tr[[fn]]
    if (is.factor(col_v) && !identical(levels(col_v), des$factors[[fn]])) {
      cli::cli_abort(c(
        "Factor {.field {fn}} in {.arg schedule} has levels {.val {levels(col_v)}}, whereas {.code dgp$design} expects {.val {des$factors[[fn]]}}.",
        "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule} so cell IDs and factor contrasts align."
      ))
    }
    expected_v <- as.character(des$cells[[fn]][cid])
    actual_v <- as.character(col_v)
    if (anyNA(actual_v) || any(actual_v != expected_v)) {
      cli::cli_abort(c(
        "Cell-to-condition mapping in {.arg schedule} disagrees with {.code dgp$design} for factor {.field {fn}}.",
        "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
      ))
    }
  }
  # Structural allocation checks on trials (catches stripped or mutated schedules)
  triple_keys <- paste(sid, iid, cid)
  if (anyDuplicated(triple_keys) > 0L) {
    cli::cli_abort(c(
      "{.arg schedule} repeats the same experimental condition ({.field cell_id}) within a subject-item pair.",
      "i" = "Each scheduled subject-item pair must present distinct conditions from {.code dgp$design}."
    ))
  }
  pair_keys <- paste(sid, iid)
  if (des$allocation != "crossed" && anyDuplicated(pair_keys) > 0L) {
    cli::cli_abort(c(
      "{.arg schedule} repeats subject-item pairs, which is incompatible with {.code allocation = '{des$allocation}'} in {.code dgp$design}.",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  pair_tab <- table(pair_keys)
  if (any(pair_tab != des$trials_per_pair)) {
    cli::cli_abort(c(
      "{.arg schedule} does not present all {des$trials_per_pair} distinct within-pair condition(s) required by {.code dgp$design}.",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  eff_m <- if (is.null(des$items_per_subject) || as.integer(des$items_per_subject) == ni) {
    ni
  } else {
    as.integer(des$items_per_subject)
  }
  items_by_s <- split(iid, factor(sid, levels = seq_len(ns)))
  if (any(vapply(items_by_s, function(v) length(unique(v)) != eff_m, logical(1L)))) {
    cli::cli_abort(c(
      "{.arg schedule} does not assign exactly {eff_m} distinct item(s) to every subject in 1..{ns}.",
      "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
    ))
  }
  if (isTRUE(des$has_testlet) && eff_m < ni) {
    t_by_s <- split(as.integer(tr$testlet_id), factor(sid, levels = seq_len(ns)))
    expected_rows_per_t <- des$testlet_size * des$trials_per_pair
    if (any(vapply(t_by_s, function(tv) any(table(tv) != expected_rows_per_t), logical(1L)))) {
      cli::cli_abort(c(
        "{.arg schedule} splits testlets across subjects rather than presenting whole testlets of size {des$testlet_size}.",
        "i" = "Generate {.arg schedule} from {.code dgp$design} via {.fn generate_design_schedule}."
      ))
    }
  }
  for (fn in des$between_subj) {
    by_s <- split(as.character(tr[[fn]]), sid)
    if (any(vapply(by_s, function(v) length(unique(v)) > 1L, logical(1L)))) {
      cli::cli_abort(
        "Factor {.field {fn}} varies within subjects in {.arg schedule}, contradicting {.arg between_subj} in {.code dgp$design}."
      )
    }
  }
  for (fn in des$between_item) {
    by_i <- split(as.character(tr[[fn]]), iid)
    if (any(vapply(by_i, function(v) length(unique(v)) > 1L, logical(1L)))) {
      cli::cli_abort(
        "Factor {.field {fn}} varies within items in {.arg schedule}, contradicting {.arg between_item} in {.code dgp$design}."
      )
    }
  }
  if (eff_m == ni) {
    for (fn in des$within_subj) {
      lv_expected <- des$factors[[fn]]
      n_lv <- length(lv_expected)
      by_s <- split(factor(as.character(tr[[fn]]), levels = lv_expected), factor(sid, levels = seq_len(ns)))
      if (any(vapply(by_s, function(v) any(tabulate(v, nbins = n_lv) == 0L), logical(1L)))) {
        cli::cli_abort(
          "Factor {.field {fn}} is between-subject in {.arg schedule}, contradicting within-subject allocation ({.code '{des$allocation}'}) in {.code dgp$design}."
        )
      }
      if (any(vapply(by_s, function(v) length(unique(tabulate(v, nbins = n_lv))) > 1L, logical(1L)))) {
        cli::cli_abort(
          "Factor {.field {fn}} is unbalanced within subjects in {.arg schedule}, contradicting {.code allocation = '{des$allocation}'} in {.code dgp$design}."
        )
      }
    }
    for (fn in des$within_item) {
      lv_expected <- des$factors[[fn]]
      n_lv <- length(lv_expected)
      by_i <- split(factor(as.character(tr[[fn]]), levels = lv_expected), factor(iid, levels = seq_len(ni)))
      if (any(vapply(by_i, function(v) any(tabulate(v, nbins = n_lv) == 0L), logical(1L)))) {
        cli::cli_abort(
          "Factor {.field {fn}} is between-item in {.arg schedule}, contradicting within-item allocation ({.code '{des$allocation}'}) in {.code dgp$design}."
        )
      }
      if (any(vapply(by_i, function(v) length(unique(tabulate(v, nbins = n_lv))) > 1L, logical(1L)))) {
        cli::cli_abort(
          "Factor {.field {fn}} is unbalanced within items in {.arg schedule}, contradicting {.code allocation = '{des$allocation}'} in {.code dgp$design}."
        )
      }
    }
  }
  # Cell counts alone cannot detect a change in trial order or block boundaries.
  check_schedule_key(schedule)
  invisible(TRUE)
}

draw_dgp_trials <- function(dgp, schedule, keep_person_item_effects = FALSE,
                            adjustments = trial_adjustments(dgp, schedule$trials)) {
  des <- dgp$design
  ns <- schedule$n_subj
  ni <- schedule$n_item
  p_s <- ncol(des$Z_subj_cells)
  p_i <- ncol(des$Z_item_cells)

  u_s <- matrix(stats::rnorm(ns * p_s), nrow = ns, ncol = p_s) %*% t(dgp$L_subj)
  u_i <- matrix(stats::rnorm(ni * p_i), nrow = ni, ncol = p_i) %*% t(dgp$L_item)

  tr <- schedule$trials
  cid <- tr$cell_id
  sid <- tr$subj_id
  iid <- tr$item_id

  eta <- if (p_s == 1L && p_i == 1L &&
             all(des$Z_subj_cells == 1.0) && all(des$Z_item_cells == 1.0)) {
    dgp$mu_cells[cid] + u_s[sid, 1L] + u_i[iid, 1L]
  } else {
    zs_trial <- des$Z_subj_cells[cid, , drop = FALSE]
    zi_trial <- des$Z_item_cells[cid, , drop = FALSE]
    dgp$mu_cells[cid] +
      rowSums(zs_trial * u_s[sid, , drop = FALSE]) +
      rowSums(zi_trial * u_i[iid, , drop = FALSE])
  }

  if (des$has_testlet) {
    nt <- schedule$n_testlet
    p_t <- ncol(des$Z_testlet_cells)
    u_t <- matrix(stats::rnorm(nt * p_t), nrow = nt, ncol = p_t) %*% t(dgp$L_testlet)
    zt_trial <- des$Z_testlet_cells[cid, , drop = FALSE]
    eta <- eta + rowSums(zt_trial * u_t[tr$testlet_id, , drop = FALSE]) +
      trial_testlet_effect(dgp, ns, nt, sid, tr$testlet_id)
  }

  prob <- trial_probabilities(eta, dgp$chance, adjustments)
  y <- stats::rbinom(length(prob), size = 1L, prob = prob)
  tr$y <- y

  keep <- observed_trials(des, sid, ns)
  if (!is.null(keep)) {
    tr <- tr[keep, , drop = FALSE]
    rownames(tr) <- NULL
  }

  # Re-attach contrasts to factor columns explicitly
  for (fn in des$factor_names) {
    stats::contrasts(tr[[fn]]) <- des$contrasts[[fn]]
  }
  if (keep_person_item_effects) return(list(trials = tr, subj = u_s, item = u_i))
  tr
}

sensitivity_dgps <- function(
  dgp,
  slope_multipliers = c(optimistic = 0.70, standard = 1.00, conservative = 1.35)
) {
  if (!inherits(dgp, "glmmplanr_dgp")) {
    cli::cli_abort("{.arg dgp} must be a {.cls glmmplanr_dgp} object.")
  }
  lapply(slope_multipliers, function(mult) {
    rebuild_scenario(dgp, mult, probs = dgp$target_cell_probs,
                     note = "marginal cell probabilities held fixed")
  })
}

#' @rdname print.glmmplanr_design
#' @export
print.glmmplanr_dgp <- function(x, ...) {
  cli::cli_h2("glmmplanr Calibrated Data-Generating Process (DGP)")
  provenance <- parameter_description(x)
  if (length(provenance)) cli::cli_inform("{provenance}")
  if (!is.null(x$trial_process)) cli::cli_inform(trial_description(x))
  link_line <- if (x$chance == 0) {
    "Response link: ordinary binary logit (chance = 0)"
  } else {
    sprintf("Response link: guessing-adjusted logit (chance = %s)", round(x$chance, 4))
  }
  mu_mid <- mean(x$mu_cells)
  s_span <- sd_to_prob_range(x$tau_subj[1L], intercept = mu_mid, chance = x$chance)
  i_span <- sd_to_prob_range(x$tau_item[1L], intercept = mu_mid, chance = x$chance)
  has_within_factors <- length(x$design$factor_names) > 0L &&
    (ncol(x$design$Z_subj_cells) > 1L || ncol(x$design$Z_item_cells) > 1L)
  no_slopes <- (length(x$tau_subj) <= 1L || all(abs(x$tau_subj[-1L]) < 1e-12)) &&
    (length(x$tau_item) <= 1L || all(abs(x$tau_item[-1L]) < 1e-12))
  cli::cli_ul(c(
    link_line,
    "Subject RE SDs: {paste(sprintf('%s=%.3f', names(x$tau_subj), x$tau_subj), collapse = ', ')}",
    "Item RE SDs: {paste(sprintf('%s=%.3f', names(x$tau_item), x$tau_item), collapse = ', ')}",
    sprintf(
      "Implied 95%% accuracy spans (at mean cell): participants = [%.0f%%, %.0f%%], items = [%.0f%%, %.0f%%]",
      100 * s_span[1L], 100 * s_span[2L], 100 * i_span[1L], 100 * i_span[2L]
    ),
    if (has_within_factors && no_slopes) {
      "Random-slope assumption: 0 (common conditional logit effects across participants and items, with probability differences that can still vary)"
    },
    if (x$design$has_testlet) {
      "Testlet RE SDs: {paste(sprintf('%s=%.3f', names(x$tau_testlet), x$tau_testlet), collapse = ', ')}"
    },
    if (isTRUE(is.na(x$solver_info$max_abs_residual)))
      "Supplied coefficients integrated over random effects ({x$n_quad} nodes)." else
      "Gauss-Hermite inversion ({x$n_quad} nodes, exact 1D variance-sum reduction): max |residual| = { format(x$solver_info$max_abs_residual, scientific = TRUE, digits = 2) } ({x$solver_info$iterations} Newton steps)"
  ))
  coef_tbl <- data.frame(
    Term = names(x$beta),
    Calibrated_Beta = round(unname(x$beta), 4),
    Naive_mAFC_Beta = round(unname(x$beta_naive_mafc), 4),
    Naive_Std_Logit = round(unname(x$beta_naive_logit), 4)
  )
  print(coef_tbl, row.names = FALSE)
  invisible(x)
}

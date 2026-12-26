#' Check Which Condition Is Subtracted
#'
#' For a difference between two conditions, give the reference condition
#' weight -1 and the other condition weight +1. A zero weight leaves a cell
#' out of the comparison. Inspect the names before using the weights with
#' `predict()` or [specify_target()]. For a difference at a single
#' follow-up, see the one-week comparison in `example("specify_target")`.
#'
#' @details
#' Maps a fixed-effect model-matrix column `effect_col` onto its
#' exact linear contrast weights \eqn{w \in \mathbb{R}^M} across the `M`
#' experimental condition cells via the Moore-Penrose / least-squares inverse of
#' `design$X_cells`. If a term and a different column share a name,
#' use `"term=task1"` or `"column=task1"` as in [specify_target()].
#'
#' With two factors A and B, each with two levels and default sum coding,
#' the cells are ordered `A1_B1`, `A1_B2`, `A2_B1`, `A2_B2`.
#'
#' * Main effect of factor A: \eqn{w = (-0.5, -0.5, +0.5, +0.5)} (marginal mean
#'   difference \eqn{\bar{P}_{A2} - \bar{P}_{A1}}),
#' * \eqn{2 \times 2} interaction `A:B`: \eqn{w = (+1, -1, -1, +1)}
#'   (difference-in-differences \eqn{(P_{22} - P_{21}) - (P_{12} - P_{11})}).
#' @param design A `"glmmplanr_design"` object.
#' @param effect_col Name of a model-matrix column or a term that
#'   identifies one column. Use `colnames(design$X_cells)` to see the choices.
#' @param custom_weights Optional finite numeric vector with one weight per
#'   cell and at least one nonzero entry. Name every weight or use
#'   `design$cells$cell_name` order. When supplied, `effect_col` is ignored.
#'   For a difference between two averages, the weights should sum to zero.
#' @return Named numeric vector of cell contrast weights of length `design$n_cells`.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' w <- cell_contrast_weights(des, "learning")
#' w
#' # The weights give instruction minus incidental learning.
#' 100 * predict(dgp, weights = w)  # 10 percentage points
#' @export
cell_contrast_weights <- function(design, effect_col, custom_weights = NULL) {
  if (!inherits(design, "glmmplanr_design")) {
    cli::cli_abort("{.arg design} must be a {.cls glmmplanr_design} object.")
  }
  if (!is.null(custom_weights)) {
    return(align_cell_weights(design, custom_weights, arg = "custom_weights"))
  }

  coefficient_weights(design, resolve_effect_column(design, effect_col))
}

# Internal callers already hold a resolved column, even if its name is also a term.
coefficient_weights <- function(design, effect_col) {
  X <- design$X_cells
  proj <- qr.solve(crossprod(X), t(X))
  w <- as.numeric(proj[effect_col, ])
  stats::setNames(w, design$cells$cell_name)
}

# Internal cell-vector alignment helper shared by cell_probs and contrast weights
align_named_cell_vector <- function(design, values, arg = "weights", require_nonzero = FALSE) {
  if (!inherits(design, "glmmplanr_design")) {
    cli::cli_abort("{.arg design} must be a {.cls glmmplanr_design} object.")
  }
  cell_nms <- as.character(design$cells$cell_name)
  if (!is.null(dim(values))) {
    cli::cli_abort(c(
      "Supply {.arg {arg}} as a vector. Matrix and array dimensions cannot identify the design cells.",
      "i" = "Name each value with its cell label: {.val {cell_nms}}."
    ))
  }
  if (!is.numeric(values) || length(values) != length(cell_nms) || any(!is.finite(values))) {
    cli::cli_abort(
      "{.arg {arg}} must be a finite numeric vector of length {length(cell_nms)} matching the design cells: {.val {cell_nms}}."
    )
  }
  if (isTRUE(require_nonzero) && !any(abs(values) > 0)) {
    cli::cli_abort("At least one element of {.arg {arg}} must be non-zero.")
  }
  nms <- names(values)
  if (!is.null(nms)) {
    nms_trim <- trimws(nms)
    if (any(is.na(nms) | !nzchar(nms_trim))) {
      cli::cli_abort(
        "Named {.arg {arg}} must name every element (or leave all elements unnamed in {.code design$cells$cell_name} order)."
      )
    }
    if (!anyDuplicated(nms_trim) && setequal(nms_trim, cell_nms)) {
      idx <- match(cell_nms, nms_trim)
      return(stats::setNames(as.numeric(values[idx]), cell_nms))
    }
    norm_fn <- function(s) gsub("[:./\\s]+", "_", trimws(s), perl = TRUE)
    norm_nms <- norm_fn(nms_trim)
    norm_cells <- norm_fn(cell_nms)
    if (!anyDuplicated(norm_nms) && !anyDuplicated(norm_cells) && setequal(norm_nms, norm_cells)) {
      idx <- match(norm_cells, norm_nms)
      return(stats::setNames(as.numeric(values[idx]), cell_nms))
    }
    cli::cli_abort(c(
      "Names of {.arg {arg}} must match {.val {cell_nms}} without duplicates.",
      "x" = "Provided: {.val {nms}}"
    ))
  }
  stats::setNames(as.numeric(values), cell_nms)
}

align_cell_weights <- function(design, weights, arg = "weights", require_nonzero = TRUE) {
  align_named_cell_vector(design, weights, arg = arg, require_nonzero = require_nonzero)
}

#' Compute a Marginal or Conditional Probability Contrast
#'
#' Apply contrast weights to the response probabilities implied by a
#' calibrated model. Use the marginal contrast to average over random effects
#' or the conditional contrast to set them to zero.
#'
#' @param dgp A `"glmmplanr_dgp"` object.
#' @param weights Numeric vector of cell contrast weights from [cell_contrast_weights()].
#' @param schedule Output of [generate_design_schedule()]. For a model with
#'   [trial_process()], `predict()` requires both `schedule` and named
#'   `weights`. It averages over the scheduled trials within each cell.
#'   For the attentive first-trial probabilities, inspect
#'   `summary(dgp)$cell_diagnostics`. Otherwise the schedule is optional.
#' @param estimand Either `"marginal"` (default; integrates out subject, item,
#'   and optional testlet random effects via Gauss-Hermite quadrature) or
#'   `"conditional"` (sets all random effects to zero).
#' @return Numeric scalar giving the weighted sum of cell probabilities
#'   (multiply by `100` for percentage points).
#' @examples
#' des <- design_crossed(list(condition = c("a", "b")))
#' dgp <- calibrate_dgp(des, c(a = 0.4, b = 0.6), subj_sd = 0.3, item_sd = 0.4)
#' w <- cell_contrast_weights(des, "condition")
#' c(marginal = predict(dgp, weights = w),
#'   conditional = predict(dgp, weights = w, type = "conditional"))
#' @keywords internal
#' @usage NULL
#' @section Contrast arguments:
#' ```r
#' predict(object, weights = w, type = "marginal", schedule = NULL)
#' ```
true_prob_effect <- function(
  dgp,
  weights,
  estimand = c("marginal", "conditional"),
  schedule = NULL
) {
  if (!inherits(dgp, "glmmplanr_dgp")) {
    cli::cli_abort("{.arg dgp} must be a {.cls glmmplanr_dgp} object.")
  }
  if (!is.null(schedule)) {
    validate_schedule_for_design(schedule, dgp$design)
    dgp <- position_distribution(dgp, schedule)
  }
  w_aligned <- align_cell_weights(dgp$design, weights, arg = "weights")
  sum(w_aligned * dgp_cell_probabilities(dgp, match.arg(estimand)))
}

# Matching a calibration probability at one predictor does not check its
# derivatives or a different fitted predictor. At zero, even a one-node rule
# matches by symmetry. Use finer cached rules as the fitted SD grows. The
# bootstrap and Stan draws vary in scale and share the finest standard rule.
marginal_quadrature <- function(n_quad, sd = NULL) {
  minimum <- if (is.null(sd) || max(sd) > 2) 256L else if (max(sd) > 1) 84L else 42L
  gh_quad_1d(max(n_quad, minimum))
}

dgp_cell_probabilities <- function(dgp, estimand) {
  des <- dgp$design
  mu_cell <- as.numeric(des$X_cells %*% dgp$beta)

  if (!is.null(dgp$position_distribution)) return(position_means(dgp, mu_cell, estimand))
  if (estimand == "conditional") {
    p_cell <- mafc_plogis(mu_cell, chance = dgp$chance)
    return(p_cell)
  }

  sd_tot <- sqrt(dgp_cell_re_variance(dgp))
  q1 <- marginal_quadrature(dgp$n_quad, sd_tot)
  linpred <- outer(mu_cell, rep.int(1.0, length(q1$weights))) + outer(sd_tot, q1$nodes)
  p_inner <- stats::plogis(linpred)
  p_marg <- dgp$chance + (1.0 - dgp$chance) * as.numeric(p_inner %*% q1$weights)
  p_marg
}

dgp_cell_re_variance <- function(dgp) {
  des <- dgp$design
  var_s <- rowSums((des$Z_subj_cells %*% dgp$Sigma_subj) * des$Z_subj_cells)
  var_i <- rowSums((des$Z_item_cells %*% dgp$Sigma_item) * des$Z_item_cells)
  var_t <- if (des$has_testlet && !is.null(dgp$Sigma_testlet)) {
    rowSums((des$Z_testlet_cells %*% dgp$Sigma_testlet) * des$Z_testlet_cells)
  } else {
    rep(0.0, des$n_cells)
  }
  pmax(var_s + var_i + var_t + testlet_interaction_sd(dgp)^2, 0.0)
}

#' Estimate Marginal or Conditional Probability Contrast & Joint Delta-Method SE
#'
#' Performs population standardization (G-computation via Gauss-Hermite
#' quadrature over estimated random-effect variances) or conditional evaluation
#' (\eqn{u = 0}) and computes the multivariate delta-method standard error.
#' For joint fits, use the complete covariance of fixed effects and the
#' distinct entries of the random-effect covariance matrices.
#' When variance-component log-SD variances (`var_log_tau_*`) are supplied,
#' propagates joint uncertainty in both fixed effects \eqn{\beta} and
#' random-effect variance components \eqn{\theta = \log \tau} analytically,
#' accounting for non-collapsibility cross-covariance via `J_beta_theta`.
#'
#' @noRd
estimate_prob_effect_delta <- function(
  beta,
  vcov_beta,
  Sigma_subj,
  Sigma_item,
  Sigma_testlet,
  design,
  chance,
  weights,
  estimand = c("marginal", "conditional"),
  re_structure = "maximal",
  n_quad = 21L,
  var_log_tau_subj = NULL,
  var_log_tau_item = NULL,
  var_log_tau_testlet = NULL,
  J_beta_theta = NULL,
  joint_vcov = NULL
) {
  estimand <- match.arg(estimand)
  weights <- align_cell_weights(design, weights, arg = "weights")
  w_scale <- max(abs(weights))
  w_unit <- weights / w_scale
  X_c <- design$X_cells
  mu_c <- as.numeric(X_c %*% beta)

  if (estimand == "conditional") {
    p_in <- stats::plogis(mu_c)
    p_c <- chance + (1.0 - chance) * p_in
    d_c <- (1.0 - chance) * p_in * (1.0 - p_in)
    est_unit <- sum(w_unit * p_c)
    grad_beta <- as.numeric(crossprod(X_c, w_unit * d_c))
    var_unit <- as.numeric(crossprod(grad_beta, vcov_beta %*% grad_beta))
    return(list(est = w_scale * est_unit, se = w_scale * sqrt(max(var_unit, 1e-16))))
  }

  Z_s_c <- if (re_structure == "intercept_only") {
    matrix(1.0, nrow = design$n_cells, ncol = 1L)
  } else {
    design$Z_subj_cells
  }
  Z_i_c <- if (re_structure == "intercept_only") {
    matrix(1.0, nrow = design$n_cells, ncol = 1L)
  } else {
    design$Z_item_cells
  }
  Z_t_c <- if (design$has_testlet && !is.null(Sigma_testlet)) {
    if (re_structure == "intercept_only") {
      matrix(1.0, nrow = design$n_cells, ncol = 1L)
    } else {
      design$Z_testlet_cells
    }
  } else {
    NULL
  }

  ZS_s <- if (!is.null(Sigma_subj)) Z_s_c %*% Sigma_subj else NULL
  ZS_i <- if (!is.null(Sigma_item)) Z_i_c %*% Sigma_item else NULL
  ZS_t <- if (!is.null(Z_t_c)) Z_t_c %*% Sigma_testlet else NULL

  var_s <- if (!is.null(ZS_s)) rowSums(ZS_s * Z_s_c) else rep(0.0, design$n_cells)
  var_i <- if (!is.null(ZS_i)) rowSums(ZS_i * Z_i_c) else rep(0.0, design$n_cells)
  var_t <- if (!is.null(ZS_t)) rowSums(ZS_t * Z_t_c) else rep(0.0, design$n_cells)

  sd_tot <- sqrt(pmax(var_s + var_i + var_t, 0.0))
  q1 <- marginal_quadrature(n_quad, sd_tot)
  linpred <- outer(mu_c, rep.int(1.0, length(q1$weights))) + outer(sd_tot, q1$nodes)
  p_in <- stats::plogis(linpred)
  p_c <- chance + (1.0 - chance) * as.numeric(p_in %*% q1$weights)
  deriv_in <- (1.0 - chance) * p_in * (1.0 - p_in)
  d_c <- as.numeric(deriv_in %*% q1$weights)

  est_unit <- sum(w_unit * p_c)
  grad_beta <- as.numeric(crossprod(X_c, w_unit * d_c))
  var_diff <- as.numeric(crossprod(grad_beta, vcov_beta %*% grad_beta))

  if (!is.null(joint_vcov)) {
    # Physical coordinates: beta, then each covariance's lower triangle
    # in row order. The off-diagonal entries affect z' Sigma z twice.
    d <- as.numeric(deriv_in %*% (q1$weights * q1$nodes))
    wr <- w_unit * ifelse(sd_tot > 1e-8, d / sd_tot, 0)
    packed <- function(Z) {
      if (is.null(Z)) return(numeric())
      m <- crossprod(Z, wr * Z)
      diag(m) <- .5 * diag(m)
      m[upper.tri(m, diag = TRUE)]
    }
    gradient <- c(grad_beta, packed(Z_s_c), packed(Z_i_c), packed(Z_t_c))
    var_diff <- drop(crossprod(gradient, joint_vcov %*% gradient))
  } else if (!is.null(var_log_tau_subj) && !is.null(var_log_tau_item)) {
    dP_dsd <- as.numeric(deriv_in %*% (q1$weights * q1$nodes))
    inv_sd <- ifelse(sd_tot > 1e-8, 1.0 / sd_tot, 0.0)
    w_dsd <- w_unit * dP_dsd * inv_sd

    g_theta_s <- if (!is.null(ZS_s)) as.numeric(crossprod(Z_s_c * ZS_s, w_dsd)) else numeric(0)
    g_theta_i <- if (!is.null(ZS_i)) as.numeric(crossprod(Z_i_c * ZS_i, w_dsd)) else numeric(0)
    g_theta_t <- if (!is.null(ZS_t) && !is.null(var_log_tau_testlet)) {
      as.numeric(crossprod(Z_t_c * ZS_t, w_dsd))
    } else {
      numeric(0)
    }

    g_theta <- c(g_theta_s, g_theta_i, g_theta_t)
    v_theta <- c(
      as.numeric(var_log_tau_subj),
      as.numeric(var_log_tau_item),
      if (!is.null(var_log_tau_testlet)) as.numeric(var_log_tau_testlet) else numeric(0)
    )

    if (length(g_theta) == length(v_theta) && length(v_theta) > 0L) {
      if (!is.null(J_beta_theta) && is.matrix(J_beta_theta) &&
          nrow(J_beta_theta) == length(grad_beta) && ncol(J_beta_theta) == length(v_theta)) {
        # vcov_beta = vcov_fixed + J * diag(v_theta) * J'
        # Total variance = g_b' vcov_fixed g_b + (J' g_b + g_theta)' diag(v_theta) (J' g_b + g_theta)
        a_vec <- as.numeric(crossprod(J_beta_theta, grad_beta))
        cross_extra <- sum(v_theta * ((a_vec + g_theta)^2 - (a_vec^2)))
        # Ensure total variance stays >= fixed-theta delta floor
        fixed_floor <- max(var_diff - sum(v_theta * (a_vec^2)), 0.0)
        var_diff <- max(var_diff + cross_extra, fixed_floor)
      } else {
        var_diff <- var_diff + sum(v_theta * (g_theta^2))
      }
    }
  }

  se_unit <- sqrt(max(var_diff, 1e-16))
  list(est = w_scale * est_unit, se = w_scale * se_unit)
}

#' Turn a Mean and a Difference into Condition Probabilities
#'
#' With two levels and default sum coding, an equally weighted mean of
#' 65% and a gain of 10 percentage points imply 60% and 70%. A pooled
#' proportion can give a different mean if the cell sizes differ.
#'
#' @details
#' Builds a named vector of marginal `cell_probs` from a grand-mean (or
#' reference-cell) accuracy and substantive percentage-point effect sizes (e.g.,
#' `+8` points for exposure, `+5` points for spacing, `+5` points for their
#' interaction).
#' @param design A `"glmmplanr_design"` object.
#' @param baseline_prob Numeric scalar in `(0, 1)`: grand-mean accuracy across
#'   cells when `design$contrast != "treatment"`, or reference-cell accuracy when
#'   `design$contrast == "treatment"`.
#' @param effects_pp Named numeric vector of marginal accuracy differences in
#'   **percentage points** (e.g., `c(exposure = 8, spacing = 5, "exposure:spacing" = 5)`).
#'   Omitted terms default to `0`. Each entry is a coefficient in
#'   `design$X_cells` on the probability scale, multiplied by 100.
#'   With interactions and treatment coding, main effects compare levels
#'   at the reference levels of the other factors. Use the
#'   [cell weights][cell_contrast_weights] to check each comparison.
#' @return Named probabilities in `(0, 1)`. Before using them in
#'   [calibrate_dgp()], check that every value exceeds `chance`.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' # Under sum coding .65 is the mean of the two probabilities.
#' p <- cell_probs_from_diffs(des, baseline_prob = .65, effects_pp = c(learning = 10))
#' p
#' # Treatment coding uses the reference condition as the baseline.
#' tr <- design_crossed(des$factors, contrast = "treatment")
#' cell_probs_from_diffs(tr, baseline_prob = .60, effects_pp = c(learning = 10))
#' @export
cell_probs_from_diffs <- function(design, baseline_prob, effects_pp = numeric(0)) {
  if (!inherits(design, "glmmplanr_design")) {
    cli::cli_abort("{.arg design} must be a {.cls glmmplanr_design} object.")
  }
  if (!is.numeric(baseline_prob) || length(baseline_prob) != 1L ||
      is.na(baseline_prob) || baseline_prob <= 0 || baseline_prob >= 1) {
    cli::cli_abort("{.arg baseline_prob} must be a probability strictly in (0, 1).")
  }
  X <- design$X_cells
  b_prob <- stats::setNames(rep(0.0, ncol(X)), colnames(X))
  b_prob[1L] <- baseline_prob

  if (length(effects_pp) > 0L) {
    if (!is.numeric(effects_pp) || !is.null(dim(effects_pp)) || any(!is.finite(effects_pp))) {
      cli::cli_abort("{.arg effects_pp} must be a named finite numeric vector of percentage-point differences.")
    }
    raw_nms <- names(effects_pp)
    if (is.null(raw_nms) || any(is.na(raw_nms) | !nzchar(trimws(raw_nms)))) {
      cli::cli_abort("{.arg effects_pp} must be a named numeric vector of percentage-point differences.")
    }
    raw_trim <- trimws(raw_nms)
    if (anyDuplicated(raw_trim)) {
      dup <- unique(raw_trim[duplicated(raw_trim)])
      cli::cli_abort("Duplicate effect name(s) in {.arg effects_pp}: {.val {dup}}.")
    }
    resolved_cols <- character(length(raw_trim))
    for (k in seq_along(raw_trim)) {
      col_nm <- resolve_effect_column(design, raw_trim[k])
      if (identical(col_nm, "(Intercept)")) {
        cli::cli_abort(c(
          "{.arg effects_pp} cannot specify {.val (Intercept)} (supplied as {.val {raw_nms[k]}}).",
          "i" = "Set the grand-mean or reference-cell probability via {.arg baseline_prob} instead."
        ))
      }
      resolved_cols[k] <- col_nm
    }
    if (anyDuplicated(resolved_cols)) {
      dup_col <- unique(resolved_cols[duplicated(resolved_cols)])
      clash <- raw_nms[resolved_cols %in% dup_col]
      cli::cli_abort(c(
        "Conflicting entries in {.arg effects_pp} refer to the same model effect ({.val {dup_col}}): {.val {clash}}.",
        "i" = "Specify each effect only once."
      ))
    }
    for (k in seq_along(resolved_cols)) {
      b_prob[[resolved_cols[k]]] <- as.numeric(effects_pp[[k]]) / 100.0
    }
  }

  probs <- stats::setNames(as.numeric(X %*% b_prob), design$cells$cell_name)
  if (any(probs <= 0) || any(probs >= 1)) {
    cli::cli_abort(c(
      "Implied marginal cell probabilities fall outside (0, 1): {paste(sprintf('%s=%.3f', names(probs), probs), collapse=', ')}.",
      "i" = "Adjust {.arg baseline_prob} or reduce {.arg effects_pp}."
    ))
  }
  probs
}

#' Vary Marginal Differences, Conditional Effects or Random Slopes
#'
#' Would a smaller gain or more variation among learners change your choice?
#' Start with a calibrated model. Change one assumption at a time or supply
#' named combinations in `cases`. Multiplying a zero slope SD leaves it zero.
#'
#' @details
#' Supply two or more models to [optimize_sample_size()] as `scenarios`.
#' Compare the reference scenario with designs that meet the search
#' criterion in every supplied scenario. Check feasibility before
#' interpreting differences in sample size.
#' @param base_dgp A calibrated `"glmmplanr_dgp"` object serving as the baseline
#'   reference template.
#' @param ... Unused. Name `cases` explicitly.
#' @param cases Optional data frame with a unique character `scenario` name and
#'   a nonnegative `slope_multiplier` in each row. Add `difference_pp` for a
#'   marginal contrast or `coefficient_multiplier` for a conditional effect.
#'   Omit both effect columns and `effect` to hold marginal probabilities fixed.
#'   Omit the separate scenario vectors when using this table. For marginal
#'   differences with more than two cells supply the named contrast weights
#'   as `effect`. See [cell_contrast_weights()].
#' @param effect Target column or term. Specify it explicitly when `cases`
#'   includes an effect column. With separate vectors it defaults to the
#'   study's focal effect, if set, or the only non-intercept coefficient.
#'   With more than two cells, a marginal change requires named cell
#'   weights for one model contrast, including with `effect_diffs_pp`.
#' @param effect_diffs_pp Numeric marginal differences in percentage points,
#'   holding the other probability-scale coefficients fixed. For a model
#'   with [trial_process()] these differences refer to attentive first
#'   trials. Check the scheduled contrast separately with `predict()`.
#' @param slope_multipliers Optional nonnegative multipliers for random-slope
#'   SDs, of length one or the number of scenarios. Scaling a zero SD leaves zero.
#' @param effect_multiplier Alternatively, multiply one conditional logit
#'   coefficient by each nonnegative value, keeping the other fixed effects
#'   unchanged. A multiplier of 0.5 takes the square root of the
#'   exponentiated coefficient. For a two-level comparison with guessing
#'   floor \eqn{g}, the odds ratio refers to the adjusted probability
#'   \eqn{(p - g)/(1 - g)}, where \eqn{p} is the conditional probability
#'   correct. For an interaction, the exponentiated coefficient can be
#'   a ratio of odds ratios. A zero logit interaction can yield a nonzero
#'   probability interaction.
#' @return A named list of `"glmmplanr_dgp"` objects.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' # Start with nonzero slope SDs so that the multiplier changes them.
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = .35)
#' cases <- data.frame(scenario = c("planned", "smaller_gain", "more_variation"),
#'                     difference_pp = c(10, 5, 10), slope_multiplier = c(1, 1, 2))
#' models <- scenario_dgps(dgp, "learning", cases = cases)
#' lapply(models, predict)
#' # The first and third gains match. Compare the slope SDs separately.
#' lapply(models, function(x) x$tau_subj)
#' @export
scenario_dgps <- function(
  base_dgp,
  effect = NULL,
  effect_diffs_pp = NULL,
  slope_multipliers = 1.0,
  effect_multiplier = NULL,
  ..., cases = NULL
) {
  if (...length()) cli::cli_abort("Name {.arg cases} and remove unused arguments.")
  if (!inherits(base_dgp, "glmmplanr_dgp"))
    cli::cli_abort("{.arg base_dgp} must be a {.cls glmmplanr_dgp} object.")
  if (!is.null(cases)) {
    if (!missing(slope_multipliers) || !missing(effect_multiplier) || !missing(effect_diffs_pp))
      cli::cli_abort("Use either {.arg cases} or separate scenario vectors.")
    required <- c("scenario", "slope_multiplier")
    options <- c("difference_pp", "coefficient_multiplier")
    if (!is.data.frame(cases) || !nrow(cases) || anyDuplicated(names(cases)) ||
        !all(required %in% names(cases)) || !all(names(cases) %in% c(required, options)) ||
        all(options %in% names(cases)))
      cli::cli_abort("Supply scenario, slope_multiplier and at most one effect scale.")
    ids <- cases$scenario
    if (!is.character(ids) || !is.null(dim(ids)) || anyNA(ids) ||
        any(!nzchar(trimws(ids))) || anyDuplicated(trimws(ids)))
      cli::cli_abort("Give each scenario a distinct name.")
    for (nm in setdiff(names(cases), "scenario")) {
      x <- cases[[nm]]
      if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)))
        cli::cli_abort("Use finite numeric scenario values.")
    }
    slope_multipliers <- stats::setNames(cases$slope_multiplier, ids)
    if (any(slope_multipliers < 0)) cli::cli_abort("Slope multipliers must be nonnegative.")
    if (!any(options %in% names(cases))) {
      if (!is.null(effect)) cli::cli_abort("Omit effect to hold marginal probabilities fixed.")
      return(sensitivity_dgps(base_dgp, slope_multipliers))
    }
    if (is.null(effect)) cli::cli_abort("Identify the effect being changed.")
    if ("difference_pp" %in% names(cases)) {
      effect_diffs_pp <- stats::setNames(cases$difference_pp, ids)
    } else effect_multiplier <- stats::setNames(cases$coefficient_multiplier, ids)
  }
  conditional <- !is.null(effect_multiplier)
  if (is.null(effect_diffs_pp) == is.null(effect_multiplier))
    cli::cli_abort("Supply exactly one of {.arg effect_diffs_pp} or {.arg effect_multiplier}.")
  values <- if (conditional) effect_multiplier else effect_diffs_pp
  if (!is.numeric(values) || !length(values) || !is.null(dim(values)) ||
      any(!is.finite(values)) || (conditional && any(values < 0)))
    cli::cli_abort("Supply finite numeric differences or finite nonnegative multipliers.")
  if (is.null(names(values)) || any(!nzchar(names(values))))
    names(values) <- if (conditional) paste0("times_", values) else paste0("diff_", values, "pp")
  if (anyNA(names(values)) || anyDuplicated(names(values)))
    cli::cli_abort("Supply distinct scenario names.")
  if (!is.numeric(slope_multipliers) || !is.null(dim(slope_multipliers)) ||
      !length(slope_multipliers) %in% c(1L, length(values)) ||
      any(!is.finite(slope_multipliers)) || any(slope_multipliers < 0))
    cli::cli_abort("Supply one nonnegative {.arg slope_multipliers} value or one per scenario.")
  if (!is.null(names(slope_multipliers)) && length(slope_multipliers) > 1L &&
      !identical(names(values), names(slope_multipliers)))
    cli::cli_abort("Use matching names in the same order or supply one row per scenario in {.arg cases}.")
  mult <- rep_len(slope_multipliers, length(values))
  des <- base_dgp$design
  if (is.null(effect)) effect <- base_dgp$focal_effect
  if (is.null(effect)) {
    effect <- setdiff(names(base_dgp$beta), "(Intercept)")
    if (length(effect) != 1L) cli::cli_abort("Select one {.arg effect} explicitly.")
  }
  col <- if (conditional) resolve_effect_column(des, effect) else marginal_column(des, effect)
  if (conditional && col == "(Intercept)")
    cli::cli_abort("Select a non-intercept {.arg effect} for scaling.")
  if (!conditional) prob_coefs <- qr.solve(des$X_cells, base_dgp$target_cell_probs)
  out <- vector("list", length(values))
  names(out) <- names(values)
  for (k in seq_along(values)) {
    if (conditional) {
      b <- base_dgp$beta
      b[col] <- b[col] * values[k]
      if (!is.finite(b[col])) cli::cli_abort("The scaled coefficient is not finite.")
      note <- sprintf("conditional %s multiplied by %g", col, values[k])
      out[[k]] <- rebuild_scenario(base_dgp, mult[k], beta = b, note = note)
    } else {
      probs <- scenario_cell_probs(base_dgp, prob_coefs, col, values[k], names(values)[k])
      note <- sprintf("marginal %s set to %g percentage points", col, values[k])
      out[[k]] <- rebuild_scenario(base_dgp, mult[k], probs = probs, note = note)
    }
  }
  out
}

# A coefficient can be varied while holding all others constant. A general
# linear combination would require a further assumption about what changes.
marginal_column <- function(design, effect) {
  if (is.character(effect) && design$n_cells <= 2L)
    return(resolve_effect_column(design, effect))
  if (!is.numeric(effect) || !is.null(dim(effect)) || is.null(names(effect)))
    cli::cli_abort("Supply the named contrast weights, for example spec$contrast_weights. A term alone can change the comparison.")
  w <- align_cell_weights(design, effect)
  cols <- setdiff(colnames(design$X_cells), "(Intercept)")
  matches <- cols[vapply(cols, function(col) {
    identical(w, coefficient_weights(design, col))
  }, logical(1))]
  if (length(matches) != 1L)
    cli::cli_abort("These weights do not match a single model contrast. Keep the original target and use validate_design_point() at explicit cell probabilities.")
  matches[[1L]]
}

scenario_cell_probs <- function(g, coefs, col, pp, label) {
  coefs[col] <- pp / 100
  des <- g$design
  probs <- stats::setNames(drop(des$X_cells %*% coefs), des$cells$cell_name)
  if (any(probs <= g$chance) || any(probs >= 1))
    cli::cli_abort("Scenario {.val {label}} produces cell probabilities outside (chance, 1).")
  probs
}

rebuild_scenario <- function(dgp, multiplier, probs = NULL, beta = NULL, note = NULL) {
  scale_slopes <- function(sd) {
    if (length(sd) > 1L) sd[-1L] <- sd[-1L] * multiplier
    sd
  }
  g <- build_calibrated_dgp(
    dgp$design, cell_probs = probs, beta_input = beta, chance = dgp$chance,
    trial_process = dgp$trial_process, subj_sd = scale_slopes(dgp$tau_subj),
    item_sd = scale_slopes(dgp$tau_item), corr_structure = dgp$corr_structure,
    control = calibrate_control(
      testlet_sd = if (dgp$design$has_testlet) scale_slopes(dgp$tau_testlet),
      participant_testlet_sd = testlet_interaction_sd(dgp),
      n_quad = dgp$n_quad, check_nsim = 1000L
    )
  )
  g$source <- dgp$source
  g$pilot <- dgp$pilot
  g$focal_effect <- dgp$focal_effect
  g$scenario_changes <- c(dgp$scenario_changes, note,
    if (multiplier != 1) sprintf("slope SDs multiplied by %g", multiplier))
  g
}

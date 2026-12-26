#' Plan a Two-Arm Study With Binary Pretest and Posttest Responses
#'
#' Simulates complete presentation of the same items before and after teaching.
#' Each learner belongs to one of two equally sized arms. Both analyses use the
#' same observed pretest and posttest in each replication.
#' @param n_per_arm Number of learners in each arm (at least two).
#' @param n_item Number of distinct items presented to every learner (at least two).
#' @param pre_prob Marginal probability of a correct pretest response, common to both arms.
#' @param post_pre0,post_pre1 Posttest probabilities conditional on an observed
#'   incorrect or correct pretest, respectively. Supply two probabilities
#'   strictly between zero and one in control, treatment order, or name them
#'   `control` and `treatment`. These are population transition probabilities.
#' @param reference_pre Fixed proportion pre-correct in the population used
#'   to standardize the all-item effect (default `pre_prob`).
#' @param subj_sd,item_sd Nonnegative SDs of the learner and item random
#'   intercepts, respectively, on the logit scale at both occasions.
#' @param pre_post_cor Correlation of the pre and post random intercepts for
#'   each grouping factor. At zero the post residual intercepts are independent
#'   of the observed pretest. Nonzero values stress the working GLMM because
#'   selecting on pretest correctness changes their distribution.
#' @param nsim Number of independent simulated studies.
#' @param seed Integer random seed.
#' @param reporting Optional protocol descriptions as in [specify_target()].
#'   The two analyses determine the baseline and contrast. Omit `baseline_unit`,
#'   `baseline_use`, `baseline_stratum`, `reference_weights`, `gain_numerator`
#'   and `gain_denominator`.
#' @details The all-item model fits arm, observed pretest correctness and their
#'   interaction. The second model fits arm to the subset with pretest zero.
#'   Both use the ordinary logistic link, crossed learner/item random intercepts,
#'   the native regularized Laplace estimator and marginal joint-delta SEs.
#'   Both estimands are treatment-minus-control differences in posttest
#'   probability in percentage points. Pretest zero denotes an observed
#'   incorrect response. Standardization weights are fixed, with no uncertainty
#'   from estimating a reference distribution. Gains divided by the available
#'   score range and the effects of dropout require different analyses.
#' @return A list with a `summary` row for each estimand, paired `replications`
#'   with counts and diagnostics, and the generating `settings`. The `handoff`
#'   table records the assumed effects. After data collection, enter each
#'   estimate (`yi`) and its sampling standard error (`sei`) in percentage
#'   points. Detection counts 95% intervals that exclude zero across all
#'   replications, treating failures as misses. Coverage, mean width and bias use valid
#'   fits. Bounds on rates are pointwise 95% Wilson Monte Carlo intervals.
#'   With identical arm probabilities in both strata, detection measures
#'   type I error. Use [report_plan()] for a readable report.
#' @examples
#' p <- evaluate_design(type = "prepost", 24, 20, pre_prob = .4,
#'   post_pre0 = c(.30, .42), post_pre1 = c(.80, .82), nsim = 2)
#' # Two replications illustrate the output. The planned effects are
#' # 0.6 * 12 + 0.4 * 2 = 8 points for all pairs and 12 after a pretest error.
#' p$summary[c("analysis", "truth_pp", "valid", "attempted", "mean_pairs")]
#' p$handoff[c("analysis", "assumed_value", "yi", "sei")]
#' @keywords internal
#' @usage NULL
#' @section Pretest and posttest arguments:
#' ```r
#' evaluate_design(type = "prepost", n_per_arm, n_item, pre_prob, post_pre0,
#'   post_pre1, reference_pre = pre_prob, subj_sd = .6, item_sd = .4,
#'   pre_post_cor = 0, nsim = 100L, seed = 1L, reporting = NULL)
#' ```
evaluate_prepost_design <- function(n_per_arm, n_item, pre_prob, post_pre0, post_pre1,
                                    reference_pre = pre_prob, subj_sd = .6, item_sd = .4,
                                    pre_post_cor = 0, nsim = 100L, seed = 1L, reporting = NULL) {
  if (uses_box_muller()) return(isolated_seeded_call("evaluate_prepost_design", environment(), match.call()))
  n_per_arm <- validate_positive_int(n_per_arm, "n_per_arm", 2L)
  n_item <- validate_positive_int(n_item, "n_item", 2L)
  nsim <- validate_positive_int(nsim, "nsim")
  seed <- validate_integer_seed(seed)
  reporting <- validate_reporting(reporting)
  determined <- intersect(names(reporting), c("baseline_unit", "baseline_use",
    "baseline_stratum", "reference_weights", "gain_numerator", "gain_denominator"))
  if (length(determined)) cli::cli_abort("This design determines the baseline and posttest contrast; omit {toString(determined)} from reporting.")
  if (2 * n_per_arm * n_item > .Machine$integer.max) cli::cli_abort("The number of learner-item pairs exceeds the supported index range.")
  for (key in c("pre_prob", "reference_pre", "subj_sd", "item_sd", "pre_post_cor")) {
    value <- get(key)
    if (!is.numeric(value) || length(value) != 1L || !is.null(dim(value)) || !is.finite(value))
      cli::cli_abort("{key} must be one finite number.")
  }
  if (pre_prob <= 0 || pre_prob >= 1 || reference_pre < 0 || reference_pre > 1)
    cli::cli_abort("pre_prob must be in (0, 1) and reference_pre in [0, 1].")
  if (min(subj_sd, item_sd) < 0 || abs(pre_post_cor) > 1)
    cli::cli_abort("Random-effect SDs must be nonnegative and pre_post_cor in [-1, 1].")
  arms <- c("control", "treatment")
  arm_probs <- function(x) {
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 2L || any(!is.finite(x)) ||
        any(x <= 0 | x >= 1)) cli::cli_abort("Supply two posttest probabilities in (0, 1) per pretest stratum.")
    if (!is.null(names(x))) {
      if (!setequal(names(x), arms)) cli::cli_abort("Name the posttest probabilities control and treatment.")
      x <- x[arms]
    }
    unname(x)
  }
  post <- rbind(pre0 = arm_probs(post_pre0), pre1 = arm_probs(post_pre1))
  colnames(post) <- arms
  settings <- list(n_per_arm = n_per_arm, n_item = n_item, pre_prob = pre_prob, post = post,
    reference_pre = reference_pre, subj_sd = subj_sd, item_sd = item_sd,
    pre_post_cor = pre_post_cor, nsim = nsim, seed = seed)
  offsets <- prepost_offsets(settings)
  specs <- prepost_specs(settings, reporting)
  truth <- prepost_truth(settings)
  draw <- prepost_sampler(n_per_arm, n_item, settings, specs)
  rows <- with_rng_stream(seed, do.call(rbind, lapply(seq_len(nsim), draw, offsets = offsets)))
  summary <- do.call(rbind, lapply(names(specs), function(id) {
    a <- rows[rows$analysis == id, ]
    ok <- a$status == "valid"
    err <- a$estimate_pp[ok] - truth[[id]]
    half <- stats::qnorm(.975) * a$se_pp[ok]
    cover <- sum(abs(err) <= half)
    detect <- sum(abs(a$estimate_pp[ok]) > half)
    ci <- wilson_mc_ci(cover, sum(ok))
    di <- wilson_mc_ci(detect, nsim)
    data.frame(analysis = id, truth_pp = truth[[id]], attempted = nsim, valid = sum(ok),
      mean_pairs = mean(a$n_pairs), bias_pp = if (any(ok)) mean(err) else NA_real_,
      mean_width_pp = if (any(ok)) 2 * mean(half) else NA_real_, covered = cover,
      coverage = if (any(ok)) cover/sum(ok) else NA_real_, coverage_lo = ci[1], coverage_hi = ci[2],
      detected = detect, detection = detect/nsim, detection_lo = di[1], detection_hi = di[2], row.names = NULL)
  }))
  handoff <- do.call(rbind, lapply(names(specs), function(id) {
    row <- synthesis_effect(specs[[id]])$handoff
    row$analysis <- id
    row$effect_id <- if (is.null(reporting$effect_id)) id else paste(reporting$effect_id, id, sep = "/")
    row$related_effects <- paste(c(reporting$related_effects,
      "Adjusted and pre0 estimates share learner-item pairs. Retain their sampling covariance for joint synthesis."),
      collapse = " ")
    row$allocation <- "two arms between learners, each learner receives every item"
    row$baseline_unit <- "observed binary response of the same learner to the same item"
    row$baseline_use <- if (id == "adjusted") "adjust and standardize (arm by pre interaction)" else "restrict to pre = 0"
    row$reference_pre_correct <- if (id == "adjusted") reference_pre else 0
    row$baseline_stratum <- if (id == "adjusted") "all learner-item pairs" else "observed pre-incorrect pairs"
    row$reference_weights <- sprintf("pre0=%g, pre1=%g", 1 - row$reference_pre_correct, row$reference_pre_correct)
    row$population <- paste(row$baseline_stratum, row$reference_weights, sep = ", ")
    row$assumed_value <- truth[[id]]
    row
  }))
  structure(list(summary = summary, handoff = handoff, replications = rows, settings = settings),
    class = c("glmmplanr_prepost", "list"))
}

prepost_truth <- function(s) {
  diff <- unname(100 * (s$post[, "treatment"] - s$post[, "control"]))
  c(adjusted = sum(c(1 - s$reference_pre, s$reference_pre) * diff), pre0 = diff[1L])
}

prepost_specs <- function(s, reporting = NULL) {
  arms <- colnames(s$post)
  post <- s$post
  weights <- c(1 - s$reference_pre, s$reference_pre)
  models <- list(
    adjusted = design_crossed(list(arm = arms, pre = c("incorrect", "correct")),
      between_subj = "arm", contrast = "treatment"),
    pre0 = design_crossed(list(arm = arms), between_subj = "arm", contrast = "treatment"))
  specs <- lapply(names(models), function(id) {
    all_pairs <- id == "adjusted"
    d <- models[[id]]
    cell_p <- if (all_pairs) as.vector(post) else post[1L, ]
    w <- if (all_pairs) c(-weights, weights) else c(-1, 1)
    g <- calibrate_dgp(d, cell_p, subj_sd = s$subj_sd, item_sd = s$item_sd)
    specify_target(g, "arm", scale = "pp", analysis_re = "intercept_only",
      prob_se_method = "joint_delta", control = target_control(contrast_weights = w),
      reporting = reporting)
  })
  names(specs) <- names(models)
  specs
}

prepost_sampler <- function(n_per_arm, n_item, s, specs) {
  subj_sd <- s$subj_sd
  item_sd <- s$item_sd
  pre_post_cor <- s$pre_post_cor
  # A balanced between-learner allocation is exchangeable under random sampling.
  n_subj <- 2 * n_per_arm
  trials <- data.frame(subj_id = rep(seq_len(n_subj), each = n_item),
    item_id = rep(seq_len(n_item), n_subj))
  arm <- as.integer(trials$subj_id > n_per_arm)
  function(i, offsets) {
    normals <- function() subj_sd * stats::rnorm(n_subj)[trials$subj_id] +
      item_sd * stats::rnorm(n_item)[trials$item_id]
    u <- normals()
    pre <- stats::rbinom(nrow(trials), 1L, stats::plogis(offsets$pre + u))
    v <- pre_post_cor * u + sqrt(1 - pre_post_cor^2) * normals()
    cell <- 1L + pre + 2L * arm
    trials$y <- stats::rbinom(nrow(trials), 1L, stats::plogis(offsets$post[cell] + v))
    pre0 <- pre == 0L
    rbind(prepost_fit(trials, cell, specs$adjusted, "adjusted", i),
      prepost_fit(trials[pre0, , drop = FALSE], 1L + arm[pre0], specs$pre0, "pre0", i))
  }
}

# Integrate the post random intercept distribution conditional on observed pre.
prepost_offsets <- function(s) {
  prev <- prepost_offsets_grid(s, 41L)
  for (nodes in c(81L, 161L, 321L)) {
    fine <- prepost_offsets_grid(s, nodes)
    if (max(abs(unlist(fine) - unlist(prev))) < 1e-7) return(prev)
    prev <- fine
  }
  cli::cli_abort("Pre/post population calibration did not stabilize for these SDs and transition probabilities.")
}

prepost_offsets_grid <- function(s, nodes) {
  q <- gh_quad_1d(nodes)
  z <- sqrt(s$subj_sd^2 + s$item_sd^2) * q$nodes
  intercept <- function(p, w) {
    bounds <- stats::qlogis(p) + c(-max(z) - 1, max(z) + 1)
    stats::uniroot(function(b) sum(w * stats::plogis(b + z)) - p, bounds, tol = 1e-11)$root
  }
  b <- intercept(s$pre_prob, q$weights)
  rho <- s$pre_post_cor
  pre_eta <- outer(b + rho * z, sqrt(1 - rho^2) * z, "+")
  p1 <- drop(stats::plogis(pre_eta) %*% q$weights)
  p0 <- 1 - p1
  if (any(p0 < sqrt(.Machine$double.eps))) p0 <- drop(stats::plogis(-pre_eta) %*% q$weights)
  w <- q$weights * cbind(p0, p1)
  w <- sweep(w, 2L, colSums(w), "/")
  eta <- s$post
  for (arm in seq_len(2L)) for (pre in seq_len(2L)) eta[pre, arm] <- intercept(s$post[pre, arm], w[, pre])
  list(pre = b, post = eta)
}

prepost_fit <- function(trials, cell, spec, id, i) {
  d <- spec$dgp$design
  n <- nrow(trials)
  row <- data.frame(replication = i, analysis = id, n_pairs = n,
    n_learners = length(unique(trials$subj_id)), n_items = length(unique(trials$item_id)),
    estimate_pp = NA_real_, se_pp = NA_real_, status = "insufficient cells or clusters")
  if (any(tabulate(cell, d$n_cells) == 0L) || row$n_learners < 2L || row$n_items < 2L) return(row)
  Z <- matrix(1, n, 1L)
  fit <- fit_via_cpp(trials, d$X_cells[cell, , drop = FALSE], Z, Z, matrix(0, n, 0L),
    0, 0L, TRUE, spec, FALSE, match(spec$effect_col, colnames(d$X_cells)))
  row$status <- fit$status
  if (!isTRUE(fit$converged)) return(row)
  p <- estimate_prob_effect_delta(fit$beta_full, fit$vcov_full, fit$Sigma_subj, fit$Sigma_item,
    NULL, d, 0, spec$contrast_weights, re_structure = "intercept_only",
    var_log_tau_subj = fit$var_log_tau_subj, var_log_tau_item = fit$var_log_tau_item,
    J_beta_theta = fit$J_beta_theta)
  if (valid_target_fit(fit$est, fit$se, fit$converged, fit$status, p$est, p$se, "pp")) {
    row$estimate_pp <- 100 * p$est
    row$se_pp <- 100 * p$se
    row$status <- "valid"
  } else if (identical(fit$status, "converged")) row$status <- "invalid target estimate or SE"
  row
}

prepost_report <- function(x) {
  s <- x$settings
  h <- x$handoff
  a <- x$summary
  low_coverage <- a$analysis[is.finite(a$coverage_hi) & a$coverage_hi < .95]
  protocol <- intersect(c("outcome", "timepoint", "comparison", "learners", "items", "analysis_set"), names(h))
  protocol <- protocol[!is.na(h[1, protocol])]
  lines <- sprintf(paste0("%s: %s. True treatment-minus-control difference %.2f pp, mean analyzed pairs %.1f. ",
    "%s Coverage %s, mean full 95%% interval width %.2f pp. ",
    "Zero exclusion %s."), a$analysis, h$baseline_use, a$truth_pp, a$mean_pairs,
    report_interval_yield(a$valid, a$attempted, a$coverage), report_mc_rate(a$coverage, a$valid, a$coverage_lo, a$coverage_hi), a$mean_width_pp,
    report_mc_rate(a$detection, a$attempted, a$detection_lo, a$detection_hi))
  paste(c(sprintf("One binary pretest and posttest on each of %d items for each of %d learners per arm.", s$n_item, s$n_per_arm),
    if (length(protocol)) paste(paste(protocol, unlist(h[1, protocol]), sep = " = "), collapse = ". "),
    sprintf("Pre-correct probability %g. Post probabilities (control, treatment): pre0 (%g, %g), pre1 (%g, %g).",
      s$pre_prob, s$post[1, 1], s$post[1, 2], s$post[2, 1], s$post[2, 2]),
    sprintf("Learner and item logit SDs %g and %g, with pre-post random-intercept correlation %g. The all-pair contrast uses fixed pre-correct weight %g.",
      s$subj_sd, s$item_sd, s$pre_post_cor, s$reference_pre),
    "Posttest models use a regularized logistic GLMM with crossed learner and item intercepts and marginal joint-delta SEs.", lines,
    if (length(low_coverage)) sprintf("Empirical coverage fell below 95%% even at the upper Monte Carlo bound for %s. Consider this when interpreting detection and interval width.", toString(low_coverage)),
    "Pre-incorrect means an observed incorrect response. Use percentage points for observed estimates and sampling SEs in the `handoff` table.",
    sprintf("Coverage and width use valid fits. Zero exclusion uses all replications. Brackets are 95%% Wilson Monte Carlo intervals. Seed %d.", s$seed)),
    collapse = "\n")
}

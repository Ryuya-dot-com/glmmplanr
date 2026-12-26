#' Control Settings for Calibration, Target Specification, and Optimization
#'
#' Use `plan_control(stage = "calibration")` to set calibration and testlet assumptions,
#' `plan_control(stage = "target")` for estimation and decision rules, and
#' `plan_control(stage = "search")` to set screening and verification budgets. Pass
#' each list to the corresponding function through its `control` argument.
#'
#' @param testlet_sd Optional numeric scalar or vector of conditional logit SDs
#'   for passages/testlets when `design$has_testlet` is `TRUE` (defaults to
#'   `0.5 * item_intercept_sd` if neither `testlet_sd` nor `testlet_prob_range`
#'   is supplied to [calibrate_dgp()]). When starting from coefficients,
#'   [dgp_from_parameters()] requires `testlet_sd` for testlet designs.
#' @param testlet_prob_range Optional central 95% accuracy range
#'   `c(low, high)` across passages in [calibrate_dgp()]. It sets the
#'   intercept SD from the width on the adjusted logit scale when
#'   `testlet_sd` is omitted.
#' @param participant_testlet_sd Conditional logit SD of an independent
#'   participant-by-passage intercept in the generating model. Use positive
#'   values to stress-test a passage-only analysis against residual local
#'   dependence (default `0`).
#' @param n_quad Integer number of 1D Gauss-Hermite quadrature nodes (initially
#'   `21L`, refined automatically up to `256L` for calibration if needed).
#'   Fitted marginal probabilities and derivatives use at least 42 nodes,
#'   increasing to 84 or 256 for larger fitted SDs. Bootstrap and Stan
#'   draws use at least 256 because their SDs vary across draws.
#' @param check_nsim Integer number of Monte Carlo draws per cell used for the
#'   prior-predictive check (default `4000L`).
#' @param seed Integer seed for the prior-predictive check (default `1L`). Use
#'   `NULL` to draw a master seed from the caller's random stream.
#'
#' @return A control list of class `"glmmplanr_calibrate_control"`,
#'   `"glmmplanr_target_control"`, or `"glmmplanr_optimize_control"`.
#' @examples
#' plan_control(stage = "calibration", testlet_sd = 0.45, participant_testlet_sd = 0.30)
#' plan_control(stage = "target", failure_policy = "effective", prob_boot = 99L)
#' plan_control(stage = "search", nsim_init = 40L, nsim_sensitivity = 0L)
#' @keywords internal
#' @usage NULL
#' @section Calibration arguments:
#' ```r
#' plan_control(stage = "calibration", testlet_sd = NULL,
#'   testlet_prob_range = NULL, participant_testlet_sd = 0, n_quad = 21L,
#'   check_nsim = 4000L, seed = 1L)
#' ```
calibrate_control <- function(
  testlet_sd = NULL,
  testlet_prob_range = NULL,
  participant_testlet_sd = 0,
  n_quad = 21L,
  check_nsim = 4000L,
  seed = 1L
) {
  if (!is.numeric(participant_testlet_sd) || length(participant_testlet_sd) != 1L ||
      !is.finite(participant_testlet_sd) || participant_testlet_sd < 0) {
    cli::cli_abort("{.arg participant_testlet_sd} must be a non-negative numeric scalar.")
  }
  if (!is.numeric(n_quad) || length(n_quad) != 1L || !is.finite(n_quad) ||
      n_quad < 1 || n_quad != floor(n_quad)) {
    cli::cli_abort("{.arg n_quad} must be a positive integer.")
  }
  if (!is.numeric(check_nsim) || length(check_nsim) != 1L || !is.finite(check_nsim) ||
      check_nsim < 1 || check_nsim != floor(check_nsim)) {
    cli::cli_abort("{.arg check_nsim} must be a positive integer.")
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      abs(seed) > .Machine$integer.max || seed != trunc(seed))) {
    cli::cli_abort("{.arg seed} must be NULL or a single finite integer.")
  }
  structure(
    list(
      testlet_sd = testlet_sd,
      testlet_prob_range = testlet_prob_range,
      participant_testlet_sd = as.numeric(participant_testlet_sd),
      n_quad = as.integer(n_quad),
      check_nsim = as.integer(check_nsim),
      seed = if (is.null(seed)) NULL else as.integer(seed)
    ),
    class = "glmmplanr_calibrate_control"
  )
}

#' @rdname calibrate_control
#' @param prob_estimand Estimand used for probability-difference (`"pp"` /
#'   `"prob"`) calculations: `"marginal"` (default, population-standardized
#'   G-computation over random effects) or `"conditional"` (at zero random
#'   effects).
#' @param contrast_weights Optional custom numeric vector of cell contrast
#'   weights of length `dgp$design$n_cells` (defaults to
#'   [cell_contrast_weights()]). These weights apply to probability summaries.
#'   Use `scale = "pp"` or `"prob"` to target that contrast. A logit target
#'   always uses the conditional coefficient selected by `effect`.
#' @param ci_assurance Target probability \eqn{\Pr(W \le w_{\max})} for AIPE
#'   interval width assurance (default `0.80`).
#' @param rope Numeric vector `c(low, high)` defining the Region of Practical
#'   Equivalence in units matching `scale` (defaults to `c(-0.18, 0.18)` on
#'   `"logit"`, `c(-3, 3)` on `"pp"`, or `c(-0.03, 0.03)` on `"prob"`).
#' @param failure_policy How non-converged or failed replications enter sample
#'   size pass/fail decisions: `"effective"` (default; failed fits count as `0`)
#'   or `"conditional"` (uses valid fits as the denominator and requires
#'   `valid_rate >= min_valid_rate`). This choice applies to detection,
#'   width attainment, their joint occurrence and ROPE exclusion.
#'   Coverage and mean width always summarize valid fits.
#' @param min_valid_rate Minimum acceptable proportion of valid converged fits
#'   when `failure_policy = "conditional"` (default `0.90`).
#' @param mc_conf_level Confidence level for Wilson Monte Carlo uncertainty
#'   intervals classifying borderline candidates as `"pass"`, `"indeterminate"`,
#'   or `"fail"` (default `0.95`; Morris et al., 2019).
#' @param stage1_engine Estimator for screening candidate designs
#'   before verification (`NULL` selects `"bayes_laplace"`
#'   for regularized/Bayesian primary engines and `"cpp_laplace"` otherwise).
#' @param stage1_re Random-effect covariance structure for initial
#'   screening. `"match"` (default) or `"uncorrelated"`.
#' @param on_singular Policy when maximum-likelihood fits hit a singular
#'   random-effects boundary: `"flag_and_compare"` (default), `"flag_only"`,
#'   `"reduce_corr"`, `"switch_bayes"` or `"invalidate"`. Only a converged
#'   singular fit triggers the policy. The last option excludes it from valid
#'   fits. Removing correlations can still leave a zero variance. Switching
#'   to regularized estimation changes the estimator. Validate the full rule.
#' @param corr_density Reference measure for the regularized correlation mode.
#'   `"fisher"` includes the Jacobians for Fisher-transformed partial
#'   correlations. `"matrix"` uses the LKJ density on the correlation matrix,
#'   requires `lkj_eta > 1` and can trade less shrinkage for higher variance.
#'   Log SDs use the same half-t density and Jacobian in both cases.
#' @param laplace_failure With `"bayes_laplace"`, `"invalidate"` keeps failed
#'   fits invalid. Set `"stan_hmc"` before simulation to retry numerical
#'   mode, score or curvature failures on the same data with Stan. Each
#'   retry uses four chains, 600 warmup and 1,000 sampling iterations per
#'   chain. This can be expensive. Intervals use posterior means and SDs
#'   after convergence checks. Data and bootstrap failures are ineligible.
#'   This mixed rule can differ from fitting every dataset with Stan.
#'   The observed-data diagnostics [check_influence()] and
#'   [check_robustness()] keep the specified estimator throughout and
#'   do not retry failed Laplace fits with Stan.
#' @param analysis_link Link function used in the analysis model: `"match_dgp"`
#'   (default) or `"logit"`.
#' @param lkj_eta Shape parameter \eqn{\eta} for the LKJ correlation prior in
#'   Stan and the transformed joint objective in `"bayes_laplace"` (default `2.0`).
#' @param prior_beta_sd SD of the zero-mean normal prior for non-intercept
#'   fixed effects in the Bayesian engines (default `2.5`). The intercept
#'   prior has SD `1.5 * prior_beta_sd`.
#' @param prior_tau_sd Scale parameter for the Half-Student-t(\eqn{\nu = 3})
#'   prior on random-effect SDs in `"stan_hmc"` and `"bayes_laplace"` (default
#'   `1.5`).
#' @param prob_boot Number of parametric bootstrap refits per marginal
#'   probability-scale replication when `prob_se_method = "bootstrap"` (default
#'   `99L`).
#' @usage NULL
#' @section Target arguments:
#' ```r
#' plan_control(stage = "target", prob_estimand = c("marginal", "conditional"),
#'   contrast_weights = NULL, ci_assurance = 0.80, rope = NULL,
#'   failure_policy = c("effective", "conditional"), min_valid_rate = 0.90,
#'   mc_conf_level = 0.95, stage1_engine = NULL,
#'   stage1_re = c("match", "uncorrelated"),
#'   on_singular = c("flag_and_compare", "flag_only", "reduce_corr",
#'                   "switch_bayes", "invalidate"),
#'   analysis_link = c("match_dgp", "logit"), lkj_eta = 2.0, prior_beta_sd = 2.5,
#'   prior_tau_sd = 1.5, prob_boot = 99L,
#'   corr_density = c("fisher", "matrix"),
#'   laplace_failure = c("invalidate", "stan_hmc"))
#' ```
target_control <- function(
  prob_estimand = c("marginal", "conditional"),
  contrast_weights = NULL,
  ci_assurance = 0.80,
  rope = NULL,
  failure_policy = c("effective", "conditional"),
  min_valid_rate = 0.90,
  mc_conf_level = 0.95,
  stage1_engine = NULL,
  stage1_re = c("match", "uncorrelated"),
  on_singular = c("flag_and_compare", "flag_only", "reduce_corr", "switch_bayes", "invalidate"),
  analysis_link = c("match_dgp", "logit"),
  lkj_eta = 2.0,
  prior_beta_sd = 2.5,
  prior_tau_sd = 1.5,
  prob_boot = 99L,
  corr_density = c("fisher", "matrix"),
  laplace_failure = c("invalidate", "stan_hmc")
) {
  prob_estimand <- match.arg(prob_estimand)
  failure_policy <- match.arg(failure_policy)
  stage1_re <- match.arg(stage1_re)
  on_singular <- match.arg(on_singular)
  corr_density <- match.arg(corr_density)
  laplace_failure <- match.arg(laplace_failure)
  analysis_link <- match.arg(analysis_link)

  if (!is.null(contrast_weights)) {
    if (!is.numeric(contrast_weights) || !is.null(dim(contrast_weights)) || length(contrast_weights) < 1L || any(!is.finite(contrast_weights))) {
      cli::cli_abort("{.arg contrast_weights} must be a finite numeric vector.")
    }
    if (!any(abs(contrast_weights) > 0)) {
      cli::cli_abort("At least one element of {.arg contrast_weights} must be non-zero.")
    }
    cw_nms <- names(contrast_weights)
    if (!is.null(cw_nms) && any(is.na(cw_nms) | !nzchar(trimws(cw_nms)))) {
      cli::cli_abort("Named {.arg contrast_weights} must name every element (or leave all elements unnamed).")
    }
  }
  if (!is.numeric(prob_boot) || length(prob_boot) != 1L || !is.finite(prob_boot) ||
      prob_boot < 2 || prob_boot > .Machine$integer.max || prob_boot != floor(prob_boot)) {
    cli::cli_abort("{.arg prob_boot} must be an integer of at least 2.")
  }
  for (scale_name in c("lkj_eta", "prior_beta_sd", "prior_tau_sd")) {
    value <- get(scale_name, inherits = FALSE)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0) {
      cli::cli_abort("{.arg {scale_name}} must be a finite positive scalar.")
    }
  }
  if (corr_density == "matrix" && lkj_eta <= 1)
    cli::cli_abort("A matrix-density mode requires lkj_eta > 1 to penalize singularity.")
  if (!is.numeric(ci_assurance) || length(ci_assurance) != 1L || is.na(ci_assurance) ||
      ci_assurance <= 0 || ci_assurance >= 1) {
    cli::cli_abort("{.arg ci_assurance} must lie strictly in (0, 1).")
  }
  if (!is.null(rope) && (!is.numeric(rope) || length(rope) != 2L || anyNA(rope) || rope[1L] >= rope[2L])) {
    cli::cli_abort("{.arg rope} must be a numeric vector c(low, high) with low < high.")
  }
  if (!is.numeric(min_valid_rate) || length(min_valid_rate) != 1L || is.na(min_valid_rate) ||
      min_valid_rate <= 0 || min_valid_rate > 1) {
    cli::cli_abort("{.arg min_valid_rate} must lie in (0, 1].")
  }
  if (!is.numeric(mc_conf_level) || length(mc_conf_level) != 1L || is.na(mc_conf_level) ||
      mc_conf_level <= 0.5 || mc_conf_level >= 1) {
    cli::cli_abort("{.arg mc_conf_level} must lie strictly in (0.5, 1).")
  }
  if (!is.null(stage1_engine)) {
    stage1_engine <- match.arg(
      stage1_engine,
      c("bayes_laplace", "cpp_laplace", "lme4", "lme4_fast", "glmmTMB", "stan_hmc")
    )
  }

  structure(
    list(
      prob_estimand = prob_estimand,
      contrast_weights = contrast_weights,
      ci_assurance = as.numeric(ci_assurance),
      assurance_supplied = !missing(ci_assurance),
      rope = rope,
      failure_policy = failure_policy,
      min_valid_rate = as.numeric(min_valid_rate),
      mc_conf_level = as.numeric(mc_conf_level),
      stage1_engine = stage1_engine,
      stage1_re = stage1_re,
      on_singular = on_singular,
      corr_density = corr_density,
      laplace_failure = laplace_failure,
      analysis_link = analysis_link,
      lkj_eta = as.numeric(lkj_eta),
      prior_beta_sd = as.numeric(prior_beta_sd),
      prior_tau_sd = as.numeric(prior_tau_sd),
      prob_boot = as.integer(prob_boot)
    ),
    class = "glmmplanr_target_control"
  )
}

#' @rdname calibrate_control
#' @param n_eval_init Number of space-filling initial lattice points evaluated
#'   during screening when `method = "surrogate_gp"` (default `16L`).
#' @param n_eval_adapt Number of adaptive contour-focused GP evaluations added
#'   after `n_eval_init` during screening (default `8L`).
#' @param nsim_init Number of Monte Carlo simulations per candidate during
#'   screening (default `80L`).
#' @param nsim_topup Pre-specified number of independent additional Monte Carlo
#'   replications for candidates still classed as `"indeterminate"`
#'   after verification (default `0L`).
#' @param topup_policy How top-up replications are evaluated when
#'   `nsim_topup > 0L`: `"independent"` (default, fresh batch with two-stage
#'   Bonferroni split) or `"pooled"` (exploratory, emits warning).
#' @param mc_adjustment Multiplicity adjustment applied to Wilson Monte
#'   Carlo intervals across verified candidates: `"none"` (default) or
#'   `"bonferroni"`. Before verification, a single-scenario surrogate
#'   search reserves up to two alternative designs and the largest design,
#'   capped at the grid size. All verification and top-up intervals use
#'   this same family size even when the search stops early. A full grid
#'   uses all designs. Multi-scenario plans count candidate-by-scenario pairs.
#' @param n_verify Initial number of candidates to verify after surrogate
#'   screening (default `4L`), capped at the number available. The search
#'   may verify additional candidates. A full grid verifies every candidate.
#' @param early_stop If `TRUE` (default), a verification batch with at least
#'   two candidates and `nsim_final >= 200L` can stop simulations early for
#'   futility. This does not introduce interim analyses into the study.
#' @param nsim_sensitivity Number of Monte Carlo simulations per level used to
#'   build the 3-level random-slope sensitivity table at the recommended design
#'   (default `200L`; set to `0L` to skip).
#'   Skipped automatically when all participant, item and testlet slope SDs
#'   are zero or no random-slope columns exist.
#' @param parallel_backend Parallel execution engine: `"auto"` (default),
#'   `"mirai"`, `"multicore"`, or `"sequential"`.
#' @usage NULL
#' @section Search arguments:
#' ```r
#' plan_control(stage = "search", n_eval_init = 16L, n_eval_adapt = 8L,
#'   nsim_init = 80L, nsim_topup = 0L, topup_policy = c("independent", "pooled"),
#'   mc_adjustment = c("none", "bonferroni"), n_verify = 4L, early_stop = TRUE,
#'   nsim_sensitivity = 200L,
#'   parallel_backend = c("auto", "mirai", "multicore", "sequential"))
#' ```
optimize_control <- function(
  n_eval_init = 16L,
  n_eval_adapt = 8L,
  nsim_init = 80L,
  nsim_topup = 0L,
  topup_policy = c("independent", "pooled"),
  mc_adjustment = c("none", "bonferroni"),
  n_verify = 4L,
  early_stop = TRUE,
  nsim_sensitivity = 200L,
  parallel_backend = c("auto", "mirai", "multicore", "sequential")
) {
  topup_policy <- match.arg(topup_policy)
  mc_adjustment <- match.arg(mc_adjustment)
  parallel_backend <- match.arg(parallel_backend)
  for (nm in c("n_eval_init", "n_eval_adapt", "nsim_init", "nsim_topup", "n_verify", "nsim_sensitivity")) {
    val <- get(nm, inherits = FALSE)
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val) || val < 0 || val != floor(val)) {
      cli::cli_abort("{.arg {nm}} must be a non-negative integer.")
    }
  }
  if (n_verify < 1L) {
    cli::cli_abort("{.arg n_verify} must be an integer of at least 1.")
  }
  if (nsim_init < 1L) {
    cli::cli_abort("{.arg nsim_init} must be an integer of at least 1.")
  }
  if (!rlang::is_bool(early_stop)) {
    cli::cli_abort("{.arg early_stop} must be TRUE or FALSE.")
  }

  structure(
    list(
      n_eval_init = as.integer(n_eval_init),
      n_eval_adapt = as.integer(n_eval_adapt),
      nsim_init = as.integer(nsim_init),
      nsim_topup = as.integer(nsim_topup),
      topup_policy = topup_policy,
      mc_adjustment = mc_adjustment,
      n_verify = as.integer(n_verify),
      early_stop = isTRUE(early_stop),
      nsim_sensitivity = as.integer(nsim_sensitivity),
      parallel_backend = parallel_backend
    ),
    class = "glmmplanr_optimize_control"
  )
}

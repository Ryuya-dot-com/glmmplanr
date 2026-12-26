#' Choose the Effect, Its Scale and the Study Goal
#'
#' @description
#' To detect an increase from 60% to 70% correct, use
#' `specify_target(dgp, "learning", scale = "pp", minimum = c(detection = .80))`.
#' Here `"learning"` is the factor in the design, 10 percentage points is
#' the assumed effect, and 80% is the desired power.
#'
#' Print the target before simulating. Check which condition is subtracted
#' and which scale is tested. The default `"logit"` targets a conditional
#' coefficient. An interaction on that scale can exist even when both
#' conditions show the same gain in percentage points.
#'
#' Interested in the difference **at one week**? Give the two week
#' cells weights -1 and +1 and the immediate cells weight 0.
#' Run `example("specify_target")` for a two-condition example followed
#' by a comparison at one week.
#'
#' @details
#' You can plan for detection, a narrow interval, both requirements, or
#' exclusion of a range of negligible effects. For probability differences,
#' express the same gain as 10 on the `"pp"` scale or 0.10 on the `"prob"` scale.
#'
#' For an initial grid search, set `prob_se_method = "joint_delta"`.
#' A surrogate search uses this approximation automatically for screening.
#' In either search, verification with the default bootstrap can take 99 refits
#' per simulated study. To check one selected pair with bootstrap intervals,
#' specify the final method and call [validate_design_point()] with a fresh seed.
#' [formula()] and [family()] give the planned model structure and analysis link.
#'
#' For a two-by-two interaction, compare the two simple differences in
#' percentage points. Equal differences can coexist with a nonzero logit
#' interaction. Choose `scale = "pp"` for a difference of accuracy differences.
#' Print the specification before running a search. Check which cells enter
#' the comparison, its sign, the interval level, and the uncertainty method.
#' At a single occasion, give the two cells weights +1 and -1 and set all
#' other weights to zero. A method coefficient can instead average across
#' occasions or refer to the baseline occasion, depending on the coding.
#' @param dgp A `"glmmplanr_dgp"` object produced by [calibrate_dgp()].
#' @param effect Character string naming the focal fixed effect (e.g.,
#'   `"exposure"`, `"spacing"`, or `"exposure:spacing"`). Both factor-level term
#'   labels and model-matrix column names (e.g., `"exposure1:spacing1"`) are
#'   accepted. If a name refers to different effects, specify the term
#'   (e.g., `"term=task1"`) or coefficient (`"column=task1"`) explicitly.
#'   For a design with no experimental factors, use `"(Intercept)"`.
#'   On the logit scale its null is a zero conditional intercept (probability
#'   0.5 for an ordinary logit at zero random effects). On the probability
#'   scale the one cell gives an absolute probability. Use `criterion = "ci_width"`
#'   for its precision, and confirm planned-condition coverage and width
#'   attainment via [validate_design_point()] or [evaluate_design_point()]
#'   (no zero-difference null applies). Variance components and individual
#'   scores require a separate analysis.
#' @param scale Scale of the target, its interval and any region of
#'   practical equivalence (ROPE). Probability targets use the weighted
#'   sum of the cell probabilities, marginal over random effects by default.
#'   A contrast can be negative even though each probability lies between zero and one.
#'   * `"logit"` (default) selects a conditional coefficient. With a fitted
#'     guessing floor, this coefficient refers to the latent logit above
#'     chance. It does not describe the log odds of an observed correct answer.
#'   * `"prob"` uses probability units. A gain from 0.60 to 0.70 is 0.10.
#'   * `"pp"` (or `"percentage_point"`) multiplies the probability target by
#'     100. The same gain is 10 percentage points.
#' @param ... Unused. Supply `minimum` by its full name.
#' @param minimum Optional named rates strictly between 0 and 1. Use
#'   `c(detection = .80)` for detection, `c(precision = .95)` for width,
#'   `c(detection = .80, precision = .95)` for two separate checks or
#'   `c(joint = .80)` for success on both in the same replication. State
#'   `scale` explicitly. For precision or joint success supply the full
#'   `ci_width` in those units. Omit `criterion`, `power_min` and
#'   `plan_control(stage = "target", ci_assurance = ...)` when using this argument.
#' @param criterion Evaluation objective:
#'   * `"power"`: Statistical power \eqn{\ge} `power_min`.
#'   * `"ci_width"`: Precision / AIPE criterion requiring the `(1 - alpha)`
#'     interval width to be \eqn{\le} `ci_width` with probability \eqn{\ge}
#'     `ci_assurance` (set in `plan_control(stage = "target")`).
#'   * `"both"`: Requires both statistical power \eqn{\ge} `power_min` and
#'     interval width criterion (`ci_width`), assessed separately.
#'   * `"joint"`: Probability of detecting the effect and meeting the width bound
#'     in the same replication must reach `power_min`.
#'   * `"rope"`: Probability that the `(1 - alpha)` interval excludes `rope`
#'     is \eqn{\ge} `power_min`.
#'   Probability-scale targets with weights of only one sign do not define a
#'   zero-difference null; use `"ci_width"` or an explicit `"rope"` for these
#'   targets. The region must overlap the attainable range of the target.
#'   Lapses restrict this range. Position-dependent rates are checked
#'   again on the actual schedule.
#'   Excluding a region does not establish equivalence. On either probability
#'   scale, `"power"`, `"both"` and `"joint"` require an attainable zero contrast.
#'   Weights of both signs are necessary but may be insufficient under guessing.
#' @param power_min Minimum target power (or ROPE exclusion probability),
#'   omitted for `criterion = "ci_width"`. For detection the
#'   default is `0.80`.
#' @param ci_width Maximum full width of the `(1 - alpha)` interval.
#'   Supply a finite positive number in the target units. For a desired
#'   half-width of 5 percentage points, use 10 on the `"pp"` scale or
#'   0.10 on the `"prob"` scale.
#' @param alpha Nominal two-sided test level, strictly between 0 and 0.5.
#'   The default of 0.05 gives a 95% interval. Detection means the interval
#'   excludes zero in either direction.
#' @param engine Primary estimation backend: `"bayes_laplace"` (default,
#'   a regularized Laplace approximation for planning, without posterior
#'   sampling). The built-in C++ engine supports both ordinary binary
#'   logit and `chance > 0` links. Other choices are `"cpp_laplace"`, `"lme4"`, `"lme4_fast"`,
#'   `"glmmTMB"`, or `"stan_hmc"`. Optional external backends
#'   (`"glmmTMB"`, `"stan_hmc"`) abort rather than silently falling back if
#'   unavailable or incompatible with `chance > 0`, ensuring numerical
#'   consistency. Unpenalized engines flag separation if all observed responses
#'   in any fixed-effect design cell are 0 or all are 1. For `"cpp_laplace"`
#'   and `"bayes_laplace"`, both fixed-effect and covariance scores
#'   must pass for free covariance fits, including bootstrap refits.
#'   With correlated random effects or a positive fitted guessing floor,
#'   the two sets of parameters share a Laplace objective. Analytical SEs
#'   use its full observed information. In regularized fits the mode is
#'   defined on log SDs and, by default, Fisher-transformed partial
#'   correlations. A matrix-density mode is optional. Both use
#'   half-t and LKJ priors with the corresponding Jacobians. The mode
#'   depends on the coordinates and generally differs from the posterior
#'   mean. Unpenalized
#'   fits use a free lower factor with a numerical variance floor of 1e-8
#'   and check positive variance directions. Local curvature can be unreliable
#'   near a boundary or with few errors. Check operating characteristics for
#'   the study design. Uncorrelated fits without guessing use diagonal log-SD
#'   propagation except when the native ML solver removes correlations
#'   from a maximal model. That refit uses full joint information.
#' @param analysis_re Random-effect structure of the fitted analysis model:
#'   `"match_dgp"` (default; automatically fits `"intercept_only"` if `dgp` has
#'   no non-zero random slopes, `"uncorrelated"` if slopes have zero
#'   correlations, or `"maximal"` otherwise), `"maximal"`, `"uncorrelated"`, or
#'   `"intercept_only"`. Automatic selection applies one structure across groups.
#'   Check `formula(spec)` when only some eligible slopes have positive SDs.
#' @param prob_se_method Standard-error method for marginal probability
#'   targets during verification. Stan HMC uses the posterior mean and SD
#'   with a normal approximation for either setting.
#'   * `"bootstrap"` (default): Parametric bootstrap refits (`prob_boot` draws
#'     in `plan_control(stage = "target")`) for each simulated study.
#'   * `"joint_delta"`: Analytical Gauss-Hermite delta method propagating joint
#'     uncertainty in fixed effects and variance components during screening
#'     and verification. Native correlated or guessing-adjusted fits include
#'     estimated covariances and their cross terms with the fixed effects.
#'     For `lme4`, `lme4_fast` and `glmmTMB`, missing log-SD variances are
#'     approximated by `1 / max(1, 0.8 * G)` for G observed groups, without
#'     fixed-effect/log-SD cross terms. Check coverage at the intended design.
#' @param control Control list created by `plan_control(stage = "target")` holding advanced
#'   settings (`prob_estimand`, `contrast_weights`, `ci_assurance`, `rope`,
#'   `failure_policy`, `min_valid_rate`, `mc_conf_level`, `stage1_engine`,
#'   `corr_density`, `laplace_failure`,
#'   `stage1_re`, `on_singular`, `analysis_link`, `lkj_eta`, `prior_beta_sd`,
#'   `prior_tau_sd`, `prob_boot`).
#' @param reporting Optional named list of protocol descriptions (one string
#'   per field) for the future evidence synthesis. See [synthesis_effect()]
#'   for field names. These descriptions accompany the numerical specification.
#' @return An S3 object of class `"glmmplanr_spec"`. Use `print(spec)` to
#'   check the comparison. For a [workload preview][summary.glmmplanr_spec],
#'   pass a positive planned count to `summary(spec, nsim = 500)`. Neither
#'   command runs the simulations.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80),
#'                        prob_se_method = "joint_delta")
#' print(spec)
#' # Expect instruction minus incidental learning, +10 percentage points.
#' # Enter the planned count per condition. This preview fits no models.
#' summary(spec, nsim = 500L)
#' # Next, compare allocations with optimize_sample_size().
#'
#' # In a separate study, each learner answers each word once, now or in a week.
#' timing <- design_crossed(list(method = c("A", "B"), time = c("now", "week")))
#' timed <- calibrate_dgp(timing, c(A_now = .45, A_week = .52,
#'                                  B_now = .71, B_week = .60),
#'                        subj_sd = .6, item_sd = .4)
#' week <- c(A_now = 0, A_week = -1, B_now = 0, B_week = 1)
#' # B minus A is 8 points at one week but 17 points averaged across times.
#' 100 * predict(timed, weights = week)
#' 100 * predict(timed, weights = cell_contrast_weights(timing, "method"))
#' # Aim for a 95% interval with half-width at most 6 points in 90% of studies.
#' weekly <- specify_target(
#'   timed, "method", scale = "pp", alpha = .05,
#'   minimum = c(precision = .90), ci_width = 2 * 6,
#'   prob_se_method = "joint_delta",
#'   control = plan_control(stage = "target", contrast_weights = week)
#' )
#' print(weekly)
#' # This sets a full-width target. Check its attainment for a chosen design.
#' @export
specify_target <- function(
  dgp,
  effect,
  scale = c("logit", "pp", "percentage_point", "prob"),
  criterion = c("power", "ci_width", "both", "rope", "joint"),
  power_min = 0.80,
  ci_width = NULL,
  alpha = 0.05,
  engine = c("bayes_laplace", "cpp_laplace", "lme4", "lme4_fast", "glmmTMB", "stan_hmc"),
  analysis_re = c("match_dgp", "maximal", "uncorrelated", "intercept_only"),
  prob_se_method = c("bootstrap", "joint_delta"),
  control = plan_control(stage = "target"),
  reporting = NULL,
  ..., minimum = NULL
) {
  if ("prob_boot" %in% ...names())
    cli::cli_abort("Set the number of draws with {.code control = plan_control(stage = 'target', prob_boot = 99L)}. Specify {.arg prob_se_method} here.")
  if (...length()) cli::cli_abort("Name {.arg minimum} and remove unused arguments.")
  if (!inherits(dgp, "glmmplanr_dgp")) {
    cli::cli_abort("{.arg dgp} must be a {.cls glmmplanr_dgp} object.")
  }
  if (!inherits(control, "glmmplanr_target_control")) {
    cli::cli_abort("{.arg control} must be created by {.code plan_control(stage = 'target')}.")
  }

  if (!is.null(minimum)) {
    if (missing(scale)) cli::cli_abort("State {.arg scale} explicitly with {.arg minimum}.")
    if (!missing(criterion) || !missing(power_min) || isTRUE(control$assurance_supplied) ||
        !identical(control$ci_assurance, .80))
      cli::cli_abort("Use {.arg minimum} alone to set rates. Omit criterion, power_min and ci_assurance.")
    keys <- names(minimum)
    if (!is.numeric(minimum) || !is.null(dim(minimum)) || !length(keys) ||
        anyDuplicated(keys) || !all(keys %in% c("detection", "precision", "joint")) ||
        any(!is.finite(minimum) | minimum <= 0 | minimum >= 1))
      cli::cli_abort("Name distinct detection, precision or joint rates strictly between zero and one.")
    if ("joint" %in% keys && length(keys) > 1L)
      cli::cli_abort("Use joint alone or specify separate rates.")
    if (any(keys %in% c("precision", "joint")) != !is.null(ci_width))
      cli::cli_abort("Supply {.arg ci_width} exactly when precision or joint success is required.")
    criterion <- if (length(keys) == 2L) "both" else
      switch(keys, detection = "power", precision = "ci_width", joint = "joint")
    if ("precision" %in% keys) control$ci_assurance <- minimum[["precision"]]
    if ("detection" %in% keys) power_min <- minimum[["detection"]]
    if ("joint" %in% keys) power_min <- minimum[["joint"]]
  } else if (identical(match.arg(criterion), "ci_width") && !missing(power_min)) {
    cli::cli_abort("For width alone, omit {.arg power_min}. Set {.code minimum = c(precision = .95)} with an explicit scale and no criterion, or set ci_assurance in plan_control(stage = 'target').")
  }

  engine_was_missing <- missing(engine)
  scale <- match.arg(scale)
  if (scale == "percentage_point") scale <- "pp"
  criterion <- match.arg(criterion)
  engine <- match.arg(engine)
  requested_analysis_re <- match.arg(analysis_re)
  analysis_re <- resolve_analysis_re(dgp, requested_analysis_re)
  prob_se_method <- match.arg(prob_se_method)

  prob_estimand <- control$prob_estimand
  contrast_weights <- control$contrast_weights
  ci_assurance <- control$ci_assurance
  rope <- control$rope
  failure_policy <- control$failure_policy
  min_valid_rate <- control$min_valid_rate
  mc_conf_level <- control$mc_conf_level
  stage1_engine <- control$stage1_engine
  stage1_re <- control$stage1_re
  on_singular <- control$on_singular
  analysis_link <- control$analysis_link
  lkj_eta <- control$lkj_eta
  prior_beta_sd <- control$prior_beta_sd
  prior_tau_sd <- control$prior_tau_sd
  prob_boot <- control$prob_boot

  chance_use <- if (analysis_link == "match_dgp") dgp$chance else 0.0

  resolved_stage1_re <- if (stage1_re == "uncorrelated" && analysis_re == "maximal") {
    "uncorrelated"
  } else {
    analysis_re
  }

  effect_col <- resolve_effect_column(dgp$design, effect)
  true_beta <- unname(dgp$beta[[effect_col]])
  c_weights <- if (is.null(contrast_weights)) coefficient_weights(dgp$design, effect_col) else
    align_cell_weights(dgp$design, contrast_weights, arg = "custom_weights")
  if (scale == "logit" && !is.null(contrast_weights) &&
      any(c_weights != coefficient_weights(dgp$design, effect_col))) {
    cli::cli_warn(c(
      "The logit target is the conditional coefficient for {.val {effect_col}}.",
      "i" = "{.arg contrast_weights} applies only to probability summaries. Use {.code scale = 'pp'} or {.code scale = 'prob'} to target that contrast."
    ))
  }
  null_st <- probability_contrast_null_status(dgp, c_weights, scale, prob_estimand)
  if (!null_st$ok && criterion %in% c("power", "both", "joint")) {
    is_abs <- all(is.finite(c_weights)) && all(c_weights >= -1e-12) && abs(sum(c_weights) - 1.0) <= 1e-8
    if (identical(null_st$kind, "single_sign") && is_abs) {
      cli::cli_abort("An absolute probability target has no between-condition null difference. Use {.code criterion = 'ci_width'} for precision or {.code scale = 'logit'} to test a zero conditional coefficient.")
    }
    if (identical(null_st$kind, "single_sign")) {
      cli::cli_abort("Probability-scale zero-exclusion criteria require contrast weights of both signs unless estimating an absolute probability with {.code criterion = 'ci_width'}.")
    }
    if (identical(null_st$kind, "numerical_boundary")) {
      cli::cli_abort(c(
        null_st$reason,
        "i" = "Zero-exclusion {.arg criterion} ({.val {criterion}}) is outside reliable double-precision calibration at this extreme weight ratio; rescale weights to a moderate ratio or use {.code criterion = 'ci_width'} / {.code 'rope'}."
      ))
    }
    cli::cli_abort(c(
      null_st$reason,
      "i" = "Zero-exclusion {.arg criterion} ({.val {criterion}}) is undefined when zero cannot occur under the model; use {.code criterion = 'ci_width'} or an attainable {.code 'rope'}."
    ))
  }
  true_prob_diff <- true_prob_effect(dgp, weights = c_weights, estimand = prob_estimand)
  true_effect_target <- switch(
    scale,
    logit = true_beta,
    prob = true_prob_diff,
    pp = true_prob_diff * 100.0
  )

  if (is.null(rope)) {
    if (criterion == "rope" && !null_st$ok) {
      cli::cli_abort(c(
        "This probability target has no usable zero-difference null.",
        "i" = "Specify an explicit region on the target scale with {.code plan_control(stage = 'target', rope = ...)} or use {.code criterion = 'ci_width'} for precision."
      ))
    }
    rope <- default_rope(scale)
  }

  if (!is.numeric(power_min) || length(power_min) != 1L || is.na(power_min) ||
      power_min <= 0 || power_min >= 1) {
    cli::cli_abort("{.arg power_min} must be a probability strictly in (0, 1).")
  }
  if (!is.null(ci_width) || criterion %in% c("ci_width", "both", "joint")) {
    if (is.null(ci_width) || !is.numeric(ci_width) || length(ci_width) != 1L ||
        !is.null(dim(ci_width)) || !is.finite(ci_width) || ci_width <= 0) {
      cli::cli_abort(
        "{.arg ci_width} must be a finite positive scalar (on {.val {scale}} scale) when {.arg criterion} is {.val {criterion}}."
      )
    }
    if (scale == "prob" && ci_width >= 2.0) {
      cli::cli_warn(
        "{.arg ci_width} = {ci_width} with {.code scale = 'prob'} exceeds 1.0; did you mean {.code scale = 'pp'} (percentage points)?"
      )
    }
  }
  if (!is.numeric(ci_assurance) || length(ci_assurance) != 1L || is.na(ci_assurance) ||
      ci_assurance <= 0 || ci_assurance >= 1) {
    cli::cli_abort("{.arg ci_assurance} must lie strictly in (0, 1).")
  }
  if (!is.numeric(rope) || length(rope) != 2L || anyNA(rope) || rope[1L] >= rope[2L]) {
    cli::cli_abort("{.arg rope} must be a numeric vector c(low, high) with low < high.")
  }
  check_rope_range(rope, dgp, c_weights, scale, criterion)
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 0.5) {
    cli::cli_abort("{.arg alpha} must be a significance level strictly in (0, 0.5).")
  }
  if (!is.numeric(min_valid_rate) || length(min_valid_rate) != 1L || is.na(min_valid_rate) ||
      min_valid_rate <= 0 || min_valid_rate > 1) {
    cli::cli_abort("{.arg min_valid_rate} must lie in (0, 1].")
  }
  if (!is.numeric(mc_conf_level) || length(mc_conf_level) != 1L || is.na(mc_conf_level) ||
      mc_conf_level <= 0.5 || mc_conf_level >= 1) {
    cli::cli_abort("{.arg mc_conf_level} must lie strictly in (0.5, 1).")
  }

  resolved_engine <- resolve_available_engine(
    engine, chance = chance_use, notify = !engine_was_missing
  )
  engine_fallback <- !identical(resolved_engine, engine)
  if (identical(control$laplace_failure, "stan_hmc")) {
    if (resolved_engine != "bayes_laplace")
      cli::cli_abort("Stan recovery requires a bayes_laplace primary analysis.")
    resolve_available_engine("stan_hmc", chance = chance_use, notify = FALSE)
  }
  if (identical(control$corr_density, "matrix") &&
      !(resolved_engine == "bayes_laplace" || on_singular == "switch_bayes"))
    cli::cli_abort("The correlation density applies only to regularized Laplace fits.")
  if (is.null(stage1_engine)) {
    stage1_engine <- if (resolved_engine %in% c("stan_hmc", "bayes_laplace")) {
      "bayes_laplace"
    } else {
      "cpp_laplace"
    }
  } else {
    stage1_engine <- resolve_available_engine(
      stage1_engine, chance = chance_use, notify = FALSE
    )
  }

  structure(
    list(
      dgp = dgp,
      effect_input = effect,
      reporting = validate_reporting(reporting),
      effect_col = effect_col,
      scale = scale,
      prob_estimand = prob_estimand,
      contrast_weights = c_weights,
      true_beta = true_beta,
      true_prob_diff = true_prob_diff,
      true_prob_diff_pp = true_prob_diff * 100.0,
      true_effect_target = true_effect_target,
      criterion = criterion,
      power_min = power_min,
      ci_width = ci_width,
      ci_assurance = ci_assurance,
      rope = rope,
      rope_explicit = !is.null(control$rope),
      alpha = alpha,
      failure_policy = failure_policy,
      min_valid_rate = min_valid_rate,
      mc_conf_level = mc_conf_level,
      requested_engine = engine,
      engine = resolved_engine,
      engine_fallback = engine_fallback,
      requested_stage1_engine = control$stage1_engine,
      stage1_engine = stage1_engine,
      requested_stage1_re = stage1_re,
      stage1_re = resolved_stage1_re,
      has_null_target = null_st$ok,
      on_singular = on_singular,
      corr_density = control$corr_density,
      laplace_failure = control$laplace_failure,
      requested_analysis_re = requested_analysis_re,
      analysis_re = analysis_re,
      analysis_link = analysis_link,
      lkj_eta = lkj_eta,
      prior_beta_sd = prior_beta_sd,
      prob_boot = as.integer(prob_boot),
      prob_se_method = prob_se_method,
      prior_tau_sd = prior_tau_sd
    ),
    class = "glmmplanr_spec"
  )
}

# A serialized specification can predate ambiguity and lapse checks.
check_stored_target <- function(spec, context = "") {
  col <- suppressMessages(resolve_effect_column(spec$dgp$design, spec$effect_input))
  if (!identical(col, spec$effect_col))
    cli::cli_abort("The stored effect no longer identifies the same coefficient. Rebuild the target.")
  if (spec$criterion == "rope")
    check_rope_range(spec$rope, spec$dgp, spec$contrast_weights, spec$scale, spec$criterion, context)
  invisible(TRUE)
}

resolve_effect_column <- function(design, effect) {
  if (!is.character(effect) || length(effect) != 1L || is.na(effect) || !nzchar(trimws(effect))) {
    cli::cli_abort("{.arg effect} must be a single non-empty character string.")
  }
  col_names <- checked_coefficient_names(design$X_cells)
  column_only <- startsWith(effect, "column=")
  term_only <- startsWith(effect, "term=")
  effect <- trimws(sub("^(column|term)=", "", effect))
  is_column <- !term_only && effect %in% col_names
  parts <- trimws(strsplit(effect, ":", fixed = TRUE)[[1L]])
  if (!column_only) for (term_lbl in names(design$effect_map)) {
    term_parts <- trimws(strsplit(term_lbl, ":", fixed = TRUE)[[1L]])
    if (length(parts) == length(term_parts) && setequal(parts, term_parts)) {
      cols <- design$effect_map[[term_lbl]]
      if (is_column && (length(cols) != 1L || cols[1L] != effect)) {
        cli::cli_abort(c(
          "Ambiguous effect {.val {effect}} names both a term and a different coefficient.",
          "i" = "Use {.val {paste0('term=', effect)}} or {.val {paste0('column=', effect)}}."
        ))
      }
      if (length(cols) > 1L) {
        cli::cli_inform(c(
          "i" = "Term {.val {effect}} spans {length(cols)} contrast columns ({.val {cols}}); targeting first column {.val {cols[1L]}}.",
          "i" = "Pass a specific column name in {.arg effect} to target another contrast."
        ))
      }
      return(cols[1L])
    }
  }
  if (is_column) return(effect)
  cli::cli_abort(c(
    "Effect {.val {effect}} not found in design.",
    "i" = "Available fixed-effect terms: {.val {names(design$effect_map)}}",
    "i" = "Available model-matrix columns: {.val {col_names}}"
  ))
}

has_cmdstan_backend <- function() {
  isTRUE(
    requireNamespace("cmdstanr", quietly = TRUE) &&
      !is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL))
  )
}

resolve_analysis_re <- function(dgp, requested_re) {
  if (!identical(requested_re, "match_dgp")) {
    return(requested_re)
  }
  if (!has_random_slopes(dgp)) {
    return("intercept_only")
  }
  has_corr <- function(R, tau) {
    if (is.null(R) || length(tau) <= 1L) return(FALSE)
    pos <- which(tau > 0)
    if (length(pos) <= 1L) return(FALSE)
    sub <- R[pos, pos, drop = FALSE]
    any(abs(sub[row(sub) != col(sub)]) > 1e-10)
  }
  if (has_corr(dgp$R_subj, dgp$tau_subj) ||
      has_corr(dgp$R_item, dgp$tau_item) ||
      (isTRUE(dgp$design$has_testlet) && has_corr(dgp$R_testlet, dgp$tau_testlet))) {
    "maximal"
  } else {
    "uncorrelated"
  }
}

resolve_available_engine <- function(engine, chance = 0.0, notify = TRUE) {
  if (engine == "glmmTMB") {
    if (chance > 0.0) {
      cli::cli_abort(c(
        "{.pkg glmmTMB} does not support custom guessing-adjusted links ({.code chance = {round(chance, 4)} > 0}).",
        "i" = "Choose {.code engine = 'bayes_laplace'}, {.code 'cpp_laplace'}, {.code 'lme4'}, or {.code 'stan_hmc'} for guessing links, or set {.code control = plan_control(stage = 'target', analysis_link = 'logit')} to test a canonical logit analysis."
      ))
    }
    if (!requireNamespace("glmmTMB", quietly = TRUE)) {
      cli::cli_abort(c(
        "{.code engine = 'glmmTMB'} requires the optional {.pkg glmmTMB} package (no silent fallback is performed so results stay numerically consistent).",
        "i" = "Install it with {.code install.packages('glmmTMB')} or select a built-in engine ({.code 'bayes_laplace'}, {.code 'cpp_laplace'}, or {.code 'lme4'})."
      ))
    }
    return("glmmTMB")
  }
  if (engine == "stan_hmc") {
    if (has_cmdstan_backend() || requireNamespace("rstan", quietly = TRUE)) {
      return(engine)
    }
    cli::cli_abort(c(
      "{.code engine = '{engine}'} requires a Stan backend ({.pkg cmdstanr} or {.pkg rstan}); no silent fallback to Laplace approximation is performed.",
      "i" = "Install {.pkg rstan} or {.pkg cmdstanr}, or explicitly select {.code engine = 'bayes_laplace'}."
    ))
  }
  engine
}

# Name simple comparisons only when the weights describe the stated means.
comparison_label <- function(w) {
  if (!length(names(w)) || any(!is.finite(w))) return(NULL)
  pos <- names(w)[w > 1e-12]
  neg <- names(w)[w < -1e-12]
  if (!length(pos) || !length(neg) ||
      any(abs(w[pos] - 1 / length(pos)) > 1e-12) ||
      any(abs(w[neg] + 1 / length(neg)) > 1e-12)) return(NULL)
  group <- function(nms) {
    if (length(nms) == 1L) nms else sprintf("mean(%s)", paste(nms, collapse = ", "))
  }
  paste(group(pos), "minus", group(neg))
}

# Simple differences are meaningful here only for an ordinary 2 by 2 contrast.
target_cells <- function(x) {
  d <- x$dgp$design
  if (d$n_cells > 8L || !is.null(x$dgp$trial_process)) return(NULL)
  p <- 100 * dgp_cell_probabilities(x$dgp, x$prob_estimand)
  cells <- paste(sprintf("%s %.2f%%", d$cells$cell_name, p), collapse = ", ")
  out <- sprintf("Cell probabilities (%s) %s", x$prob_estimand, cells)
  if (length(d$factors) != 2L || any(lengths(d$factors) != 2L) ||
      !grepl(":", x$effect_col, fixed = TRUE)) return(out)

  # Map by levels, independently of the order of rows in the design.
  a <- d$factors[[1L]]
  b <- d$factors[[2L]]
  id <- match(as.character(d$cells[[1L]]), a) + 2L * (match(as.character(d$cells[[2L]]), b) - 1L)
  idx <- order(id)
  if (any(abs(x$contrast_weights[idx] - c(1, -1, -1, 1)) > 1e-10)) return(out)
  delta <- p[idx[c(2L, 4L)]] - p[idx[c(1L, 3L)]]
  delta[abs(delta) < 1e-10] <- 0
  c(out, sprintf("%s minus %s at %s %+.2f pp and at %s %+.2f pp.",
                 a[2L], a[1L], b[1L], delta[1L], b[2L], delta[2L]),
    sprintf("Difference of differences (%s minus %s) %+.2f pp. Conditional interaction %+.4f logit.",
            b[2L], b[1L], x$true_prob_diff_pp, x$true_beta),
    if (x$scale == "logit") "This test targets the logit coefficient. For accuracy differences choose scale = 'pp'.")
}

slope_note <- function(x) {
  d <- x$dgp$design
  if (has_random_slopes(x$dgp)) {
    if (x$analysis_re == "intercept_only")
      return("The simulated effects vary across units. The analysis omits those slopes. Check false positives and coverage.")
  } else if (ncol(d$Z_subj_cells) > 1L || ncol(d$Z_item_cells) > 1L) {
    return("No random slopes are simulated. Check plausible variation in effects across participants or items.")
  }
  NULL
}

#' @rdname print.glmmplanr_design
#' @export
print.glmmplanr_spec <- function(x, ...) {
  cli::cli_h2("glmmplanr Target & Estimation Specification")
  unit_lbl <- switch(x$scale, logit = "logit", pp = "pp", prob = "prob")
  crit_desc <- switch(
    x$criterion,
    power = sprintf("Power >= %g%% (alpha = %g)", x$power_min * 100, x$alpha),
    ci_width = sprintf("Full width <= %g %s in at least %g%% of studies",
                       x$ci_width, unit_lbl, x$ci_assurance * 100),
    both = sprintf(
      "Separate rates: power >= %g%% and full width <= %g %s in at least %g%% of studies",
      x$power_min * 100, x$ci_width, unit_lbl, x$ci_assurance * 100
    ),
    joint = sprintf("Detection and full width <= %g %s in the same study at least %g%% of the time",
                    x$ci_width, unit_lbl, x$power_min * 100),
    rope = sprintf(
      "Interval excludes ROPE [%g, %g] %s in at least %g%% of studies",
      x$rope[1L], x$rope[2L], unit_lbl, x$power_min * 100
    )
  )
  p_kind <- prob_target_kind(x)
  probability_label <- switch(
    p_kind,
    absolute = "absolute probability",
    difference = "difference",
    weighted_contrast = "weighted contrast"
  )
  if (!is.null(x$dgp$trial_process)) {
    basis <- if (is.null(x$dgp$position_distribution)) "attentive first-trial" else "schedule-averaged"
    probability_label <- paste(basis, probability_label)
  }
  probability_value <- if (identical(p_kind, "absolute")) {
    sprintf("%.2f%%", x$true_prob_diff_pp)
  } else {
    sprintf("%+.2f pp", x$true_prob_diff_pp)
  }
  prob <- x$scale != "logit"
  label <- if (prob) comparison_label(x$contrast_weights)
  if (length(label)) cli::cli_text("Comparison: {label}")
  if (prob) {
    cli::cli_text("Target: {x$prob_estimand} {probability_label} = {probability_value}")
    if (x$scale == "prob") cli::cli_text("In probability units: {signif(x$true_effect_target, 6)}")
    if (x$scale == "pp") cli::cli_text("Unit: percentage points (pp)")
  } else {
    cli::cli_text("Target: conditional coefficient for {.val {x$effect_col}} = {round(x$true_beta, 4)} logit")
    cli::cli_text("Probability summary: {x$prob_estimand} {probability_label} = {probability_value}")
  }
  if (prob && !length(label)) {
    weights <- paste(sprintf("%s = %g", names(x$contrast_weights), x$contrast_weights), collapse = ", ")
    cli::cli_text("Cell weights: {weights}")
  }
  for (line in c(target_cells(x), slope_note(x))) cli::cli_text("{line}")
  if (x$criterion %in% c("power", "both", "joint") &&
      identical(detection_label(x), "Type I error"))
    crit_desc <- "Zero effect. Detection measures false positives. Specify a nonzero effect for power."
  cli::cli_text("Study interval: {signif(100 * (1 - x$alpha), 6)}% | Goal: {crit_desc}")
  cli::cli_text("{analysis_description(x)}")
  if (prob && x$prob_estimand == "marginal" && x$engine != "stan_hmc" &&
      identical(x$prob_se_method, "bootstrap"))
    cli::cli_text("Preview validation work before fitting with {.code summary(spec, nsim = 500L)}.")
  denominator <- if (x$failure_policy == "conditional") "valid fits only" else "all simulations"
  cli::cli_text("Rate denominator: {denominator} | Monte Carlo confidence: {signif(x$mc_conf_level * 100, 6)}%")
  cli::cli_text("Screening engine: {x$stage1_engine}")
  cli::cli_text("Model: {.code {deparse1(stats::formula(x))}}")
  invisible(x)
}

default_rope <- function(scale) {
  switch(scale, logit = c(-0.18, 0.18), prob = c(-0.03, 0.03), pp = c(-3, 3))
}

# Probability targets can have different attainable ranges across scenarios.
check_rope_range <- function(rope, dgp, weights, scale, criterion, context = "") {
  if (scale == "logit") return(TRUE)
  units <- if (scale == "pp") 100 else 1
  support <- probability_support(dgp, weights, envelope = TRUE)
  lower <- support$lower * units
  upper <- support$upper * units
  overlap <- rope[2L] > lower && rope[1L] < upper
  if (!overlap && criterion == "rope") {
    cli::cli_abort("{context}The ROPE must overlap the attainable target range ({lower} to {upper} on the {.val {scale}} scale).",
                   class = "glmmplanr_inapplicable_target")
  }
  overlap
}

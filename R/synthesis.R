#' Describe the Planned Effect for Evidence Synthesis
#'
#' Extracts the planned primary-study estimand from a specification or saved
#' GLMM plan. The assumptions describe a future analysis. After data collection,
#' report the observed estimate and its sampling standard error on this scale.
#' For a robust plan this uses the scenario identified in its selected row.
#'
#' @param x A fixed-word direct plan from `evaluate_design(type = "fixed_words")`, or
#'   a result of [specify_target()] or [optimize_sample_size()].
#' @details Supply protocol descriptions in the optional `reporting` list of
#'   [specify_target()]. The core fields are `outcome` (observation and scoring),
#'   `timepoint` (including the window), `comparison` (interventions and focal
#'   comparison), `learners`, `items` (source and scope of generalization), and
#'   `analysis_set` (eligibility, omissions, exclusions and missing responses).
#'   Use `study_id`, `cohort_id`, `effect_id`, `role` (primary or secondary),
#'   `adjustment` (covariates, centering, reference values or weighting),
#'   `related_effects` (overlap, shared controls, covariance and selection),
#'   `scale_link` (scale identification, anchors, linking and DIF),
#'   `standardization` (denominator, population and its uncertainty),
#'   `meaningful_difference` (include units) and `assumption_source` as needed.
#'   For effects that depend on baseline, state the unit (`baseline_unit`)
#'   and role (`baseline_use`). Include `baseline_stratum` and
#'   `reference_weights`. For a gain specify
#'   `gain_numerator` and `gain_denominator`, including the aggregation order
#'   and handling of zero denominators. These are reporting fields.
#'   For between-study sampling use `item_sampling` ("independent",
#'   "fixed_bank" or "shared_bank") and `participant_sampling` ("independent"
#'   or "overlapping"). Descriptions document the protocol. Writing a covariate,
#'   a scale link or an SD standardization here does not fit it or transform
#'   the numerical target. The computed contrast and unit govern the row.
#' @return A list with the coefficient, cell weights (in named cell order),
#'   coding scheme, factor contrast matrices (`level_codes`, with one row per
#'   level and one column per predictor contrast), unit, analysis link, target
#'   population, assumed value and reporting text. When the analysis
#'   forces an ordinary logit on data generated with a guessing floor, the
#'   corresponding analysis coefficient has no supplied true value. The
#'   generating value and both guessing floors remain available.
#'   On the logit scale the cell weights reconstruct the fitted coefficient
#'   from conditional cell linear predictors. On the response scale they apply
#'   to probabilities. Custom probability weights affect only response targets.
#'   `handoff` is one data-frame row per planned effect with its protocol,
#'   numerical definition, and empty observed-data fields including `yi` and
#'   `sei` (estimate and sampling SE in the indicated unit). Missing protocol
#'   information and unobserved results are stored as typed `NA` values.
#'   For a fixed-word direct plan, the result gives the marginal effect scale,
#'   unit, population, assumed value, reporting text, one `handoff` row per
#'   candidate, and the identified B words and their generating difficulties.
#' @examples
#' d <- design_crossed(list(teaching = c("usual", "new")))
#' g <- calibrate_dgp(d, c(usual = .50, new = .60), subj_sd = .4, item_sd = .3)
#' s <- specify_target(g, "teaching", scale = "pp")
#' effect <- synthesis_effect(s)
#' # The weights give new minus usual. The assumed difference is 10 points.
#' effect$weights
#' # After collection, enter the estimate and sampling SE in percentage points.
#' effect$handoff[c("unit", "assumed_value", "yi", "sei")]
#' @export
synthesis_effect <- function(x) {
  if (inherits(x, "glmmplanr_fixed_word")) {
    h <- x$handoff
    text <- sprintf("Report %s in Post accuracy and its sampling SE in percentage points, averaged over target learners and the fixed B words of each candidate.", h$comparison[1])
    return(list(scale = "pp", unit = h$unit[1], estimand = h$estimand[1], population = h$population[1],
      assumed_value = h$assumed_value[1], text = text, handoff = h, banks = x$banks))
  }
  if (inherits(x, "glmmplanr_result")) {
    opt <- x$optimal
    scenario <- as.character(opt$scenario)
    x <- if (length(scenario) == 1L && scenario %in% names(x$robust$specs)) {
      x$robust$specs[[scenario]]
    } else x$spec
    if (!is.null(x$dgp$trial_process) && NROW(opt) > 0L) {
      x <- schedule_target(x, generate_design_schedule(x$dgp$design, opt$n_subj, opt$n_item))
    }
  }
  if (!inherits(x, "glmmplanr_spec")) {
    cli::cli_abort("Supply a GLMM specification or GLMM planning result.")
  }
  check_stored_target(x)
  des <- x$dgp$design
  logit <- identical(x$scale, "logit")
  weights <- if (logit) coefficient_weights(des, x$effect_col) else x$contrast_weights
  unit <- switch(x$scale, pp = "percentage points", prob = "probability units", logit = "logit units")
  estimand <- if (logit) "conditional" else x$prob_estimand
  population <- if (estimand == "conditional") {
    "at zero random effects"
  } else {
    paste0("averaged over the modeled participant and item populations",
           if (isTRUE(des$has_testlet)) " and passage effects")
  }
  chance_fit <- if (identical(x$analysis_link, "logit")) 0 else x$dgp$chance
  link <- if (chance_fit == 0) "ordinary logit" else sprintf("logit above a guessing floor of %g", chance_fit)
  kind <- if (logit) paste("coefficient", x$effect_col) else prob_target_kind(x)
  active <- weights[abs(weights) > max(abs(weights)) * 1e-14]
  cells <- paste(sprintf("%+.6g * %s", active, names(active)), collapse = " ")
  if (length(active) == 2L && all(abs(sort(active) - c(-1, 1)) < 1e-14)) {
    cells <- sprintf("%s minus %s, computed as %s", names(which.max(active)), names(which.min(active)), cells)
  }
  codes <- lapply(names(des$contrasts), function(factor_name) {
    m <- des$contrasts[[factor_name]]
    vapply(seq_len(ncol(m)), function(j) {
      levels <- paste(sprintf("%s = %.6g", rownames(m), m[, j]), collapse = ", ")
      sprintf("%s (%s)", des$effect_map[[factor_name]][j], levels)
    }, character(1))
  })
  coding <- if (length(codes)) {
    sprintf("The %s coding uses %s.", des$contrast, paste(unlist(codes), collapse = ", "))
  } else "The fixed-effect model has only an intercept."
  assumed <- x$true_effect_target
  assumption <- sprintf("The assumed value is %.6g %s.", assumed, unit)
  if (!is.null(x$dgp$trial_process)) {
    basis <- if (logit || is.null(x$dgp$position_distribution)) "attentive responses on the first trial" else "the scheduled trial positions"
    assumption <- paste(assumption, sprintf("This value refers to %s.", basis))
  }
  if (logit && chance_fit != x$dgp$chance) {
    assumed <- NA_real_
    assumption <- sprintf(paste0("The generating coefficient is %.6g above a guessing floor of %g. ",
      "The corresponding ordinary-logit analysis coefficient needs separate calibration."),
      x$true_beta, x$dgp$chance)
  }
  reporting <- switch(x$scale,
    logit = sprintf(paste("With this coding, report the fitted coefficient %s and its sampling SE directly in logit units.",
      "To reconstruct the contrast under another coding, retain the fixed-effect estimates and their covariance matrix."), x$effect_col),
    prob = "Report the weighted sum of estimated cell probabilities and its sampling SE in probability units.",
    pp = paste("Report the weighted sum of estimated cell probabilities and its sampling SE in percentage points.",
      "Multiply both by 100 when converting from probability units."))
  text <- sprintf("For future meta-analysis, the planned %s %s is %s (%s, %s, %s). %s %s %s",
    estimand, kind, cells, if (logit) "cell linear predictors" else "cell probabilities",
    link, population, coding, assumption, reporting)
  protocol <- validate_reporting(x$reporting)
  core <- c("outcome", "timepoint", "comparison", "learners", "items", "analysis_set")
  metadata <- stats::setNames(lapply(reporting_fields, function(key) {
    if (is.null(protocol[[key]])) NA_character_ else protocol[[key]]
  }), reporting_fields)
  phrase <- function(key, prefix) if (!is.null(protocol[[key]])) paste(prefix, protocol[[key]])
  statement <- paste0(paste(c("The planned", estimand, "effect",
    phrase("outcome", "on"), phrase("timepoint", "at"), phrase("learners", "in"),
    phrase("items", "for items from"), phrase("comparison", "for"),
    sprintf("is %s (%s, %s)", cells, unit, population)), collapse = " "), ".")
  annotations <- setdiff(names(protocol), c("learners", "outcome", "timepoint", "comparison", "items"))
  notes <- if (length(annotations)) paste(paste(gsub("_", " ", annotations),
    unlist(protocol[annotations], use.names = FALSE), sep = " = "), collapse = ". ")
  missing_core <- setdiff(core, names(protocol))
  unspecified <- if (length(missing_core)) paste0("Protocol fields unspecified: ",
    toString(gsub("_", " ", missing_core)), ".")
  handoff <- data.frame(metadata, effect_col = x$effect_col, cell_contrast = cells,
    cell_weights = paste(sprintf("%s=%.17g", names(weights), weights), collapse = ", "),
    level_coding = coding, estimand = estimand, population = population, scale = x$scale,
    unit = unit, analysis_link = link, assumed_value = assumed, allocation = des$allocation,
    planned_formula = paste(deparse(stats::formula(x)), collapse = " "),
    planned_analysis = analysis_description(x), planned_ci_level = 1 - x$alpha,
    yi = NA_real_, sei = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
    observed_se_method = NA_character_, observed_ci_level = NA_real_, observed_ci_method = NA_character_,
    n_participants = NA_integer_, n_items = NA_integer_,
    n_trials = NA_integer_, actual_model = NA_character_, deviations = NA_character_,
    reconstruction_ref = NA_character_, observed_cell_probabilities = NA_character_,
    effect_covariance_ref = NA_character_, stringsAsFactors = FALSE)
  text <- paste(c(statement, notes, unspecified, text,
    if (any(c("gain_numerator", "gain_denominator") %in% names(protocol)))
      "The gain definition documents the protocol. The reporting template uses the stated model contrast and unit. A nonlinear relative gain requires a separate estimate and sampling SE.",
    sprintf("After collection enter yi = [estimate] and sei = [sampling SE], both in %s.", unit)),
    collapse = " ")
  list(effect_col = x$effect_col, weights = weights, coding = des$contrast, scale = x$scale,
       unit = unit, estimand = estimand, population = population, analysis_link = link,
       assumed_value = assumed, generating_value = x$true_effect_target,
       generating_chance = x$dgp$chance, analysis_chance = chance_fit, text = text,
       level_codes = des$contrasts, handoff = handoff, statement = statement)
}

reporting_fields <- c("study_id", "cohort_id", "effect_id", "role", "outcome", "timepoint",
    "comparison", "learners", "items", "analysis_set", "adjustment", "related_effects",
    "scale_link", "standardization", "meaningful_difference", "assumption_source",
    "item_sampling", "participant_sampling", "baseline_unit", "baseline_use",
    "baseline_stratum", "reference_weights", "gain_numerator", "gain_denominator")

validate_reporting <- function(x) {
  if (is.null(x) || identical(x, list())) return(list())
  if (!is.list(x) || is.data.frame(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
      !all(names(x) %in% reporting_fields)) {
    cli::cli_abort("Supply a uniquely named reporting list. Supported names: {toString(reporting_fields)}.")
  }
  for (key in names(x)) {
    value <- x[[key]]
    if (!is.character(value) || length(value) != 1L || !is.null(dim(value)) ||
        is.na(value) || !nzchar(trimws(value))) {
      cli::cli_abort("Reporting field {key} must contain a single nonempty string.")
    }
    x[[key]] <- trimws(unname(value))
  }
  if (!is.null(x$item_sampling) && !x$item_sampling %in% c("independent", "fixed_bank", "shared_bank"))
    cli::cli_abort("item_sampling must be independent, fixed_bank or shared_bank.")
  if (!is.null(x$participant_sampling) && !x$participant_sampling %in% c("independent", "overlapping"))
    cli::cli_abort("participant_sampling must be independent or overlapping.")
  x
}

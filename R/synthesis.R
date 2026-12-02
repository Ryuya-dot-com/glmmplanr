#' Describe the Planned Effect for Evidence Synthesis
#'
#' Extracts the planned primary-study estimand from a specification or saved
#' GLMM plan. The assumptions describe a future analysis. After data collection,
#' report the observed estimate and its sampling standard error on this scale.
#' For a robust plan this uses the scenario identified in its selected row.
#'
#' @param x A result of [specify_target()] or [optimize_sample_size()].
#' @return A list with the coefficient, cell weights (in named cell order),
#'   coding scheme, factor contrast matrices (`level_codes`, with one row per
#'   level and one column per predictor contrast), unit, analysis link, target
#'   population, assumed value and reporting
#'   text. When the analysis forces an ordinary logit on data generated with a
#'   guessing floor, the corresponding analysis coefficient has no supplied true
#'   value. The generating value and both guessing floors remain available.
#'   On the logit scale the cell weights reconstruct the fitted coefficient
#'   from conditional cell linear predictors. On the response scale they apply
#'   to probabilities. Custom probability weights affect only response targets.
#' @examples
#' d <- design_crossed(list(teaching = c("usual", "new")))
#' g <- calibrate_dgp(d, c(.5, .6), subj_sd = .4, item_sd = .3)
#' s <- specify_target(g, "teaching", scale = "pp")
#' synthesis_effect(s)
#' @export
synthesis_effect <- function(x) {
  if (inherits(x, "glmmplanr_result")) {
    scenario <- as.character(x$optimal$scenario)
    x <- if (length(scenario) == 1L && scenario %in% names(x$robust$specs)) {
      x$robust$specs[[scenario]]
    } else x$spec
  }
  if (!inherits(x, "glmmplanr_spec")) {
    cli::cli_abort("Supply a GLMM specification or GLMM planning result.")
  }
  des <- x$dgp$design
  logit <- identical(x$scale, "logit")
  weights <- if (logit) cell_contrast_weights(des, x$effect_col) else x$contrast_weights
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
  list(effect_col = x$effect_col, weights = weights, coding = des$contrast, scale = x$scale,
       unit = unit, estimand = estimand, population = population, analysis_link = link,
       assumed_value = assumed, generating_value = x$true_effect_target,
       generating_chance = x$dgp$chance, analysis_chance = chance_fit, text = text,
       level_codes = des$contrasts)
}

#' Use conditional coefficients from a binary mixed model
#'
#' Supply the model matrix coding used in the source study. Log-transform
#' odds ratios, take square roots of random-effect variances and include
#' the intercept. A fixed-effect SE is not a random-effect SD. The ordinary
#' binomial logit already specifies the response variation. Do not add the
#' latent logistic variance as another random effect.
#'
#' @param design A [design_crossed()] design. Alternatively,
#'   pass one `reference_data(kind = "study")` object as the sole source of coefficients,
#'   SDs, link and citation.
#' @param beta Named finite conditional logit coefficients, one per column of
#'   `design$X_cells`. Include explicit zeros for absent terms. Name order
#'   is immaterial. Names alone cannot establish matching contrast coding.
#' @param subj_sd,item_sd Participant and item SDs on the conditional logit
#'   scale. With a design, supply both. For each group, give its intercept SD
#'   or all SDs in the order of the columns of `design$Z_subj_cells` or
#'   `design$Z_item_cells`, respectively, or by name. With a study reference,
#'   omit these arguments and `beta`.
#' @param source Optional named list of non-empty strings. Record the
#'   source and any assumptions used to fill gaps in the report.
#'   For example, use `list(table = "Table 5")` to identify the table.
#' @param corr_structure Random-effect correlation or list as in [calibrate_dgp()].
#'   Defaults to zero. Use the same coding for slopes and intercepts as in
#'   the source model, including any centering.
#' @inheritParams calibrate_dgp
#' @return A `glmmplanr_dgp` with the supplied coefficients, integrated
#'   cell probabilities and optional `source` for [report_plan()].
#'   Scalar SDs specify intercepts only. With positive slopes, the
#'   default correlation is zero. For testlets, specify the testlet SD
#'   explicitly via `plan_control(stage = "calibration")`.
#' @examples
#' des <- design_crossed(list(mapping = c("one", "two")),
#'   between_item = "mapping", contrast = "treatment")
#' # Table 5 uses earlier global training as the reference. Bilingual code = 1.
#' # Multiply the baseline odds by 1.21, then by .57 for the second mapping.
#' g <- dgp_from_parameters(des,
#'   beta = c("(Intercept)" = log(8.50) + log(1.21), mapping2 = log(.57)),
#'   subj_sd = sqrt(1), item_sd = sqrt(.27),
#'   source = list(doi = "10.1017/S136672892510059X", table = "Table 5",
#'                 profile = "Global training, bilingual participants"))
#' g$target_cell_probs
#' @export
#' @section Parameter arguments:
#' ```r
#' dgp_from(from = "parameters", design, beta = NULL, subj_sd = NULL,
#'   item_sd = NULL, source = NULL, chance = 0, corr_structure = 0,
#'   control = plan_control(stage = "calibration"), trial_process = NULL)
#' ```
dgp_from_parameters <- function(design, beta = NULL, subj_sd = NULL, item_sd = NULL,
                                source = NULL, chance = 0, corr_structure = 0,
                                control = plan_control(stage = "calibration"), trial_process = NULL) {
  focal <- NULL
  if (inherits(design, "glmmplanr_study")) {
    if (!is.null(beta) || !is.null(subj_sd) || !is.null(item_sd) ||
        !is.null(source) || !missing(corr_structure) ||
        !is.numeric(chance) || length(chance) != 1L || !isTRUE(chance == 0)) {
      cli::cli_abort("For custom parameters, pass the study's {.code $design} and document your assumptions.")
    }
    beta <- design$beta
    subj_sd <- design$subj_sd
    item_sd <- design$item_sd
    source <- design$source
    focal <- design$effect
    design <- design$design
  }
  if (!inherits(design, "glmmplanr_design"))
    cli::cli_abort("Supply a design or a reference from {.code reference_data(kind = 'study')}.")
  cols <- colnames(design$X_cells)
  if (!is.numeric(beta) || !is.null(dim(beta)) || any(!is.finite(beta)) ||
      anyDuplicated(names(beta)) || !setequal(names(beta), cols)) {
    cli::cli_abort("{.arg beta} must give one finite conditional logit for each column {.val {cols}} by name.")
  }
  check_parameter_source(source)
  if (design$has_testlet && inherits(control, "glmmplanr_calibrate_control") &&
      is.null(control$testlet_sd))
    cli::cli_abort("Specify {.arg testlet_sd} in {.code plan_control(stage = 'calibration')} for this design.")
  g <- build_calibrated_dgp(design, beta_input = beta[cols], chance = chance,
    subj_sd = subj_sd, item_sd = item_sd, corr_structure = corr_structure,
    control = control, trial_process = trial_process)
  g$source <- source
  g$focal_effect <- focal
  g
}

check_parameter_source <- function(source) {
  if (!is.null(source) && (!is.list(source) || is.data.frame(source) || !length(source) ||
      is.null(names(source)) || anyNA(names(source)) || any(!nzchar(trimws(names(source)))) ||
      anyDuplicated(names(source)) ||
      !all(vapply(source, function(x) rlang::is_string(x) && nzchar(trimws(x)), logical(1))))) {
    cli::cli_abort("{.arg source} must be a uniquely named list of non-empty strings.")
  }
}

parameter_description <- function(dgp) {
  src <- dgp$source
  p <- dgp$pilot
  changes <- dgp$scenario_changes
  if (is.null(src) && is.null(p) && is.null(changes)) return(NULL)
  paste(c(
    if (length(src)) sprintf("Parameter source (%s).",
      paste(sprintf("%s = %s", names(src), unlist(src, use.names = FALSE)), collapse = ", ")),
    if (length(p$formula)) sprintf("%s: %s.",
      if (identical(p$from, "pilot")) "New pilot model" else "Supplied model", p$formula),
    if (length(p$n_pairs)) sprintf(
      "Observed participant-item pairs: %d. Planned presentations per assigned pair: %d.",
      p$n_pairs, dgp$design$trials_per_pair),
    if (length(p)) sprintf(paste("Pilot fit (%s) used %d participants, %d items and %d trials.",
      "Fitted marginal probabilities were %s. %s Pilot estimation uncertainty was not propagated."),
      p$engine, p$n_subj, p$n_item, p$n_trials, format_cell_probs(p$fitted_probs),
      if (is.null(p$replacement)) "Planning started from the fitted effects." else
        sprintf("Planning replaced them with %s and retained the fitted covariance matrices.",
                format_cell_probs(p$replacement))),
    if (length(changes)) sprintf("Scenario assumptions (%s).", paste(changes, collapse = ", "))
  ), collapse = " ")
}

format_cell_probs <- function(x) paste(sprintf("%s = %.5g", names(x), x), collapse = ", ")

parameter_report <- function(dgp, specs) {
  if (!length(specs)) return(parameter_description(dgp))
  unlist(lapply(names(specs), function(label) {
    text <- parameter_description(specs[[label]]$dgp)
    if (length(text)) sprintf("Scenario %s. %s", label, text)
  }), use.names = FALSE)
}

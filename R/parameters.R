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
#' @param beta Named finite conditional logits, one per column of
#'   `design$X_cells`. Include explicit zeros for absent terms. Name order
#'   is immaterial. Names alone cannot establish matching contrast coding.
#' @param source Optional named list of non-empty strings, for example
#'   `list(doi = "10.1017/S136672892510059X", table = "Table 5")`.
#'   Include assumptions for any quantities absent from the report.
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
#' g <- dgp_from(from = "parameters", des,
#'   beta = c("(Intercept)" = log(8.50) + log(1.21), mapping2 = log(.57)),
#'   subj_sd = sqrt(1), item_sd = sqrt(.27),
#'   source = list(doi = "10.1017/S136672892510059X", table = "Table 5",
#'                 profile = "Global training, bilingual participants"))
#' g$target_cell_probs
#' @keywords internal
#' @usage NULL
#' @section Parameters arguments:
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

#' Project a published word-learning GLMM onto a planned factorial design
#'
#' Monaghan, Olsthoorn, Mallinson and Chan (2026, first online in 2025),
#' Bilingualism: Language and Cognition, 29, 1029-1039.
#' The original binary logit uses participant and word random intercepts
#' and no guessing floor. The published and independently refitted estimates
#' concern the same participants and words.
#'
#' @param id Study identifier `"monaghan_2026"`.
#' @param table `"S2"` for training blocks 1-3, `"4"` for all four blocks
#'   or `"5"` for the common final block. Table 5 omits the interaction.
#' @param block Observed block number for the new profile. Defaults to
#'   block 2 for Tables S2 and 4, or block 4 for Table 5.
#' @param language Language background fixed at the original numeric code
#'   1 (bilingual) or 2 (monolingual).
#' @param estimates Use rounded printed values or the independent public-data
#'   refit. Compare both sets of estimates in `parameters`.
#' @return A `glmmplanr_study` for `dgp_from(from = "parameters")`. `parameters`
#'   retains both sets of odds ratios, variances and interaction test statistics.
#'   `beta` incorporates the numeric block and language offsets in the intercept.
#'   `effect` selects the mapping-by-training interaction for Tables S2 and 4,
#'   and the mapping coefficient for Table 5. The new design balances word
#'   types and uses one response per participant-word pair. The source used
#'   four one-label and twelve two-label words, with eight and four trials
#'   per word per block respectively in the archived data.
#' @references \doi{10.1017/S136672892510059X},
#'   [study data](https://osf.io/mdth6/) and [analysis](https://osf.io/t7z2j/).
#' @examples
#' study <- reference_data(kind = "study", "monaghan_2026")
#' g <- dgp_from(from = "parameters", study)
#' g$target_cell_probs
#' scenarios <- scenario_dgps(g, effect_multiplier = c(half = .5, reported = 1))
#' specify_target(g, effect = study$effect, scale = "logit")
#' @keywords internal
#' @usage NULL
#' @section Study arguments:
#' ```r
#' reference_data(kind = "study", id, table = "S2", block = NULL,
#'   language = c("bilingual", "monolingual"),
#'   estimates = c("reported", "refit"))
#' ```
study_reference <- function(id, table = "S2", block = NULL,
                            language = c("bilingual", "monolingual"),
                            estimates = c("reported", "refit")) {
  if (!identical(id, "monaghan_2026"))
    cli::cli_abort("Available study ID is {.val monaghan_2026}.")
  if (!rlang::is_string(table) || !table %in% c("S2", "4", "5"))
    cli::cli_abort("Choose {.arg table} from 'S2', '4' or '5'.")
  language <- match.arg(language)
  estimates <- match.arg(estimates)
  blocks <- switch(table, S2 = 1:3, "4" = 1:4, "5" = 4L)
  if (is.null(block)) block <- if (table == "5") 4L else 2L
  if (!is.numeric(block) || length(block) != 1L || !block %in% blocks)
    cli::cli_abort("For Table {table}, choose {.arg block} from {.val {blocks}}.")
  pars <- utils::read.csv(system.file("extdata", "monaghan.csv",
                                      package = "glmmplanr", mustWork = TRUE))
  pars <- pars[pars$table == table, ]
  values <- stats::setNames(pars[[estimates]], pars$term)
  or <- values[pars$stat == "OR"]
  code <- if (language == "bilingual") 1 else 2
  baseline <- log(or[["(Intercept)"]]) + code * log(or[["bilingual_monolingual"]])
  if (table != "5") baseline <- baseline + block * log(or[["block_number"]])
  beta <- c("(Intercept)" = baseline, mapping2 = log(or[["mapping_oneortwotwo"]]),
            training2 = log(or[["local_globallocal"]]),
            "mapping2:training2" = if (table == "5") 0 else
              log(or[["mapping_oneortwotwo:local_globallocal"]]))
  des <- design_crossed(list(mapping = c("one", "two"), training = c("global", "local")),
                        between_item = "mapping", between_subj = "training",
                        contrast = "treatment")
  source <- list(study = "Monaghan et al. (2026)", doi = "10.1017/S136672892510059X",
                 table = paste("Table", table),
                 estimates = if (estimates == "reported") "published rounded values" else
                   "independent refit of OSF data mdth6",
                 profile = sprintf("block %d, %s (code %d)", block, language, code),
                 design = "balanced word types, one response per participant and word")
  if (table == "5")
    source$interaction <- "omitted in the final model, set to zero on the logit scale"
  structure(list(id = id, parameters = pars, design = des, beta = beta,
                 subj_sd = sqrt(values[["participant"]]), item_sd = sqrt(values[["Word"]]),
                 effect = if (table == "5") "mapping" else "mapping:training",
                 source = source), class = "glmmplanr_study")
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

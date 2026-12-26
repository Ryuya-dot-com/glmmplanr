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
#' study <- reference_data(kind = "study", id = "monaghan_2026")
#' g <- dgp_from(from = "parameters", design = study)
#' g$target_cell_probs
#' # Halve the conditional interaction. The marginal contrast need not halve.
#' scenarios <- scenario_dgps(g, effect_multiplier = c(half = .5, reported = 1))
#' vapply(scenarios, function(x) coef(x)[["mapping2:training2"]], numeric(1))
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

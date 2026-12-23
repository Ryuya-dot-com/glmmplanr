# Reject wrong-mode fields before evaluating them. R otherwise allows
# partial argument matching inside the selected implementation.
select_mode <- function(key, choices, fields, skip = 0L) {
  if (!is.character(key) || length(key) != 1L || !is.null(dim(key)) ||
      is.na(key) || !key %in% names(choices))
    cli::cli_abort("Choose exactly one mode from {.val {names(choices)}}.")
  fn <- choices[[key]]
  allowed <- names(formals(fn))
  if (skip) allowed <- allowed[-seq_len(skip)]
  named <- fields[nzchar(fields)]
  unexpected <- setdiff(named, allowed)
  if (length(unexpected) || anyDuplicated(named))
    cli::cli_abort("Use each argument once for {.val {key}}. Valid names are {.val {allowed}}.")
  fn
}

#' Choose Settings for One Step of a GLMM Plan
#'
#' @param stage Supply the complete stage name. Use `"calibration"` for
#'   testlet or quadrature settings, `"target"` for an analysis or decision,
#'   and `"search"` for search and verification budgets.
#' @param ... Named settings for one stage. See [control settings][calibrate_control] for the
#'   three groups of settings. Use full argument names.
#' @return A stage-specific control object to pass as `control`.
#' @examples
#' plan_control(stage = "target", prob_boot = 9)
#' plan_control(stage = "search", nsim_sensitivity = 0)
#' @export
plan_control <- function(..., stage) {
  if (missing(stage)) cli::cli_abort("Set stage to calibration, target or search.")
  if (...length() && (is.null(...names()) || any(!nzchar(...names()))))
    cli::cli_abort("Name each control setting explicitly.")
  fn <- select_mode(stage, list(calibration = calibrate_control, target = target_control,
                                search = optimize_control), ...names())
  fn(...)
}

#' Choose a Source of Reference Assumptions
#'
#' @param kind Use `"study"` for published coefficients or a matched
#'   refit, or `"task"` for descriptive model fits for a given task.
#' @details The study ID is `"monaghan_2026"`. Choose `estimates = "reported"`
#'   for printed estimates or `"refit"` for the public-data refit.
#'   Use `reference_data(kind = "task")` to list task and format choices.
#'   Its `item_sd` describes between-item variation. Individual Rasch
#'   difficulties and booklet assignments require separate data.
#' @param ... Study arguments are `id`, `table`, `block`, `language` and
#'   `estimates` (see [study settings][study_reference]). Task filters are `task`
#'   and `format` (see [task filters][parameter_reference]).
#' @return A study reference or a data frame of task-specific assumptions.
#' @examples
#' reference_data(kind = "task", task = "3afc")
#' ref <- reference_data(kind = "study", id = "monaghan_2026")
#' @export
reference_data <- function(..., kind) {
  if (missing(kind)) cli::cli_abort("Set kind to study or task.")
  fn <- select_mode(kind, list(study = study_reference, task = parameter_reference), ...names())
  fn(...)
}

#' Build a Planning Model from Coefficients, Trial Data or a Fitted Model
#'
#' @param from Use `"parameters"` for conditional logits, `"pilot"` for
#'   individual pilot trials or `"fit"` for an existing fitted model.
#' @details `"pilot"` fits a new model from the design factors and two random
#'   intercepts. Check its formula before using the predictions. Supply one
#'   row per binary trial, with participant and item identifiers. Aggregate
#'   test scores and partial credit cannot recover individual responses.
#'   For an adjusted model or random slopes, start from `"fit"`.
#' @param ... For parameters, pass a study reference as `design`, or a
#'   design and `beta`, `subj_sd`, `item_sd`. See [coefficient inputs][dgp_from_parameters].
#'   For pilot trials supply `data` and `design`. For a fitted model supply
#'   `fit` and `design`. See [pilot and fitted model inputs][dgp_from_fit] for the supported models.
#' @return A calibrated planning model. For marginal probabilities start
#'   with [calibrate_dgp()] instead.
#' @examples
#' ref <- reference_data(kind = "study", id = "monaghan_2026")
#' g <- dgp_from(from = "parameters", design = ref)
#' predict(g)
#' @export
dgp_from <- function(..., from) {
  if (missing(from)) cli::cli_abort("Set from to parameters, pilot or fit.")
  fn <- select_mode(from, list(parameters = dgp_from_parameters, pilot = dgp_from_pilot,
                               fit = dgp_from_fit), ...names())
  fn(...)
}

#' Evaluate a Fixed-Word, Pretest, Independent-Study or Sequential Design
#'
#' @param type Choose the sampling and analysis design explicitly.
#' @param ... Arguments specific to the selected design. The links below
#'   give the assumptions, optional arguments and worked examples.
#' @details
#' * `"fixed_words"` uses `designs` with the reference and comparison
#'   group sizes and two word counts. Inference concerns fixed words.
#'   See [fixed-word assumptions][evaluate_fixed_word_design].
#' * `"prepost"` uses `n_per_arm`, `n_item`, `pre_prob`, `post_pre0` and
#'   `post_pre1` for repeated observations. See [pretest assumptions][evaluate_prepost_design].
#' * `"meta"` uses `spec` and `studies` for independent fitted studies.
#'   See [independent-study assumptions][evaluate_meta_design].
#' * `"prepost_meta"` uses the pretest plan `x` and `studies`. See
#'   [pretest synthesis][evaluate_prepost_meta_design] for independence requirements.
#' * `"sequential"` uses `spec`, `looks` and `n_item` to plan interim
#'   analyses. See [interim analyses][evaluate_sequential_design].
#' @return The selected design's result with its own assumptions and
#'   denominators. Use `summary()` to inspect the results.
#' @examples
#' sizes <- data.frame(n_reference = 12, n_comparison = 12, words_a = 4, words_b = 4)
#' result <- evaluate_design(type = "fixed_words", designs = sizes, nsim = 3)
#' summary(result)
#' @export
evaluate_design <- function(..., type) {
  if (missing(type))
    cli::cli_abort("Set type to fixed_words, prepost, meta, prepost_meta or sequential.")
  fn <- select_mode(type, list(fixed_words = evaluate_fixed_word_design,
    prepost = evaluate_prepost_design, meta = evaluate_meta_design,
    prepost_meta = evaluate_prepost_meta_design, sequential = evaluate_sequential_design),
    ...names())
  fn(...)
}

#' Plan Rasch Precision for a Fixed Bank or New Samples of Items
#'
#' @param bank Required sampling scope. With `"fixed"` the same true
#'   difficulties recur across replications even if item estimates are
#'   regularized. With `"sampled"` both people and items are sampled.
#' @details For a fixed bank supply one Rasch difficulty in logits per item.
#'   A 2PL model with varying discriminations requires a separate decision
#'   about whether a Rasch model is appropriate. For a limit that applies to
#'   every item, use `max_error = c(difficulty_max_abs_error = 0.4)`.
#'   The `difficulty` target uses root mean square error across items.
#'   `items_per_subject` sets the number drawn independently for each person.
#'   This draw can produce different item sets from a study with fixed booklets.
#'   Check `summary(generate_design_schedule(...))` before running the plan.
#' @param ... For a fixed bank, supply `item_difficulties`, `n_subj`
#'   and `max_error`. For sampled items use `dgp`, `designs` and `max_error`.
#'   See [fixed bank][plan_rasch_fixed_bank] and [sampled items][plan_rasch_precision] for the
#'   supported engines, measurement scale and failure handling.
#' @return A Rasch precision plan for the specified sampling scope.
#' @examples
#' d <- design_crossed(list(), allocation = "crossed", items_per_subject = 30)
#' summary(generate_design_schedule(d, 100, 50))
#' x <- plan_rasch(bank = "fixed", item_difficulties = seq(-1, 1, length.out = 6),
#'                 n_subj = 24, max_error = c(difficulty = .8), nsim = 2)
#' summary(x)
#' @export
plan_rasch <- function(..., bank) {
  if (missing(bank)) cli::cli_abort("Set bank to fixed or sampled explicitly.")
  fn <- select_mode(bank, list(fixed = plan_rasch_fixed_bank,
                              sampled = plan_rasch_precision), ...names())
  fn(...)
}

#' Convert Conditional Logits, Probabilities and Random-Effect Ranges
#'
#' @param to `"logit"` converts `p` to a conditional linear predictor.
#'   `"probability"` converts `eta` to response probability. `"sd"` converts
#'   `prob_range` to a logit SD. `"range"` converts `sd` at a conditional
#'   `intercept` to a probability interval.
#' @param ... Supply the corresponding input. All conversions accept
#'   `chance`. The range and SD conversions accept `ci_level`.
#'   See [response link][mafc_qlogis], [range to SD][prob_range_to_sd] and [SD to range][sd_to_prob_range].
#' @return A numeric vector on the requested scale.
#' @examples
#' eta <- convert_scale(to = "logit", p = .7, chance = 1/3)
#' convert_scale(to = "probability", eta = eta, chance = 1/3)
#' @export
convert_scale <- function(..., to) {
  if (missing(to)) cli::cli_abort("Choose a destination scale with {.arg to}.")
  fn <- select_mode(to, list(logit = mafc_qlogis, probability = mafc_plogis,
                             sd = prob_range_to_sd, range = sd_to_prob_range), ...names())
  fn(...)
}

#' Continue a Saved Search or Change the Allocation Preference
#'
#' @param object A result from [optimize_sample_size()] or [plan_effect_range()].
#' @param action Required. For a sample size search, `"rerank"` uses the
#'   existing results and `"topup"` runs additional simulations. For an
#'   effect range, `"screen"` advances a preview and `"verify"` independently
#'   checks the screen. Only one action is performed per call.
#' @param ... Name all arguments. For reranking specify `prefer`.
#'   For additional simulations specify `nsim_extra`. See [selection preferences][switch_preference]
#'   and [additional replications][topup_verification] for details. For a range, see
#'   [plan_effect_range()] for the test levels and parallel options.
#' @return A new result of the same class. The supplied object is unchanged.
#' @examples
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' update(plan, action = "rerank", prefer = "fewer_items", verbose = FALSE)
#' @name update_planning
#' @importFrom stats update
NULL

#' @rdname update_planning
#' @export
update.glmmplanr_result <- function(object, ..., action) {
  if (missing(action)) cli::cli_abort("Choose action = 'rerank' or 'topup'.")
  if (...length() && (is.null(...names()) || any(!nzchar(...names()))))
    cli::cli_abort("Name each update argument.")
  fn <- select_mode(action, list(rerank = switch_preference, topup = topup_verification),
                    ...names(), 1L)
  needed <- if (action == "rerank") "prefer" else "nsim_extra"
  if (!needed %in% ...names()) cli::cli_abort("Specify {.arg {needed}} explicitly.")
  fn(object, ...)
}

#' @rdname update_planning
#' @export
update.glmmplanr_range <- function(object, ..., action) {
  if (missing(action)) cli::cli_abort("Choose action = 'screen' or 'verify'.")
  if (...length() && (is.null(...names()) || any(!nzchar(...names()))))
    cli::cli_abort("Name each update argument.")
  fn <- select_mode(action, list(screen = screen_effect_range, verify = verify_effect_range),
                    ...names(), 1L)
  fn(object, ...)
}

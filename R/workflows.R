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
#' Start with the defaults. Use `control` only for additional settings
#' at one stage. For example, `stage = "target"` sets the analysis method's
#' options and `stage = "search"` sets the simulation budget.
#'
#' To choose the interval method, pass `prob_se_method` to [specify_target()].
#' Use `plan_control(stage = "target", prob_boot = 99L)` to set the number of
#' refits per study for the bootstrap.
#'
#' @param stage Supply the complete stage name. Use `"calibration"` for
#'   testlet or quadrature settings, `"target"` for an analysis or decision,
#'   and `"search"` for search and verification budgets.
#' @param ... Named settings for one stage. See [control settings][calibrate_control] for the
#'   three groups of settings. Use full argument names.
#' @return A stage-specific control object to pass as `control`.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' # These counts preview the workload. No studies or refits run here.
#' settings <- plan_control(stage = "target", prob_boot = 9L)
#' spec <- specify_target(dgp, "learning", scale = "pp", control = settings)
#' summary(spec, nsim = 20L)
#' # At most 2 conditions x 20 studies x 9 primary bootstrap refits = 360.
#' @inheritSection calibrate_control Calibration arguments
#' @inheritSection calibrate_control Target arguments
#' @inheritSection calibrate_control Search arguments
#' @export
plan_control <- function(..., stage) {
  if ("prob_se_method" %in% ...names())
    cli::cli_abort("Set {.arg prob_se_method} in {.fn specify_target}. Use {.code plan_control(stage = 'target', prob_boot = 99L)} to set the number of bootstrap draws.")
  if (missing(stage)) cli::cli_abort("Set stage to calibration, target or search.")
  if (...length() && (is.null(...names()) || any(!nzchar(...names()))))
    cli::cli_abort("Name each control setting explicitly.")
  fn <- select_mode(stage, list(calibration = calibrate_control, target = target_control,
                                search = optimize_control), ...names())
  fn(...)
}

#' Choose a Source of Reference Assumptions
#'
#' Project coefficients from a published study onto a new design, or
#' filter task summaries for plausible sensitivity analyses. Check the
#' scoring, allocation and link before transferring any values.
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
#' # Compare the observed fraction correct with the fitted marginal probability.
#' task <- reference_data(kind = "task", task = "3afc")
#' task[c("format", "observed", "cell_probs", "chance")]
#' # Project a different study onto a balanced design with no guessing floor.
#' ref <- reference_data(kind = "study", id = "monaghan_2026")
#' predict(dgp_from(from = "parameters", design = ref))
#' @inheritSection study_reference Study arguments
#' @inheritSection parameter_reference Task arguments
#' @export
reference_data <- function(..., kind) {
  if (missing(kind)) cli::cli_abort("Set kind to study or task.")
  fn <- select_mode(kind, list(study = study_reference, task = parameter_reference), ...names())
  fn(...)
}

#' Build a Planning Model from Coefficients, Trial Data or a Fitted Model
#'
#' For argument completion, use [dgp_from_parameters()] for coefficients,
#' [dgp_from_pilot()] for trial data or [dgp_from_fit()] for a fitted model.
#' Each takes the same inputs as the corresponding mode below.
#'
#' Choose `from = "parameters"` for model coefficients, `"pilot"` for a new
#' fit to individual responses or `"fit"` to use an existing fitted model.
#' For expected average accuracy in each condition use [calibrate_dgp()].
#'
#' @param from Use `"parameters"` for conditional logits, `"pilot"` for
#'   individual pilot trials or `"fit"` for an existing fitted model.
#' @details `"pilot"` fits a new model from the design factors and two random
#'   intercepts. Check its formula before using the predictions. Supply one
#'   row per binary trial, with participant and item identifiers. Aggregate
#'   test scores and partial credit cannot recover individual responses.
#'   The fitted-model route supports compatible random slopes. Predictors
#'   that vary within a design cell cannot be recovered from its cell mean.
#'   Check the model restrictions in [dgp_from_fit()] before using this route.
#' @param ... For parameters, pass a study reference as `design`, or a
#'   design and `beta`, `subj_sd`, `item_sd`. See [coefficient inputs][dgp_from_parameters].
#'   For pilot trials supply `data` and `design`. For a fitted model supply
#'   `fit` and `design`. See [pilot and fitted model inputs][dgp_from_fit] for the supported models.
#' @return A planning model. Check its implied probabilities with `predict()`
#'   and inspect its assumptions with [check_dgp()].
#' @examples
#' # Published coefficients. Inspect implied probabilities before planning.
#' ref <- reference_data(kind = "study", id = "monaghan_2026")
#' published <- dgp_from(from = "parameters", design = ref)
#' predict(published)
#'
#' # Pilot data. Each row records one participant's binary answer to an item.
#' # Use all responses from the first 48 participants for this illustration.
#' pilot <- subset(lme4::VerbAgg, id %in% levels(id)[1:48])
#' pilot <- transform(pilot, y = r2 == "Y")
#' head(pilot[c("id", "item", "situ", "y")])
#' des <- design_crossed(list(situ = c("other", "self")), "between_item")
#' fitted_pilot <- dgp_from(from = "pilot", data = pilot, design = des,
#'                          participant = "id", item = "item", response = "y")
#' predict(fitted_pilot)
#' # Consider a smaller effect too. A single pilot fit can be optimistic.
#' @inheritSection dgp_from_fit Pilot arguments
#' @inheritSection dgp_from_fit Fit arguments
#' @inheritSection dgp_from_parameters Parameter arguments
#' @export
dgp_from <- function(..., from) {
  if (missing(from)) cli::cli_abort("Set from to parameters, pilot or fit.")
  fn <- select_mode(from, list(parameters = dgp_from_parameters, pilot = dgp_from_pilot,
                               fit = dgp_from_fit), ...names())
  fn(...)
}

#' Evaluate a Fixed-Word, Pretest, Independent-Study or Sequential Design
#'
#' Choose the study structure with `type`. Use `"fixed_words"` for a
#' specified set of words or `"sequential"` for planned interim analyses.
#' For one ordinary crossed study at fixed participant and item counts,
#' start with [validate_design_point()].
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
#' # Fixed words. Three simulations per condition illustrate the output only.
#' sizes <- data.frame(n_reference = 12, n_comparison = 12, words_a = 4, words_b = 4)
#' result <- evaluate_design(type = "fixed_words", designs = sizes, nsim = 3)
#' rates <- summary(result)
#' # Compare valid intervals with attempts before interpreting coverage.
#' rates[c("condition", "attempted", "valid", "detected", "covered", "coverage")]
#' # For staged recruitment, run example("analyze_sequential_look").
#' @inheritSection evaluate_fixed_word_design Fixed words arguments
#' @inheritSection evaluate_prepost_design Pretest and posttest arguments
#' @inheritSection evaluate_meta_design Meta arguments
#' @inheritSection evaluate_prepost_meta_design Arguments for pretest and posttest meta-analysis
#' @section Sequential arguments:
#' ```r
#' evaluate_design(type = "sequential", spec, looks, n_item, nsim = 200L,
#'   seed = 2026L, spending = c("obrien_fleming", "pocock", "equal"),
#'   timing = NULL, futility_z = NULL, drift_action = c("defer", "warn"))
#' ```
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
#' Are you calibrating the same bank each time? Choose `bank = "fixed"`.
#' If you would draw a new set of items for the next study, choose
#' `bank = "sampled"`. Decide whether precision must hold on average or
#' for every item before specifying `max_error`.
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
#'   This sampling scheme does not enforce fixed booklets.
#'   Check `summary(generate_design_schedule(...))` before running the plan.
#' @param ... For a fixed bank, supply `item_difficulties`, `n_subj`
#'   and `max_error`. For sampled items use `dgp`, `designs` and `max_error`.
#'   See [fixed bank][plan_rasch_fixed_bank] and [sampled items][plan_rasch_precision] for the
#'   supported engines, measurement scale and failure handling.
#' @return A Rasch precision plan for the specified sampling scope.
#' @examples
#' # Each of 24 examinees answers all six fixed items.
#' difficulties <- seq(-1, 1, length.out = 6)
#' design <- design_crossed(list(), allocation = "crossed")
#' summary(generate_design_schedule(design, 24, length(difficulties)))
#'
#' # The error limit is 0.8 logits for the root mean square across the bank.
#' # Use difficulty_max_abs_error to limit the largest individual error.
#' plan <- plan_rasch(bank = "fixed", item_difficulties = difficulties,
#'                    n_subj = 24, max_error = c(difficulty = .8), nsim = 5)
#' summary(plan)
#' # Even five successes in five attempts leave a wide Monte Carlo interval.
#' # Read the joint row before judging whether the design meets the target.
#' @inheritSection plan_rasch_fixed_bank Fixed arguments
#' @inheritSection plan_rasch_precision Sampled arguments
#' @export
plan_rasch <- function(..., bank) {
  if (missing(bank)) cli::cli_abort("Set bank to fixed or sampled explicitly.")
  fn <- select_mode(bank, list(fixed = plan_rasch_fixed_bank,
                              sampled = plan_rasch_precision), ...names())
  fn(...)
}

#' Convert Conditional Logits, Probabilities and Random-Effect Ranges
#'
#' Convert a probability for a given participant and item to the model's
#' linear predictor, or reverse that conversion. With a guessing floor
#' `chance`, the adjusted logit is `log((p - chance) / (1 - p))`.
#' For averages over learners and words use [calibrate_dgp()].
#'
#' A range describes variation in a conditional probability as one normal
#' random intercept varies. To recover the same range from its SD, use the
#' same floor and interval mass and supply the midpoint of the two adjusted
#' logits as `intercept`. See [range to SD][prob_range_to_sd] for an example.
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
#' # A three-choice model with a fixed one-third guessing floor
#' eta <- convert_scale(to = "logit", p = .70, chance = 1/3)
#' eta
#' # Use the same floor to recover the original 70% probability.
#' convert_scale(to = "probability", eta = eta, chance = 1/3)
#' @inheritSection mafc_qlogis Logit arguments
#' @inheritSection mafc_qlogis Probability arguments
#' @inheritSection prob_range_to_sd SD arguments
#' @inheritSection sd_to_prob_range Range arguments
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
#'   existing results and `"topup"` adds simulations for unresolved search
#'   decisions. Neither action replaces [validate_design_point()]. For an
#'   effect range, `"screen"` advances a preview and `"verify"` independently
#'   checks the screen. Only one action is performed per call.
#' @param ... Name all arguments. For reranking specify `prefer`.
#'   For additional simulations specify `nsim_extra`. See [selection preferences][switch_preference]
#'   and [additional replications][topup_verification] for details. For a range, see
#'   [plan_effect_range()] for the test levels and parallel options.
#' @return A new result of the same class. The supplied object is unchanged.
#' @examples
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' revised <- update(plan, action = "rerank", prefer = "fewer_items", verbose = FALSE)
#' # Reranking changes the preference while retaining the simulation results.
#' revised$optimal[c("n_subj", "n_item", "decision_status")]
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

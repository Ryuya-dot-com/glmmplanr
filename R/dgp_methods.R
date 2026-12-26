#' Predict Responses in the Calibrated Conditions
#'
#' @param object A model from [calibrate_dgp()] or [dgp_from()].
#' @param newdata Optional data frame with one column, `cell_name`, containing
#'   existing condition names in the requested order. Omit for all conditions.
#' @param type `"marginal"` averages over random effects, `"conditional"`
#'   sets random effects to zero, and `"link"` returns the corresponding
#'   fixed linear predictor before applying the guessing-adjusted link.
#' @param weights Optional named contrast vector. With weights, return
#'   the weighted sum in probability units. Multiply by 100 for percentage
#'   points. Do not combine with newdata or the link scale.
#' @param schedule For a model with [trial_process()], supply both an
#'   unchanged schedule and named `weights`. The contrast averages over
#'   scheduled trials within each cell, including any carryover and lapses.
#'   For attentive first-trial probabilities use `summary(object)$cell_diagnostics`.
#'   The link scale and `newdata` are unavailable with a trial process.
#' @param ... Unused.
#' @return Named cell values or one numeric contrast implied by the planning assumptions.
#'   These values do not estimate power,
#'   performance for a specific learner, or a sampling interval.
#' @examples
#' d <- design_crossed(list(method = c("restudy", "retrieval")))
#' g <- calibrate_dgp(d, c(restudy = .6, retrieval = .7), subj_sd = .8, item_sd = .6)
#' predict(g)
#' predict(g, type = "conditional")
#' # The marginal gain is .10, or 10 percentage points.
#' predict(g, weights = cell_contrast_weights(d, "method"))
#' @importFrom stats predict
#' @export
predict.glmmplanr_dgp <- function(object, newdata = NULL,
                                  type = c("marginal", "conditional", "link"), ...,
                                  weights = NULL, schedule = NULL) {
  if (...length()) cli::cli_abort("Remove unsupported prediction arguments.")
  type <- match.arg(type)
  if (!is.null(object$trial_process) && is.null(schedule))
    cli::cli_abort("Supply weights and a schedule for a trial process.")
  if (!is.null(weights)) {
    if (type == "link" || !is.null(newdata) || is.null(names(weights)) || !is.null(dim(weights)))
      cli::cli_abort("Use a named vector of weights on the probability scale, without newdata.")
    return(true_prob_effect(object, weights, type, schedule))
  }
  if (!is.null(schedule)) cli::cli_abort("Supply weights with a schedule.")
  out <- switch(type, marginal = object$achieved_cell_probs,
    conditional = mafc_plogis(object$mu_cells, object$chance), link = object$mu_cells)
  if (is.null(newdata)) return(out)
  if (!is.data.frame(newdata) || !identical(names(newdata), "cell_name") ||
      !is.character(newdata$cell_name) || !is.null(dim(newdata$cell_name)) ||
      any(!newdata$cell_name %in% names(out)))
    cli::cli_abort("Supply only cell_name with existing character cell labels.")
  out[newdata$cell_name]
}

#' Simulate Trial Data for One or More Studies
#'
#' @param object A model from [calibrate_dgp()] or [dgp_from()].
#' @param nsim Positive integer number of studies.
#' @param seed Optional integer seed for a reproducible local stream.
#'   With `NULL` the simulation advances the current stream.
#' @param ... Unused. Name all schedule arguments.
#' @param schedule An unchanged schedule from [generate_design_schedule()].
#'   Supply either a schedule or both sample counts. The simulations
#'   share one assignment and draw fresh random effects and responses.
#' @param n_subj,n_item Participant and bank counts if no schedule is supplied.
#' @return A list of `nsim` data frames. Use `[[1]]` for one study.
#'   Each frame contains observed trials, a binary response `y`, subject,
#'   item and cell identifiers, and the design factors. Dropout and attrition
#'   can produce different row counts in different studies.
#' @examples
#' d <- design_crossed(list(method = c("restudy", "retrieval")))
#' g <- calibrate_dgp(d, c(restudy = .6, retrieval = .7), subj_sd = .8, item_sd = .6)
#' trials <- simulate(g, n_subj = 8, n_item = 4, seed = 9)[[1]]
#' head(trials[c("subj", "item", "method", "y")])
#' @importFrom stats simulate
#' @export
simulate.glmmplanr_dgp <- function(object, nsim = 1L, seed = NULL, ...,
                                   schedule = NULL, n_subj = NULL, n_item = NULL) {
  if (...length()) cli::cli_abort("Name schedule or both n_subj and n_item.")
  nsim <- validate_positive_int(nsim, "nsim")
  if (!is.null(seed)) {
    seed <- validate_integer_seed(seed)
    if (uses_box_muller())
      return(isolated_seeded_call("simulate.glmmplanr_dgp", environment(), match.call()))
  }
  if (is.null(schedule)) {
    if (is.null(n_subj) || is.null(n_item))
      cli::cli_abort("Supply schedule or both n_subj and n_item.")
    schedule <- generate_design_schedule(object$design, n_subj, n_item)
  } else {
    if (!is.null(n_subj) || !is.null(n_item))
      cli::cli_abort("Omit sample counts when supplying a schedule.")
    validate_schedule_for_design(schedule, object$design)
  }
  draw <- function() lapply(seq_len(nsim), function(i) draw_dgp_trials(object, schedule))
  if (is.null(seed)) draw() else with_rng_stream(seed, draw())
}

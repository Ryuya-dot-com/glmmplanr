#' Plan repeated responses with practice, fatigue and decaying memory
#'
#' Use with [optimize_correlation()]. Calibration and the fixed target refer
#' to a fresh item at the start of the task. For each scheduled response the
#' conditional logit above the guessing floor gains four terms. With encounter
#' number r for the participant and item, target column x, and overall position
#' t, their predictors are log2(r), x * log2(r), (t - 1)/100 and
#' (previous correctness - 0.5) * 2^(-gap / half_life). The last predictor
#' uses the preceding response to this item by this participant, zero at
#' first exposure. The gap is the difference in scheduled positions.
#'
#' @param learning Logit change per doubling of exposure number at x = 0.
#' @param differential Change in the target slope per doubling. It remains
#'   active under the null of zero initial direct effect.
#' @param fatigue Logit change per 100 previous responses, usually negative.
#' @param memory Logit contrast between prior success and failure at zero gap.
#' @param half_life Positive memory half-life in response positions.
#' @param fit_half_life Prespecified half-life for analysis. Vary it to
#'   investigate misspecification. Decay is not learned from the outcomes.
#' @param adjust Estimate all active history coefficients. FALSE omits
#'   all four predictors for a sensitivity comparison on the same responses.
#' @details
#' The sequential likelihood includes each first response and conditions
#' each later response on observed history inside the random-effect integral.
#' History coefficients are shared across participants and items. With
#' `adjust = TRUE` and no repeated pairs, only the position effect is fitted.
#' Participants may drop out before answering any items.
#' Missing individual responses would require integrating unobserved history
#' and are rejected. This model assumes a single session without resets.
#' The memory coefficient measures an association conditional on the random
#' effects and other predictors. An earlier correct answer could be a guess.
#' Neither this association nor a position effect establishes a causal mechanism.
#' If a joint score stalls, the native fit restarts once from the final
#' estimates using the same model and convergence criteria. The restarted
#' indicator records this for the final model.
#' Use a separate simulation for lapse mixtures or other [trial_process()]
#' mechanisms.
#' @return A set of generation and analysis assumptions for the optimizer.
#' @examples
#' h <- repetition_process(learning = .3, differential = .1, fatigue = -.15,
#'                         memory = .8, half_life = 60)
#' # At a gap of 60 positions, the prior correct versus incorrect contrast
#' # on the logit scale above the guessing floor is 0.4.
#' h$memory * 2^(-60 / h$half_life)
#' @export
repetition_process <- function(learning, differential, fatigue, memory, half_life,
                               fit_half_life = half_life, adjust = TRUE) {
  pars <- list(learning = learning, differential = differential, fatigue = fatigue,
               memory = memory, half_life = half_life, fit_half_life = fit_half_life)
  scalar <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
  if (!all(vapply(pars, scalar, logical(1))) || min(half_life, fit_half_life) <= 0 ||
      !rlang::is_bool(adjust))
    cli::cli_abort("Use finite coefficients, positive half-lives and a logical adjust flag.")
  structure(c(lapply(pars, as.numeric), list(adjust = adjust)), class = "glmmplanr_repetition")
}

repetition_scenarios <- function(history, specs, design) {
  if (is.null(history)) return(NULL)
  if (design$attrition > 0)
    cli::cli_abort("Repetition history requires complete item responses within retained participants.")
  if (inherits(history, "glmmplanr_repetition"))
    history <- stats::setNames(rep(list(history), length(specs)), names(specs))
  if (!is.list(history) || anyDuplicated(names(history)) || !setequal(names(history), names(specs)) ||
      !all(vapply(history, inherits, logical(1), "glmmplanr_repetition")))
    cli::cli_abort("Supply repetition_process() or one named process per target scenario.")
  lapply(history[names(specs)], function(h) do.call(repetition_process, unclass(h)))
}

#' Generate the schedule used by a history-adjusted correlation search
#'
#' @param design A [design_crossed()] object. Supply order_seed for a new
#'   within-person permutation on each cycle. Otherwise the order repeats.
#'   For multiple cycles, leave `position_balance` and `transition_balance`
#'   at `FALSE` and `max_run` at `NULL`.
#' @param n_subj,n_item Participant and item counts.
#' @param repeats Number of cycles, including the first. Each cycle repeats the
#'   same assignments. With `allocation = "crossed"`, a participant can see
#'   the same item in several conditions within a single cycle.
#' @return A [generate_design_schedule()] result with scheduled positions
#'   through all cycles. Use trial_position within participant to present it.
#' @examples
#' d <- design_crossed(list(method = c("A", "B")), order_seed = 45)
#' sc <- repeated_schedule(d, 12, 8, 3)
#' # One learner, eight items, three cycles. Each item keeps its condition.
#' one <- subset(sc$trials, subj_id == 1, select = c(trial_position, item_id, method))
#' one[order(one$trial_position), ]
#' @export
repeated_schedule <- function(design, n_subj, n_item, repeats) {
  if (uses_box_muller())
    return(isolated_seeded_call("repeated_schedule", environment(), match.call()))
  row <- list(n_subj = validate_positive_int(n_subj, "n_subj"),
              n_item = validate_positive_int(n_item, "n_item"),
              repeats = validate_positive_int(repeats, "repeats"))
  correlation_schedule(design, row, shuffle = TRUE)
}

# Pair history is defined by the presentation clock, independent of file order.
repetition_cache <- function(cache, tr, h) {
  t <- tr$trial_position
  idx <- order(tr$subj_id, tr$item_id, t)
  starts <- c(TRUE, diff(tr$subj_id[idx]) != 0 | diff(tr$item_id[idx]) != 0)
  encounter <- integer(length(t))
  encounter[idx] <- sequence(diff(c(which(starts), length(t) + 1L)))
  prev <- integer(length(t))
  prev[idx[!starts]] <- idx[which(!starts) - 1L]
  gap <- numeric(length(t))
  later <- prev > 0L
  gap[later] <- t[later] - t[prev[later]]
  if (any(gap[later] <= 0)) cli::cli_abort("Invalid presentation order.")
  practice <- log2(encounter)
  fatigue <- (t - 1) / 100
  interaction <- practice * unname(cache$X_full[, cache$eff_idx])
  cache$mu_trial <- cache$mu_trial + h$learning * practice +
    h$differential * interaction + h$fatigue * fatigue
  terms <- if (any(later)) cbind(learning = practice, differential = interaction, fatigue)
           else matrix(fatigue, ncol = 1, dimnames = list(NULL, "fatigue"))
  cache$history <- list(rows = split(seq_along(t), encounter), prev = prev,
    decay = 2^(-gap / h$half_life), fit_decay = 2^(-gap / h$fit_half_life),
    memory = h$memory, adjust = h$adjust, terms = terms)
  cache
}

simulate_repetition <- function(eta, cache) {
  h <- cache$history
  y <- integer(length(eta))
  for (ix in h$rows) {
    j <- h$prev[ix]
    lagged <- if (j[1L] > 0L) y[j] - .5 else 0
    z <- eta[ix] + h$memory * lagged * h$decay[ix]
    p <- cache$chance_dgp + (1 - cache$chance_dgp) * stats::plogis(z)
    y[ix] <- stats::rbinom(length(ix), 1L, p)
  }
  keep <- observed_trials(cache$design, cache$sid, cache$ns)
  repetition_data(cache, y, keep)
}

# Reconstruct all predictors from the recorded path, also for simulated data.
repetition_data <- function(cache, y, keep) {
  h <- cache$history
  terms <- NULL
  if (h$adjust) {
    terms <- h$terms
    if (length(h$rows) > 1L) {
      lagged <- numeric(length(y))
      lagged[h$prev > 0L] <- y[h$prev] - .5
      terms <- cbind(terms, memory = lagged * h$fit_decay)
    }
  }
  if (!is.null(keep)) y <- y[keep]
  list(y = y, keep = keep, nobs = length(y), history_terms = terms)
}

#' Fit the analysis used for repeated-response planning
#'
#' @param spec The [specify_target()] object used in [optimize_correlation()].
#' @param schedule The [repeated_schedule()] used for presentation.
#' @param responses One row per scheduled trial with schedule_id, trial_id
#'   and binary y, for example from [score_schedule()]. Rows may be reordered.
#'   Use `NA` for all responses of a participant who dropped out. All retained
#'   participants must have complete histories.
#' @param history A [repetition_process()]. Only adjust and fit_half_life
#'   govern analysis. The generating coefficients are never used as fitted
#'   coefficients, starting values or offsets.
#' @return One row with status, validity, initial target coefficient beta and
#'   standard error se, participant and item correlations with approximate
#'   interval endpoints, and fitted history coefficients. `valid` refers to
#'   the fixed effect. Check each correlation and its endpoints separately.
#'   Unavailable correlations or history coefficients are `NA`.
#' @examples
#' d <- design_crossed(list(method = c("A", "B")), order_seed = 45)
#' g <- calibrate_dgp(d, c(.60,.70), chance = 1/3, subj_sd = c(.8,.32),
#'                    item_sd = c(.6,.28), corr_structure = .35)
#' sp <- specify_target(g, "method", "logit", analysis_re = "maximal")
#' sc <- repeated_schedule(d, 24, 12, 2)
#' recorded <- sc$trials[c("trial_id", "schedule_id")]
#' # Independent mock answers illustrate the data format only. In a study,
#' # use scored answers collected in the scheduled order.
#' set.seed(123)
#' recorded$y <- rbinom(nrow(recorded), 1, .65)
#' h <- repetition_process(learning = .3, differential = .1, fatigue = -.15,
#'                         memory = 1, half_life = 24)
#' fit <- fit_repeated_responses(sp, sc, recorded, h)
#' fit[c("status", "valid", "nobs", "subj_lo", "subj_hi", "item_lo", "item_hi")]
#' @export
fit_repeated_responses <- function(spec, schedule, responses, history) {
  correlation_truth(spec)
  if (!inherits(schedule, "glmmplanr_schedule")) cli::cli_abort("Supply a repeated_schedule().")
  if (!inherits(history, "glmmplanr_repetition")) cli::cli_abort("Supply a repetition_process().")
  des <- spec$dgp$design
  h <- repetition_scenarios(history, list(main = spec), des)[[1L]]
  matched <- match_schedule_rows(schedule, responses, NULL, "y")
  tr <- matched$trials
  n <- compute_scheduled_trials(des, schedule$n_subj, schedule$n_item)
  expected <- repeated_schedule(des, schedule$n_subj, schedule$n_item, nrow(tr) / n)
  if (!identical(schedule$schedule_id, expected$schedule_id))
    cli::cli_abort("The schedule does not match the planned assignment and order.")
  y <- responses$y
  if (!(is.numeric(y) || is.logical(y)) || !is.null(dim(y)) ||
      any(is.nan(y) | (!is.na(y) & !y %in% 0:1)))
    cli::cli_abort("Supply binary y with NA only for whole participant dropout.")
  y <- as.numeric(y[matched$at])
  keep <- !is.na(y)
  if (!any(keep) || any(keep != (tr$subj_id %in% tr$subj_id[keep])))
    cli::cli_abort("Retain at least one participant and complete response histories.")
  support <- covariance_support(tr, des, "maximal")
  if (!isTRUE(support[1] == support[2])) cli::cli_abort("Insufficient covariance rank in the schedule.")
  cc <- repetition_cache(prepare_cpp_schedule_cache(spec, schedule), tr, h)
  dat <- repetition_data(cc, y, if (!all(keep)) keep)
  correlation_fit(spec, schedule, cc, dat)
}

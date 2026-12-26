#' Compare Analysis Specifications on the Same Observed Binary Trials
#'
#' Fit a reference model and named alternatives on the same responses from
#' the same participants and items. Compare the signed change in the chosen
#' effect when varying the estimation engine, priors, or random effects.
#'
#' @param specs A uniquely named list of at least two [specify_target()]
#'   objects, with the reference first. Choose alternatives justified by
#'   the study design. For example, a condition varying within participants
#'   can have a participant-specific slope. The models must agree on the
#'   design cells, coding, grouping, fitted guessing floor, target scale and
#'   contrast, and any declared target population and outcome definitions.
#' @inheritParams check_influence
#' @param response,participant,item Names of the binary response, participant
#'   ID and item ID columns. Responses may be numeric 0/1, logical or missing.
#'   Counts include units with at least one observed response.
#' @param level Common two-sided interval level, by default the reference
#'   specification's planned level. For `confint()`, the default is the
#'   level stored with the comparison.
#' @param threshold Optional finite value on the target scale for a vertical
#'   reference line in the plot, such as 3 for a three-percentage-point benefit.
#' @param object,x A result from `check_robustness()`.
#' @param parm Optional names or positions of specifications for `confint()`.
#' @param ... Reserved for method extensions.
#' @details Each compatible specification is fitted once to all observed
#'   responses. Missing responses and unused ID levels are excluded from the
#'   counts. The reference fixes which rows and design cells are compared.
#'   An incompatible specification remains visible with its reason and zero
#'   trials used. A failed reference leaves all changes missing. The other
#'   compatible specifications still produce their own estimates and intervals.
#'
#'   As in [check_influence()], the diagnostic uses the specified engine and
#'   random effects. The simulation policies `on_singular` and
#'   `laplace_failure` do not trigger refits here. To compare with Stan HMC,
#'   include it as a separate specification. Intervals use a normal
#'   approximation. Stan HMC uses the posterior mean and SD. Other engines
#'   use analytical delta-method SEs for probability targets (joint delta
#'   for marginal targets), even when the plan requests bootstrap SEs.
#'   Bounds on the probability scale may extend beyond the feasible range.
#'   Differences across models describe sensitivity to the specifications
#'   supplied. A positive `change` means the estimate exceeds the reference
#'   estimate. Each interval describes uncertainty in one model's target
#'   estimate. The models share data, so subtracting their interval endpoints
#'   cannot give an interval for the change.
#' @return A `glmmplanr_robustness` object. `summary()` gives one row per
#'   requested model, with its estimate, change from the reference, interval
#'   limits and method, availability of the estimate and interval, fit status
#'   and reason, singularity (missing when unassessed), observed sample sizes,
#'   engine, random-effects structure and applicable prior settings.
#'   The result retains the named specifications, reference target from
#'   [synthesis_effect()], interval level, column mapping
#'   and original row positions of the common observed sample (`observed_rows`).
#'   `print()` shows the comparison, `plot()` returns a ggplot and `confint()`
#'   returns target intervals using the stored estimates and standard errors.
#' @seealso [check_influence()], [stress_test_models()]
#' @examples
#' design <- design_crossed(list(condition = c("A", "B")))
#' dgp <- calibrate_dgp(design, c(A = .45, B = .65), subj_sd = .4, item_sd = .4)
#' regularized <- specify_target(dgp, "condition", scale = "pp")
#' unpenalized <- specify_target(dgp, "condition", scale = "pp", engine = "cpp_laplace")
#' set.seed(18)
#' trials <- simulate(dgp, n_subj = 16, n_item = 8)[[1]]
#' models <- list(regularized = regularized, unpenalized = unpenalized)
#' result <- check_robustness(models, trials)
#' summary(result)
#' # Compare both B minus A intervals with a prespecified 3-percentage-point gain.
#' plot(result, threshold = 3)
#' # The first model is the reference. Report uncertainty in both estimates.
#' @export
check_robustness <- function(specs, data, response = "y", participant = "subj_id",
                             item = "item_id", testlet = "testlet_id",
                             level = 1 - specs[[1L]]$alpha) {
  labels <- names(specs)
  if (!is.list(specs) || length(specs) < 2L || is.null(labels) || anyNA(labels) ||
      any(!nzchar(trimws(labels))) || anyDuplicated(labels) ||
      !all(vapply(specs, inherits, logical(1), "glmmplanr_spec"))) {
    cli::cli_abort("Supply a uniquely named list of at least two targets from {.fn specify_target}, reference first.")
  }
  check_observed_interval_level(level)
  reference <- specs[[1L]]
  observed <- prepare_observed_trials(data, reference$dgp$design, response, participant, item, testlet)
  trials <- observed$trials
  people <- length(unique(trials$subj_id))
  items <- length(unique(trials$item_id))
  reference_target <- observed_comparison_target(reference)
  rows <- lapply(labels, function(label) {
    spec <- specs[[label]]
    target <- observed_comparison_target(spec)
    differences <- names(target)[!mapply(identical, reference_target, target)]
    compatible <- !length(differences)
    fit <- if (compatible) fit_observed_trials(trials, spec) else
      make_failed_fit("incompatible", paste("Differs from reference in", toString(differences)))
    row <- observed_target_row(fit, spec, if (compatible) nrow(trials) else 0L)
    prior <- spec$engine %in% c("bayes_laplace", "stan_hmc")
    data.frame(specification = label, row, n_participants = if (compatible) people else 0L,
               n_items = if (compatible) items else 0L, scale = spec$scale,
               engine = spec$engine, analysis_re = spec$analysis_re,
               prior_beta_sd = if (prior) spec$prior_beta_sd else NA_real_,
               prior_tau_sd = if (prior) spec$prior_tau_sd else NA_real_,
               lkj_eta = if (prior && spec$analysis_re == "maximal") spec$lkj_eta else NA_real_,
               interval_method = observed_interval_method(spec$engine, spec$scale, spec$prob_estimand))
  })
  rows <- do.call(rbind, rows)
  rows$level <- level
  rows$change <- rows$estimate - rows$estimate[1L]
  rows$estimate_available <- is.finite(rows$estimate)
  rows$interval_available <- rows$estimate_available & is.finite(rows$std_error) & rows$std_error > 0
  missing_interval <- rows$estimate_available & !rows$interval_available & !nzchar(rows$reason)
  rows$reason[missing_interval] <- "The target has no usable standard error."
  result <- structure(list(results = rows, specs = specs, target = synthesis_effect(reference),
    level = level, observed_rows = observed$rows,
    columns = c(response = response, participant = participant, item = item, testlet = testlet)),
    class = "glmmplanr_robustness")
  bounds <- stats::confint(result)
  result$results$lower <- unname(bounds[, 1L])
  result$results$upper <- unname(bounds[, 2L])
  result
}

observed_comparison_target <- function(spec) {
  design <- spec$dgp$design
  logit <- spec$scale == "logit"
  fields <- c("outcome", "timepoint", "comparison", "learners", "items", "analysis_set",
              "item_sampling", "participant_sampling", "scale_link", "adjustment", "standardization",
              "reference_weights", "baseline_unit", "baseline_use", "baseline_stratum",
              "gain_numerator", "gain_denominator")
  c(list(`design cells` = design$factors, coding = design$X_cells,
         `between-participant factors` = design$between_subj,
         `between-item factors` = design$between_item, `passage grouping` = design$has_testlet,
         `guessing floor` = if (spec$analysis_link == "logit") 0 else spec$dgp$chance,
         scale = spec$scale, estimand = if (logit) "conditional" else spec$prob_estimand,
         contrast = if (logit) spec$effect_col else spec$contrast_weights),
    stats::setNames(lapply(fields, function(key) spec$reporting[[key]]), fields))
}

#' @rdname check_robustness
#' @export
summary.glmmplanr_robustness <- function(object, ...) {
  object$results[c("specification", "estimate", "change", "lower", "upper", "level", "scale", "status",
    "reason", "estimate_available", "interval_available", "singular", "n_participants", "n_items",
    "n_used", "std_error", "interval_method", "engine", "analysis_re", "prior_beta_sd",
    "prior_tau_sd", "lkj_eta")]
}

#' @rdname check_robustness
#' @export
print.glmmplanr_robustness <- function(x, digits = 4L, ...) {
  target <- x$target
  cat(sprintf("Observed %s effect (%s), reference model [%s]\n", target$estimand, target$unit, names(x$specs)[1L]))
  cat(target$handoff$cell_contrast, "\n")
  cat(sprintf("%d participants, %d items, %d responses. %g%% intervals.\n",
              x$results$n_participants[1L], x$results$n_items[1L], length(x$observed_rows), 100 * x$level))
  print(x$results[c("specification", "estimate", "change", "lower", "upper", "status", "reason")],
        digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname check_robustness
#' @export
confint.glmmplanr_robustness <- function(object, parm, level = object$level, ...) {
  rlang::check_dots_empty()
  check_observed_interval_level(level)
  rows <- object$results
  if (!missing(parm)) {
    index <- if (is.character(parm)) match(parm, rows$specification) else parm
    if (!is.numeric(index) || anyNA(index) || any(!index %in% seq_len(nrow(rows)))) {
      cli::cli_abort("Supply valid specification names or positions for {.arg parm}.")
    }
    rows <- rows[index, , drop = FALSE]
  }
  tail <- (1 - level) / 2
  width <- stats::qnorm(tail, lower.tail = FALSE) * rows$std_error
  width[!rows$interval_available] <- NA_real_
  bounds <- cbind(rows$estimate - width, rows$estimate + width)
  dimnames(bounds) <- list(rows$specification, paste(format(100 * c(tail, 1 - tail), trim = TRUE), "%"))
  bounds
}

#' @rdname check_robustness
#' @export
plot.glmmplanr_robustness <- function(x, threshold = NULL, ...) {
  if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold))) {
    cli::cli_abort("{.arg threshold} must be one finite value on the target scale.")
  }
  rows <- x$results
  labels <- rows$specification
  labels[1L] <- paste0(labels[1L], " (reference)")
  note <- ifelse(!rows$estimate_available, rows$status,
                 ifelse(!rows$interval_available, "interval unavailable",
                        ifelse(rows$singular %in% TRUE, "singular", "")))
  labels[nzchar(note)] <- paste0(labels[nzchar(note)], " [", note[nzchar(note)], "]")
  fig <- ggplot2::ggplot(rows, ggplot2::aes(y = .data$specification, x = .data$estimate)) +
    ggplot2::geom_segment(data = rows[rows$interval_available, , drop = FALSE],
      ggplot2::aes(x = .data$lower, xend = .data$upper, yend = .data$specification), colour = plot_colours$interval) +
    ggplot2::geom_point(data = rows[rows$estimate_available, , drop = FALSE], colour = plot_colours$point) +
    ggplot2::scale_y_discrete(limits = rev(rows$specification),
                              labels = stats::setNames(labels, rows$specification)) +
    ggplot2::labs(y = NULL, x = sprintf("%s (%s), %g%% intervals", x$specs[[1L]]$effect_input,
      x$target$unit, 100 * x$level), subtitle = x$target$handoff$cell_contrast) +
    ggplot2::theme_bw()
  if (!is.null(threshold)) fig <- fig + ggplot2::geom_vline(xintercept = threshold, linetype = "dashed")
  fig
}

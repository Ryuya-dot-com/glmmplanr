#' Influence of Individual Participants and Items on an Observed GLMM Effect
#'
#' Fit the planned crossed binary GLMM to the observed trials, then omit all
#' responses from one participant or one item at a time. Each refit starts
#' from the full dataset. A positive change means the estimated effect
#' increases when that unit is omitted.
#'
#' @param spec A crossed GLMM target from [specify_target()]. Its effect,
#'   scale, contrast weights, link, resolved engine and random-effects
#'   structure are held fixed across fits. Singularity is recorded. Automatic
#'   model switching would change the comparison and is disabled here.
#'   Alternatively, pass a saved influence result as the only argument to
#'   restore its result class for use with `summary()`. No models are refitted.
#' @param data A data frame with one row per trial. Supply the design factors
#'   under their planned names, or an integer `cell_id` indexing the rows of
#'   the design's cell table. If both are present, they must agree.
#' @param unit Which units to omit. The default evaluates participants and
#'   items separately. Use `"participant"` or `"item"` for just one.
#' @param response,participant,item Names of the binary response, participant
#'   ID and item ID columns. Responses may be numeric 0/1, logical, or missing.
#'   IDs can be numeric, character, or factors. Unused ID factor levels and
#'   units with only missing responses are reported as unobserved.
#' @param testlet Name of the passage ID column for a testlet design.
#'   Each observed item must belong to one passage.
#' @param object,x A result from `check_influence()`.
#' @param parm Fixed-effect names or positions, as in [stats::confint()].
#'   The default includes every coefficient. Omit for `type = "target"`.
#' @param level Two-sided interval level, strictly between zero and one.
#' @param type `"coefficients"` gives intervals for the conditional fixed
#'   effects in logits. `"target"` gives one interval for the specified
#'   full-data effect on its declared scale.
#' @param digits Number of significant digits for printing.
#' @param n Show the first `n` IDs per unit type ranked by absolute change,
#'   plus any ties at the cutoff. Use `Inf` to show every estimable change.
#' @param ... Reserved for method extensions.
#' @details The diagnostic compares point estimates on the specified scale.
#'   For a percentage-point target, a change from 8 to 5 is reported as -3.
#'   The refits use full estimation tolerances and skip the bootstrap for
#'   interval estimation. HMC estimates also have Monte Carlo variation.
#'   The cost is one full fit plus one fit per observed unit requested.
#'
#'   Inspect large changes alongside the number of observed responses, item
#'   content, data quality, and study eligibility criteria. Influence alone
#'   does not establish a recording error or justify exclusion. Keep the
#'   full-data result alongside any sensitivity analysis.
#'
#'   Earlier development versions called the diagnostic `leave_one_out_influence()`.
#'   That name remains available and returns its original plain list.
#'   Use `summary(check_influence(saved_result))` for a saved plain-list result.
#'   The former `summarize_influence()` is deprecated.
#' @return A list with `full` (the full-data fit) and `deletions` (one row
#'   per unit with its original ID, observed and correct counts, response
#'   pattern, and `change = estimate after omission - full estimate`).
#'   Each fit records `n_used`, the point estimate, status, reason, and
#'   singularity when assessed by the engine. Failed fits have a missing
#'   estimate. A failed full fit leaves every change missing. Unobserved units
#'   have no deletion estimate. The full-data row also records `std_error`
#'   on the target scale. The result identifies the effect, scale,
#'   engine, and random-effects structure.
#'
#'   `print(result)` shows the full-data estimate and fit status, with the
#'   deletion counts and largest absolute change for each unit type. It
#'   returns the diagnostic invisibly.
#'
#'   `plot(result)` returns a ggplot of the largest absolute changes, with
#'   their original signs and IDs. Zero means the full-data and deletion
#'   estimates agree. Failed fits and unobserved units are counted in
#'   `summary(result)`.
#'
#'   `coef(result)` returns the named conditional fixed effects of the model
#'   fitted to all observed responses on its latent logit scale, even when
#'   the target is a probability difference. `vcov(result)` returns their
#'   covariance matrix in the same order. The matrix comes from the fitting
#'   engine (posterior covariance for HMC, a local approximation for Laplace
#'   fits). These extractors require a converged full-data model and a result
#'   that stored its coefficients and covariance. They use no deletion fits.
#'
#'   `confint(result)` gives the full-data coefficient intervals using the
#'   default normal approximation of [stats::confint()]. With
#'   `type = "target"`, the estimate and its standard error use the target
#'   scale. Probability-scale targets use a delta-method standard error
#'   (joint delta for marginal targets) even if the planning specification
#'   requests a bootstrap. For Stan HMC, the interval uses the posterior
#'   mean and standard deviation with a normal approximation. For the
#'   regularized Laplace engine, it uses a local normal approximation.
#'   The result is a two-column matrix. Probability-scale limits can extend
#'   beyond the feasible range. Reading an interval does not refit the model.
#'
#'   `summary(result)` reads the fitted results and returns two tables:
#'   * `by_unit` reports the full estimate, its scale and fit status, and the
#'     range of finite deletion estimates separately for participants and items.
#'     `n_attempted` equals `n_estimated + n_failed`. Units without responses
#'     are counted in `n_unobserved`. The range describes case deletions and
#'     does not quantify sampling uncertainty.
#'   * `largest_changes` identifies all units tied for the largest nonzero
#'     absolute change within each group. It retains the signed change,
#'     response count and refit status from the original result.
#'
#'   `n_reversed` counts estimates strictly on the other side of zero from
#'   the full estimate. A deletion estimate of exactly zero is counted in
#'   `n_zero`. These counts describe point estimates on the logit scale or
#'   probability contrasts with weights of both signs. They are missing for
#'   one-sided weights, an unavailable full fit, or no estimable deletions.
#'   A zero full estimate has no direction, so `n_reversed` is missing in
#'   that case. Comparisons use the unrounded estimates.
#' @examples
#' design <- design_crossed(list(condition = c("A", "B")))
#' dgp <- calibrate_dgp(design, c(A = .5, B = .65), subj_sd = .4, item_sd = .4)
#' spec <- specify_target(dgp, "condition", scale = "pp", analysis_re = "intercept_only")
#' set.seed(18)
#' trials <- simulate_dgp_data(dgp, n_subj = 12, n_item = 6)
#' result <- check_influence(spec, trials, unit = "item")
#' print(result)
#' result$deletions[c("id", "n_observed", "estimate", "change", "status")]
#' summary(result)
#' plot(result)
#' coef(result)
#' vcov(result)
#' confint(result)
#' confint(result, type = "target")
#' @aliases leave_one_out_influence summarize_influence
#' @export
check_influence <- function(spec, data, unit = c("participant", "item"),
                            response = "y", participant = "subj_id",
                            item = "item_id", testlet = "testlet_id") {
  if (missing(spec)) cli::cli_abort("Supply a target and trial data, or a saved influence result.")
  if (missing(data)) {
    if (inherits(spec, "glmmplanr_spec")) cli::cli_abort("Supply observed trial {.arg data} for this target.")
    if (nargs() != 1L) cli::cli_abort("Pass a saved influence result as the only argument.")
    return(as_influence_result(spec))
  }
  if (!inherits(spec, "glmmplanr_spec")) cli::cli_abort("Supply a target from {.fn specify_target}.")
  unit <- match.arg(unit, c("participant", "item"), several.ok = TRUE)
  design <- spec$dgp$design
  observed <- prepare_observed_trials(data, design, response, participant, item, testlet)
  trials <- observed$trials
  patterns <- observed$patterns[observed$patterns$unit %in% unit, , drop = FALSE]
  full_fit <- fit_observed_trials(trials, spec)
  full <- observed_target_row(full_fit, spec, nrow(trials))
  full_model <- if (isTRUE(full_fit$converged)) {
    terms <- colnames(design$X_cells)
    covariance <- full_fit$vcov_full
    dimnames(covariance) <- list(terms, terms)
    list(coefficients = stats::setNames(full_fit$beta_full, terms), covariance = covariance)
  }
  fits <- lapply(seq_len(nrow(patterns)), function(i) {
    if (patterns$n_observed[i] == 0L) {
      return(data.frame(n_used = nrow(trials), estimate = NA_real_, status = "unobserved",
                        singular = NA, reason = "Unit has no observed responses."))
    }
    retain <- observed$labels[[patterns$unit[i]]] != patterns$id[i]
    fit <- fit_observed_trials(trials[retain, , drop = FALSE], spec)
    row <- observed_target_row(fit, spec, sum(retain))
    row$std_error <- NULL
    row
  })
  deletions <- cbind(patterns, do.call(rbind, fits))
  deletions$change <- deletions$estimate - full$estimate
  rownames(deletions) <- NULL
  result <- list(full = full, deletions = deletions, effect = spec$effect_col, scale = spec$scale,
                 contrast_weights = spec$contrast_weights, prob_estimand = spec$prob_estimand,
                 engine = spec$engine, analysis_re = spec$analysis_re, full_model = full_model)
  as_influence_result(result)
}

#' @export
leave_one_out_influence <- function(spec, data, unit = c("participant", "item"),
                                    response = "y", participant = "subj_id",
                                    item = "item_id", testlet = "testlet_id") {
  unclass(check_influence(spec, data, unit, response, participant, item, testlet))
}

as_influence_result <- function(x) {
  if (!is.list(x) || !is.data.frame(x$full) || nrow(x$full) != 1L ||
      !all(c("estimate", "status") %in% names(x$full)) || !is.data.frame(x$deletions) ||
      !all(c("unit", "id", "status", "estimate", "change") %in% names(x$deletions)) ||
      nrow(x$deletions) == 0L || !length(x$scale) || !length(x$contrast_weights)) {
    cli::cli_abort("Supply a saved result from {.fn check_influence} or {.fn leave_one_out_influence}.")
  }
  structure(x, class = c("glmmplanr_influence", "list"))
}

influence_full_model <- function(object) {
  if (!"full_model" %in% names(object)) {
    cli::cli_abort("This saved diagnostic predates storage of full-model coefficients and covariance. To extract them, run {.fn check_influence} on the original trials.")
  }
  if (is.null(object$full_model)) {
    cli::cli_abort("The full-data fit did not converge ({object$full$status}). {object$full$reason}")
  }
  object$full_model
}

#' @rdname check_influence
#' @method coef glmmplanr_influence
#' @export
coef.glmmplanr_influence <- function(object, ...) {
  influence_full_model(object)$coefficients
}

#' @rdname check_influence
#' @method vcov glmmplanr_influence
#' @importFrom stats vcov
#' @export
vcov.glmmplanr_influence <- function(object, ...) {
  influence_full_model(object)$covariance
}

#' @rdname check_influence
#' @method print glmmplanr_influence
#' @export
print.glmmplanr_influence <- function(x, digits = 4L, ...) {
  by_unit <- summary(x)$by_unit
  cat("Participant and item influence\n")
  cat(sprintf("Full-data estimate (%s): %s [%s]\n", paste(c(x$effect, x$scale), collapse = ", "),
              format(x$full$estimate, digits = digits), x$full$status))
  if (length(x$full$reason) && nzchar(x$full$reason)) cat(x$full$reason, "\n")
  print(by_unit[c("unit", "n_attempted", "n_estimated", "n_failed", "n_unobserved",
                  "max_abs_change")], digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname check_influence
#' @method confint glmmplanr_influence
#' @importFrom stats confint
#' @export
confint.glmmplanr_influence <- function(object, parm, level = 0.95, ...,
                                        type = c("coefficients", "target")) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  check_observed_interval_level(level)
  method <- observed_interval_method(object$engine,
    if (type == "target") object$scale else "logit", object$prob_estimand)
  if (type == "coefficients") {
    ci <- stats::confint.default(object, parm, level)
  } else {
    if (!missing(parm)) cli::cli_abort("Use {.arg parm} only for coefficient intervals.")
    full <- object$full
    if (!is.finite(full$estimate)) {
      reason <- paste(full$reason, collapse = " ")
      cli::cli_abort("Full-data target unavailable ({full$status}). {reason}")
    }
    se <- full$std_error
    if (is.null(se) && identical(object$scale, "logit") && length(object$effect)) {
      se <- sqrt(vcov(object)[object$effect, object$effect])
    }
    if (is.null(se)) {
      cli::cli_abort("This result predates storage of the target standard error. Run {.fn check_influence} on the original trials.")
    }
    if (!is.finite(se) || se <= 0) cli::cli_abort("The full-data target has no usable standard error.")
    tail <- (1 - level) / 2
    half_width <- stats::qnorm(tail, lower.tail = FALSE) * se
    bounds <- full$estimate + c(-half_width, half_width)
    label <- if (object$scale == "logit") "logit" else paste(object$prob_estimand, object$scale)
    ci <- matrix(bounds, nrow = 1L, dimnames = list(paste0("target (", label, ")"),
      paste(format(100 * c(tail, 1 - tail), trim = TRUE, digits = 3), "%")))
  }
  if (type == "target" || method != "Wald normal approximation") attr(ci, "method") <- method
  ci
}

#' @rdname check_influence
#' @method plot glmmplanr_influence
#' @export
plot.glmmplanr_influence <- function(x, n = 10L, ...) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    cli::cli_abort("{.arg n} must be a positive integer or Inf.")
  }
  rows <- x$deletions[is.finite(x$deletions$change), , drop = FALSE]
  if (!nrow(rows)) {
    cli::cli_abort("There are no estimable changes to plot. See {.code summary(x)} for fit statuses.")
  }
  rows$unit <- factor(rows$unit, levels = unique(x$deletions$unit))
  ranks <- stats::ave(-abs(rows$change), rows$unit, FUN = function(v) rank(v, ties.method = "min"))
  rows <- rows[ranks <= n, , drop = FALSE]
  rows <- rows[order(rows$unit, -abs(rows$change), rows$id), , drop = FALSE]
  # Separate axis positions let a participant and an item share the same ID.
  positions <- seq_len(nrow(rows))
  rows$position <- factor(positions, levels = rev(positions))
  scale_label <- switch(x$scale, pp = "percentage points", prob = "probability", logit = "logits")
  ggplot2::ggplot(rows, ggplot2::aes(x = .data$change, y = .data$position)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_point(colour = plot_colours$point) +
    ggplot2::facet_wrap(ggplot2::vars(.data$unit), scales = "free_y", drop = FALSE) +
    ggplot2::scale_y_discrete(labels = stats::setNames(as.character(rows$id), positions)) +
    ggplot2::labs(x = sprintf("Estimate after omission minus full-data estimate (%s)", scale_label),
                  y = "Omitted ID") +
    ggplot2::theme_bw()
}

#' @rdname check_influence
#' @method summary glmmplanr_influence
#' @export
summary.glmmplanr_influence <- function(object, ...) {
  x <- as_influence_result(object)
  full <- x$full$estimate
  deletions <- x$deletions
  signed_target <- identical(x$scale, "logit") ||
    (any(x$contrast_weights > 0) && any(x$contrast_weights < 0))
  rows <- lapply(unique(deletions$unit), function(unit) {
    d <- deletions[deletions$unit == unit, , drop = FALSE]
    attempted <- d$status != "unobserved"
    estimates <- d$estimate[attempted & is.finite(d$estimate)]
    changes <- d$change[attempted & is.finite(d$change)]
    compare_sign <- signed_target && is.finite(full) && length(estimates) > 0L
    data.frame(unit = unit, scale = x$scale, full_estimate = full, full_status = x$full$status,
               n_attempted = sum(attempted), n_estimated = length(estimates),
               n_failed = sum(attempted) - length(estimates), n_unobserved = sum(!attempted),
               min_estimate = if (length(estimates)) min(estimates) else NA_real_,
               max_estimate = if (length(estimates)) max(estimates) else NA_real_,
               max_abs_change = if (length(changes)) max(abs(changes)) else NA_real_,
               n_reversed = if (compare_sign && full != 0) sum(sign(estimates) == -sign(full)) else NA_integer_,
               n_zero = if (compare_sign) sum(estimates == 0) else NA_integer_)
  })
  by_unit <- do.call(rbind, rows)
  maximum <- by_unit$max_abs_change[match(deletions$unit, by_unit$unit)]
  largest <- is.finite(deletions$change) & is.finite(maximum) &
    maximum > 0 & abs(deletions$change) == maximum
  list(by_unit = by_unit, largest_changes = deletions[largest, , drop = FALSE])
}

#' @export
summarize_influence <- function(x) {
  .Deprecated("summary", package = "glmmplanr", msg = paste(
    "summarize_influence() is deprecated. Use summary(result) for a check_influence() result.",
    "For an older plain list, use summary(check_influence(result))."
  ))
  summary(check_influence(x))
}

prepare_observed_trials <- function(data, design, response, participant, item, testlet) {
  if (!is.data.frame(data) || anyDuplicated(names(data))) {
    cli::cli_abort("{.arg data} must be a data frame with unique column names.")
  }
  column <- function(name) {
    if (!is.character(name) || length(name) != 1L || is.na(name) || !name %in% names(data)) {
      cli::cli_abort("Missing or invalid data column: {.val {name}}.")
    }
    data[[name]]
  }
  y <- column(response)
  people <- column(participant)
  items <- column(item)
  patterns <- response_patterns(y, people, items)
  keep <- !is.na(y)
  if (!any(keep)) cli::cli_abort("At least one observed binary response is required.")
  trials <- data.frame(y = as.integer(y[keep]), subj_id = as.integer(as.factor(people))[keep],
                       item_id = as.integer(as.factor(items))[keep],
                       cell_id = observed_cell_ids(data[keep, , drop = FALSE], design))
  if (design$has_testlet) {
    passage <- column(testlet)[keep]
    if (!(is.factor(passage) || is.character(passage) || is.numeric(passage)) ||
        !is.null(dim(passage)) || anyNA(passage)) {
      cli::cli_abort("Supply one passage identifier for each observed response.")
    }
    trials$testlet_id <- as.integer(as.factor(passage))
    if (anyDuplicated(unique(trials[c("item_id", "testlet_id")])$item_id)) {
      cli::cli_abort("Each observed item must belong to exactly one passage.")
    }
  }
  for (name in design$between_subj) {
    check_observed_assignment(trials$subj_id, design$cells[[name]][trials$cell_id], name, "participant")
  }
  for (name in design$between_item) {
    check_observed_assignment(trials$item_id, design$cells[[name]][trials$cell_id], name, "item")
  }
  labels <- list(participant = as.character(people[keep]), item = as.character(items[keep]))
  list(trials = trials, rows = which(keep), labels = labels, patterns = patterns)
}

fit_observed_trials <- function(trials, spec) {
  # Observed diagnostics fit each model once and use analytical uncertainty.
  spec$prob_se_method <- "joint_delta"
  tryCatch(fit_single_dataset(trials, spec),
           error = function(e) make_failed_fit("engine_error", conditionMessage(e)))
}

observed_target_row <- function(fit, spec, n_used) {
  estimate <- switch(spec$scale, logit = fit$est, prob = fit$prob_est, pp = 100 * fit$prob_est)
  status <- fit$status
  reason <- fit$error_reason
  if (!isTRUE(fit$converged) || !is.finite(estimate)) {
    estimate <- NA_real_
    if (identical(status, "converged")) {
      status <- "target_unavailable"
      if (!nzchar(reason)) reason <- "The fit did not yield a usable target estimate."
    }
  }
  std_error <- if (is.finite(estimate)) {
    switch(spec$scale, logit = fit$se, prob = fit$prob_se, pp = 100 * fit$prob_se)
  } else NA_real_
  data.frame(n_used = n_used, estimate = unname(estimate), status = status,
             singular = if (is.null(fit$beta_full)) NA else fit$singular, reason = reason,
             std_error = unname(std_error))
}

check_observed_interval_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be a probability strictly between 0 and 1.")
  }
}

observed_interval_method <- function(engine, scale, estimand) {
  method <- if (identical(engine, "stan_hmc")) {
    "Posterior normal approximation (HMC mean and SD)"
  } else if (identical(engine, "bayes_laplace")) {
    "Regularized Laplace normal approximation"
  } else "Wald normal approximation"
  if (!identical(scale, "logit") && !identical(engine, "stan_hmc")) {
    method <- paste(method, if (identical(estimand, "marginal")) "joint delta method"
                    else "conditional delta method", sep = ", ")
  }
  method
}

observed_cell_ids <- function(data, design) {
  factors <- design$factor_names
  if ("cell_id" %in% names(data)) {
    id <- data[["cell_id"]]
    if (!is.numeric(id) || !is.null(dim(id)) || anyNA(id) || any(!id %in% seq_len(design$n_cells))) {
      cli::cli_abort("{.field cell_id} must index rows of the design cell table.")
    }
  } else {
    missing <- setdiff(factors, names(data))
    if (length(missing)) cli::cli_abort("Supply design factor columns {.val {missing}} or {.field cell_id}.")
    id <- rep(1L, nrow(data))
    for (name in factors) {
      levels <- design$factors[[name]]
      code <- match(as.character(data[[name]]), levels)
      if (anyNA(code)) cli::cli_abort("Unknown or missing level of design factor {.field {name}}.")
      # The last factor varies fastest in the design cell table.
      id <- (id - 1L) * length(levels) + code
    }
  }
  for (name in intersect(factors, names(data))) {
    values <- as.character(data[[name]])
    if (anyNA(values) || !all(values == as.character(design$cells[[name]][id]))) {
      cli::cli_abort("Design factor {.field {name}} disagrees with {.field cell_id}.")
    }
  }
  as.integer(id)
}

check_observed_assignment <- function(id, value, name, unit) {
  if (any(value != value[match(id, id)])) {
    cli::cli_abort("Design factor {.field {name}} must be constant within each {unit}.")
  }
}

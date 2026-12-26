#' Extract verified GLMM candidates as a data frame
#'
#' @param x A result from [optimize_sample_size()].
#' @param row.names,optional,... Passed to the data frame method.
#' @return One row per verified candidate, including failed and indeterminate
#'   candidates. Numeric values retain full precision. List columns are omitted.
#'   Inspect the original result for any saved replication records. The `decision_status`
#'   column describes the search target only. For an overall decision,
#'   use `summary()` on a separate [validate_design_point()] result.
#' @examples
#' # Reuse the two allocations from the vocabulary study.
#' example("optimize_sample_size", package = "glmmplanr", local = environment(), echo = FALSE)
#' candidates <- as.data.frame(plan)
#' candidates[c("n_subj", "n_item", "nsim", "power", "power_mc_lo", "decision_status")]
#' @export
as.data.frame.glmmplanr_result <- function(x, row.names = NULL, optional = FALSE, ...) {
  df <- x$verified
  as.data.frame(df[!vapply(df, is.list, logical(1))], row.names = row.names,
                optional = optional, ...)
}

#' Summarize simulated performance for a study design
#'
#' @param object,x A result from `evaluate_design(type = "fixed_words")`,
#'   `evaluate_design(type = "prepost")`, `evaluate_design(type = "meta")`, or
#'   `evaluate_design(type = "prepost_meta")`.
#' @param ... Reserved for method extensions.
#' @param digits Number of significant digits for printing.
#' @return `summary()` returns the full, unrounded performance table without
#'   rerunning the simulations. Coverage uses valid intervals. Detection uses
#'   all attempts except in a meta-analysis with a conditional failure policy,
#'   where `attainment_denominator` counts successful syntheses. Detection
#'   at a zero target measures Type I error. For a meta-analysis with zero
#'   population mean, a criterion requiring power has no decision (`NA`),
#'   including when summarizing an earlier saved independent-study plan.
#'   `print()` shows up to ten rows of counts and performance metrics and
#'   returns the plan invisibly.
#' @name summary_design_performance
NULL

#' @rdname summary_design_performance
#' @method summary glmmplanr_fixed_word
#' @export
summary.glmmplanr_fixed_word <- function(object, ...) object$summary

#' @rdname summary_design_performance
#' @method summary glmmplanr_prepost
#' @export
summary.glmmplanr_prepost <- function(object, ...) object$summary

#' @rdname summary_design_performance
#' @method summary glmmplanr_meta_design
#' @export
summary.glmmplanr_meta_design <- function(object, ...) {
  tab <- object$summary
  # Previously saved plans could label a false positive as a power success.
  planned <- tab$condition == "planned"
  if (meta_power_undefined(object$spec, tab$true_mean[planned]))
    tab$decision_status[planned] <- NA_character_
  tab
}

#' @rdname summary_design_performance
#' @method summary glmmplanr_prepost_meta
#' @export
summary.glmmplanr_prepost_meta <- function(object, ...) object$summary

print_design_performance <- function(x, title, digits) {
  tab <- summary(x)
  columns <- intersect(c("design_id", "analysis", "condition", "attempted", "nsim",
                         "valid", "n_valid", "attainment_denominator", "detection",
                         "coverage", "decision_status"), names(tab))
  cat(title, "\n", sep = "")
  print(utils::head(tab[columns], 10L), digits = digits, row.names = FALSE)
  if (nrow(tab) > 10L) cat(sprintf("Showing 10 of %d rows. Use summary() for the full table.\n", nrow(tab)))
  invisible(x)
}

#' @rdname summary_design_performance
#' @method print glmmplanr_fixed_word
#' @export
print.glmmplanr_fixed_word <- function(x, digits = 4L, ...) {
  print_design_performance(x, "Fixed-word study design", digits)
}

#' @rdname summary_design_performance
#' @method print glmmplanr_prepost
#' @export
print.glmmplanr_prepost <- function(x, digits = 4L, ...) {
  print_design_performance(x, "Pre/post study design", digits)
}

#' @rdname summary_design_performance
#' @method print glmmplanr_meta_design
#' @export
print.glmmplanr_meta_design <- function(x, digits = 4L, ...) {
  print_design_performance(x, "Independent-study meta-analysis design", digits)
}

#' @rdname summary_design_performance
#' @method print glmmplanr_prepost_meta
#' @export
print.glmmplanr_prepost_meta <- function(x, digits = 4L, ...) {
  print_design_performance(x, "Pre/post meta-analysis design", digits)
}

#' Inspect and plot Rasch planning results
#'
#' @name rasch_plan_methods
#' @param x,object A result from `plan_rasch(bank = "fixed")` or `plan_rasch(bank = "sampled")`.
#' @param row.names,optional Arguments to the data frame method.
#' @param type The default shows attainment for a fixed bank and decisions at
#'   the tested participant/item pairs for random items. Use `"items"` for
#'   item-level errors and finite-estimate counts in a fixed bank.
#' @param target Name of a recovery target, or `"joint"` for all tolerances in
#'   the same replication. Applies to the default plot.
#' @param metric Error measure for the item plot, in logits. A positive bias
#'   means that the estimated difficulty is too high on average.
#' @inheritParams plot.glmmplanr_result
#' @param ... Additional arguments passed to data frame coercion, otherwise unused.
#' @return `summary()` and `as.data.frame()` return the full unrounded table,
#'   one row per candidate and target. `print()` returns the plan invisibly.
#'   `plot()` returns an editable ggplot. Item errors use finite estimates
#'   only. The count panel retains every item, including those with no estimate.
#'   Figures use [ggplot2::theme_bw()]. The default fixed-bank plot shows
#'   pointwise Wilson intervals for attainment across all attempted studies.
#' @examples
#' bank <- plan_rasch(bank = "fixed", item_difficulties = c(-4, -1, 0, 1, 4),
#'                    n_subj = 20L, max_error = c(difficulty = .5), nsim = 8L)
#' # Compare whole-bank attainment with the data available for each item.
#' subset(as.data.frame(bank), target == "joint")
#' bank$item_summary[c("true_difficulty", "n_finite", "bias")]
#' # A small bias at an extreme difficulty may reflect very few finite estimates.
#' plot(bank, type = "items", metric = "bias")
NULL

#' @rdname rasch_plan_methods
#' @export
as.data.frame.glmmplanr_rasch <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame(x$summary, row.names = row.names, optional = optional, ...)
}

#' @rdname rasch_plan_methods
#' @export
summary.glmmplanr_rasch <- function(object, ...) {
  as.data.frame(object)
}

rasch_dropout_text <- function(x) {
  note <- "Ability requires scores for all recruits. Any participant dropout counts as a miss."
  n <- sort(unique(x$summary$n_subj))
  upper <- (1 - x$participant_dropout)^n
  i <- which(upper < x$assurance)[1L]
  if (is.na(i)) return(note)
  paste(note, sprintf(paste0("At %d recruits, the probability of retaining everyone is %.6g%%. ",
    "The required %g%% is unreachable at this or any larger sample size, ",
    "regardless of the simulation interval."), n[i], 100 * upper[i], 100 * x$assurance))
}

rasch_decision_text <- function(x) {
  joint <- x$summary[x$summary$target == "joint", , drop = FALSE]
  if (!any(joint$decision == "pass")) {
    return(sprintf("No tested design has a confirmed pass (%d indeterminate, %d failed).",
      sum(joint$decision == "indeterminate"), sum(joint$decision == "fail")))
  }
  if (!is.null(x$item_summary)) {
    return(sprintf("Smallest tested sample with a confirmed pass: %d examinees.",
                   x$recommended_n_subj))
  }
  pairs <- sprintf("%d x %d", x$pareto$n_subj, x$pareto$n_item)
  paste("Non-dominated passing designs (examinees x items):", paste(pairs, collapse = ", "))
}

#' @rdname rasch_plan_methods
#' @export
print.glmmplanr_rasch <- function(x, ...) {
  joint <- x$summary[x$summary$target == "joint", , drop = FALSE]
  cat(if (is.null(x$item_summary)) "Random-item" else "Fixed-bank",
      "Rasch plan | Joint assurance target", sprintf("%g%%\n", 100 * x$assurance))
  cat(rasch_decision_text(x), "\n")
  if (!is.null(x$item_summary)) {
    if ("difficulty_max_abs_error" %in% names(x$max_error))
      cat("Maximum absolute difficulty error across all items:",
          x$max_error[["difficulty_max_abs_error"]], "logits\n")
    if ("difficulty" %in% names(x$max_error))
      cat("Difficulty RMSE across the bank:", x$max_error[["difficulty"]], "logits\n")
    if (isTRUE(x$items_per_subject < length(x$item_difficulties)))
      cat(sprintf("Each person receives an independent draw of %d of %d items. Check item_summary.\n",
                  x$items_per_subject, length(x$item_difficulties)))
  }
  if ("ability" %in% names(x$max_error) && isTRUE(x$participant_dropout > 0)) {
    cat(rasch_dropout_text(x), "\n")
  }
  cols <- c("n_subj", "n_item", "n_valid_fit", "n_evaluable", "n_met", "nsim",
            "mc_lo", "mc_hi", "decision")
  print(utils::head(joint[cols], 10L), digits = 3, row.names = FALSE)
  if (nrow(joint) > 10L) cat("First 10 candidates shown. See summary() for all candidates.\n")
  invisible(x)
}

rasch_report <- function(x) {
  joint <- x$summary[x$summary$target == "joint", , drop = FALSE]
  fixed <- !is.null(x$item_summary)
  setup <- if (fixed) {
    sprintf("The same %d item difficulties were used in every replication with newly sampled examinees (%s, %s).",
            length(x$item_difficulties), x$method, x$engine)
  } else {
    sprintf("Examinees and items were sampled anew in every replication (%s).", x$engine)
  }
  if (!is.null(x$scale_link)) setup <- paste(setup, "Planned cross-calibration link:", x$scale_link,
    "The recovery results are conditional on the simulated calibration and exclude link uncertainty.")
  sched_parts <- character(0)
  if (!is.null(x$items_per_subject)) {
    sched_parts <- c(
      sched_parts,
      sprintf("items_per_subject = %d (allocation seed = %s)", as.integer(x$items_per_subject), as.character(x$item_seed))
    )
  }
  if (isTRUE(x$attrition > 0)) {
    sched_parts <- c(sched_parts, sprintf("trial attrition = %.1f%%", 100 * x$attrition))
  }
  if (isTRUE(x$participant_dropout > 0)) {
    sched_parts <- c(sched_parts, sprintf("participant dropout = %.1f%%", 100 * x$participant_dropout))
  }
  if (length(sched_parts) > 0L) {
    setup <- paste(setup, sprintf("Schedule/missingness settings: %s.", paste(sched_parts, collapse = ", ")))
  }
  if ("ability" %in% names(x$max_error) && isTRUE(x$participant_dropout > 0)) {
    setup <- paste(setup, rasch_dropout_text(x))
  }
  # Report the smallest passing bank design or the non-dominated random-item pairs.
  # Without a pass, identify the tested candidate with the largest lower bound.
  selected <- if (!any(joint$decision == "pass")) {
    joint[which.max(joint$mc_lo), , drop = FALSE]
  } else if (fixed) {
    joint[joint$n_subj == x$recommended_n_subj, , drop = FALSE]
  } else x$pareto
  results <- sprintf(paste0(
    "At %d examinees and %d items, %d/%d studies met all tolerances ",
    "(%g%% Wilson Monte Carlo interval %.1f%% to %.1f%%, %s). ",
    "Fit validity was %d/%d and joint evaluability was %d/%d."),
    selected$n_subj, selected$n_item, selected$n_met, selected$nsim, 100 * x$mc_conf_level,
    100 * selected$mc_lo, 100 * selected$mc_hi, selected$decision,
    selected$n_valid_fit, selected$nsim, selected$n_evaluable, selected$nsim)
  paste(setup, sprintf("The error limits were %s, with joint assurance of %g%%.",
    paste(sprintf("%s <= %g", names(x$max_error), x$max_error), collapse = ", "), 100 * x$assurance),
    "All planned studies contributed to the denominator.", rasch_decision_text(x),
    paste(results, collapse = " "))
}

#' @rdname rasch_plan_methods
#' @export
plot.glmmplanr_rasch <- function(x, type = c("design", "items"), target = "joint",
                                 metric = c("rmse", "bias"), ..., show_annotations = FALSE) {
  type <- match.arg(type)
  if (type == "items") {
    if (is.null(x$item_summary)) cli::cli_abort("Item-level errors require a fixed bank.")
    metric <- match.arg(metric)
    items <- x$item_summary
    items$sample <- factor(items$n_subj, levels = unique(items$n_subj),
                           labels = paste(unique(items$n_subj), "examinees"))
    errors <- items
    errors$value <- items[[metric]]
    errors$measure <- if (metric == "rmse") "RMSE (logits)" else "Bias (logits)"
    items$value <- items$n_finite
    items$measure <- "Finite estimates (studies)"
    df <- rbind(errors, items)
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$true_difficulty, .data$value)) +
      ggplot2::geom_point(na.rm = TRUE, colour = plot_colours$point) +
      ggplot2::facet_grid(measure ~ sample, scales = "free_y") +
      ggplot2::labs(x = "True item difficulty (logits)", y = NULL,
        title = "Item recovery across the fixed bank",
        subtitle = sprintf("Errors use finite estimates. Counts include every item (%d studies per design).",
                           x$summary$nsim[1L])) + ggplot2::theme_bw()
    return(style_plot_annotations(p, show_annotations))
  }
  target <- match.arg(target, unique(x$summary$target))
  df <- x$summary[x$summary$target == target, , drop = FALSE]
  if (!is.null(x$item_summary)) {
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$n_subj, .data$attainment)) +
      ggplot2::geom_hline(yintercept = x$assurance, linetype = "dashed") +
      ggplot2::geom_linerange(ggplot2::aes(ymin = .data$mc_lo, ymax = .data$mc_hi), colour = plot_colours$interval) +
      ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(v) paste0(v * 100, "%")) +
      ggplot2::scale_x_continuous(breaks = sort(unique(df$n_subj))) +
      ggplot2::labs(y = "Studies meeting the target / all planned studies",
        subtitle = sprintf("%g%% Wilson Monte Carlo intervals. Dashed line at %g%% required assurance.",
                           100 * x$mc_conf_level, 100 * x$assurance))
  } else {
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$n_subj, .data$n_item)) +
      ggplot2::geom_text(
        ggplot2::aes(label = ifelse(is.finite(.data$attainment), sprintf("%.0f%%", 100 * .data$attainment), NA_character_)),
        vjust = 2.1, size = 3, color = "#374151", na.rm = TRUE
      ) +
      ggplot2::scale_x_continuous(breaks = sort(unique(df$n_subj))) +
      ggplot2::scale_y_continuous(breaks = sort(unique(df$n_item)),
        expand = ggplot2::expansion(mult = c(0.12, 0.05))) +
      ggplot2::labs(y = "Items")
    if (target == "joint" && nrow(x$pareto)) {
      p <- p + ggplot2::geom_point(data = x$pareto, shape = 1, size = 6) +
        ggplot2::labs(subtitle = "Rings mark non-dominated passing designs.")
    }
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(shape = .data$decision, colour = .data$decision), size = 3) +
    decision_colours() +
    ggplot2::scale_shape_manual(values = c(pass = 16, indeterminate = 17, fail = 4)) +
    ggplot2::labs(title = sprintf("Rasch recovery: %s target", target), x = "Examinees", shape = "Decision") +
    ggplot2::theme_bw()
  style_plot_annotations(p, show_annotations)
}

#' @rdname as_gt
#' @export
as_gt.glmmplanr_rasch <- function(x, ...) {
  gt::gt(as.data.frame(x)) |>
    gt::fmt_percent(columns = c("attainment", "mc_lo", "mc_hi"), decimals = 1)
}

#' Use the planned model structure in an analysis of observed responses
#'
#' @param x A specification from [specify_target()].
#' @param object A specification for `family()`, or a calibrated DGP for `coef()`.
#' @param ... Reserved for method extensions.
#' @return `formula()` gives the primary mixed-model formula for binary response
#'   `y` grouped by `subj`, `item` and optionally `testlet`. Give the observed
#'   factors the levels and contrast matrices from the design. For independent
#'   slopes, the formula uses `cell_id` (the row index in `design$cells`) to
#'   look up each numeric random-slope column separately. `family()` supplies
#'   the planned analysis link and guessing floor. These describe the model
#'   structure. To reproduce the analysis, also match the estimator, priors
#'   and interval method. `coef()` gives the named conditional DGP coefficients in logits.
#' @examples
#' d <- design_crossed(list(learning = c("incidental", "instruction")))
#' g <- calibrate_dgp(d, c(incidental = .60, instruction = .70),
#'                    chance = 1/3, subj_sd = .8, item_sd = .6)
#' s <- specify_target(g, "learning", analysis_re = "intercept_only")
#' print(formula(s), showEnv = FALSE)
#' family(s)
#' # Compare the conditional logit coefficient with the 10-point marginal gain.
#' coef(g)
#' predict(g)
#' @name analysis_model
NULL

#' @rdname analysis_model
#' @importFrom stats formula
#' @export
formula.glmmplanr_spec <- function(x, ...) {
  d <- x$dgp$design
  # Keep only the required lookup matrices in the returned formula environment.
  env <- new.env(parent = asNamespace("stats"))
  groups <- c("subj", "item", if (d$has_testlet) "testlet")
  block <- function(group) {
    rhs <- d[[paste0(group, "_rhs")]][[2L]]
    if (x$analysis_re == "intercept_only" || identical(rhs, 1)) {
      return(sprintf("(1 | %s)", group))
    }
    if (x$analysis_re == "maximal") return(sprintf("(%s | %s)", deparse1(rhs), group))
    nm <- paste0("Z_", group, "_cells")
    z <- d[[nm]]
    env[[nm]] <- z
    c(sprintf("(1 | %s)", group),
      sprintf("(0 + I(%s[cell_id, %dL]) | %s)", nm, seq.int(2L, ncol(z)), group))
  }
  terms <- c(deparse1(d$fixed_rhs[[2L]]), unlist(lapply(groups, block)))
  stats::as.formula(paste("y ~", paste(terms, collapse = " + ")), env = env)
}

#' @rdname analysis_model
#' @importFrom stats family
#' @export
family.glmmplanr_spec <- function(object, ...) {
  mafc_binomial(if (object$analysis_link == "match_dgp") object$dgp$chance else 0)
}

#' @rdname analysis_model
#' @importFrom stats coef
#' @export
coef.glmmplanr_dgp <- function(object, ...) {
  object$beta
}

joint_native_fit <- function(sp) {
  native <- isTRUE(sp$engine %in% c("cpp_laplace", "bayes_laplace")) ||
    identical(sp$on_singular, "switch_bayes")
  native && (identical(sp$analysis_re, "maximal") ||
    (!identical(sp$analysis_link, "logit") && isTRUE(sp$dgp$chance > 0)))
}

analysis_description <- function(sp) {
  stan <- identical(sp$engine, "stan_hmc")
  engine_label <- if (!is.null(sp$requested_engine) && !identical(sp$requested_engine, sp$engine)) {
    sprintf("%s (fallback from requested '%s')", sp$engine, sp$requested_engine)
  } else {
    sp$engine
  }
  if (identical(sp$engine, "bayes_laplace"))
    engine_label <- sprintf("regularized Laplace approximation (%s)", engine_label)
  method <- if (stan) {
    "normal approximation using the posterior mean and SD"
  } else if (sp$scale == "logit") {
    "coefficient standard error"
  } else if (sp$prob_estimand == "conditional") {
    "conditional delta method"
  } else if (identical(sp$prob_se_method, "joint_delta")) {
    if (sp$engine %in% c("lme4", "lme4_fast", "glmmTMB")) {
      "joint delta approximation using group counts for log-SD variances and omitting fixed-effect/log-SD cross terms"
    } else if (joint_native_fit(sp)) {
      "joint delta method with the full fixed-effect and covariance information matrix"
    } else {
      "joint delta method with a diagonal approximation for log-SD variances"
    }
  } else {
    sprintf("parametric bootstrap (%d refits per successful replication)", if (is.null(sp$prob_boot)) 99L else sp$prob_boot)
  }
  description <- sprintf("Primary analysis: %s, %s random effects, %s link. Target uncertainty: %s.",
    engine_label, sp$analysis_re, stats::family(sp)$link, method)
  if (joint_native_fit(sp) && sp$engine %in% c("cpp_laplace", "bayes_laplace")) {
    description <- paste(description,
      "Native joint Laplace estimation checks the fixed-effect and covariance scores. Validate coverage and false positives at the intended design.")
  }
  if (identical(sp$corr_density, "matrix"))
    description <- paste(description, "Regularized correlations use the LKJ density on the correlation matrix.")
  if (identical(sp$laplace_failure, "stan_hmc"))
    description <- paste(description, "Numerically failed regularized fits use Stan posterior means and standard deviations if diagnostics pass.")
  description
}

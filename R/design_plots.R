# Viridis samples for small marks on a white background, with a bright
# accent reserved for markers with a dark outline.
plot_colours <- list(
  point = "#440154", interval = "#2A788E", accent = "#FDE725",
  decision = c(fail = "#440154", indeterminate = "#35608D", pass = "#21908C")
)

decision_colours <- function() {
  ggplot2::scale_colour_manual(name = "Decision", values = plot_colours$decision)
}

#' Plot Performance of Direct Comparisons and Independent-Study Syntheses
#'
#' Each panel describes one candidate design. Points show simulated rates,
#' horizontal bars show pointwise Wilson Monte Carlo intervals, and counts
#' give the number of events divided by the eligible replications.
#' @param x A result of `evaluate_design(type = "fixed_words")` or `evaluate_design(type = "meta")`.
#' @param compare Optional named list of additional independent-study
#'   plans to display next to `x`. Earlier saved lists are accepted here.
#' @param label Panel name of the first independent-study plan.
#' @param condition `"planned"` shows interval availability, detection, width
#'   attainment, joint attainment and coverage, as applicable to the design.
#'   Meta-analysis plans with a ROPE criterion also show ROPE exclusion.
#'   `"null"` shows availability, Type I error and coverage.
#' @param ... Reserved for other graphical arguments.
#' @inheritParams plot.glmmplanr_result
#' @details Availability uses all attempts. Coverage uses valid intervals.
#'   Detection and attainment use all attempts for a direct comparison and the
#'   specified failure policy for a synthesis. At a zero population mean,
#'   detection measures Type I error even in the planned condition.
#'   A zero denominator is displayed
#'   as not estimable. A candidate with no attainable zero-effect null is
#'   identified in the null view. Plotting reads saved summaries without refitting.
#' @return A customizable `ggplot` object.
#' @name plot_design_performance
#' @examples
#' d <- data.frame(n_reference = c(4, 24), n_comparison = c(4, 24),
#'                 words_a = c(3, 10), words_b = c(2, 10))
#' direct <- evaluate_design(type = "fixed_words", d, nsim = 3)
#' # Three studies per condition illustrate the panels. If no interval is
#' # usable, coverage is undefined and availability is zero.
#' plot(direct)
#' plot(direct, condition = "null")
NULL

#' @rdname plot_design_performance
#' @export
plot.glmmplanr_fixed_word <- function(x, condition = c("planned", "null"), ..., show_annotations = FALSE) {
  condition <- match.arg(condition)
  s <- x$summary[x$summary$condition == condition, , drop = FALSE]
  d <- x$designs[match(s$design_id, x$designs$design_id), ]
  points <- lapply(seq_len(nrow(s)), function(i) {
    panel <- sprintf("%s | target %+.3g pp\n%d reference, %d comparison | A: %d, B: %d",
      s$design_id[i], s$truth_pp[i], d$n_reference[i], d$n_comparison[i], d$words_a[i], d$words_b[i])
    design_rate_rows(s[i, ], panel, condition, s$attempted[i], s$valid[i], s$attempted[i],
      level = .95, alpha = .05, width = x$settings$width_pp, unit = "pp", has_null = TRUE)
  })
  design_rate_plot(do.call(rbind, points), condition, "Randomized direct comparison",
    sprintf("%s on the fixed B words.", x$handoff$comparison[1]), show_annotations)
}

#' @rdname plot_design_performance
#' @export
plot.glmmplanr_meta_design <- function(x, condition = c("planned", "null"), ...,
                                        show_annotations = FALSE, compare = NULL, label = "Synthesis") {
  if (...length()) cli::cli_abort("Name compare and label and remove unused arguments.")
  if (!is.character(label) || length(label) != 1L || !is.null(dim(label)) ||
      is.na(label) || !nzchar(trimws(label))) cli::cli_abort("Supply one panel label.")
  if (!is.null(compare) && (!is.list(compare) || !length(compare) || is.null(names(compare))))
    cli::cli_abort("Supply a named list of additional synthesis plans.")
  plans <- c(stats::setNames(list(x), label), compare)
  plot_meta_designs(plans, condition = match.arg(condition), show_annotations = show_annotations)
}

plot_meta_designs <- function(plans, condition = c("planned", "null"), show_annotations = FALSE) {
  condition <- match.arg(condition)
  if (is_meta_design(plans)) plans <- list(Synthesis = plans)
  ids <- names(plans)
  if (!is.list(plans) || !length(plans) || is.null(ids) || anyNA(ids) ||
      any(!nzchar(trimws(ids))) || anyDuplicated(trimws(ids)) ||
      !all(vapply(plans, is_meta_design, logical(1)))) {
    cli::cli_abort("Supply an independent-study meta-analysis plan or a uniquely named list of such plans.")
  }
  points <- lapply(ids, function(id) {
    x <- plans[[id]]
    s <- x$summary[x$summary$condition == condition, , drop = FALSE]
    sp <- x$spec
    unit <- switch(sp$scale, pp = "pp", prob = "probability units", logit = "logit units")
    target <- if (nrow(s)) sprintf(" | target %+.3g %s", if (condition == "null") 0 else s$true_mean, unit) else ""
    panel <- sprintf("%s%s\n%d studies | %.0f learners | %.0f responses", id, target, nrow(x$studies),
      sum(as.double(x$studies$n_subj)), sum(as.double(x$studies$scheduled_trials)))
    if (identical(sp$failure_policy, "conditional"))
      panel <- paste(panel, "Attainment among successful syntheses", sep = "\n")
    if (!nrow(s)) return(data.frame(candidate = panel, metric = "Null condition",
      rate = NA_real_, lo = NA_real_, hi = NA_real_, count = NA_real_,
      denominator = NA_real_, level = sp$mc_conf_level))
    design_rate_rows(s, panel, condition, s$nsim, s$n_valid, s$attainment_denominator,
      sp$mc_conf_level, sp$alpha, sp$ci_width, unit, "null" %in% x$summary$condition,
      if (sp$criterion == "rope") sp$rope,
      null = condition == "null" || meta_zero_mean(sp, s$true_mean))
  })
  design_rate_plot(do.call(rbind, points), condition, "Independent-study meta-analysis",
    "Rates describe the pooled interval in each simulated synthesis.", show_annotations)
}

design_rate_rows <- function(s, panel, condition, attempted, valid, eligible, level, alpha,
                             width, unit, has_null, rope = NULL, null = condition == "null") {
  if (is.null(s$availability)) {
    s$availability <- valid / attempted
    ci <- wilson_mc_ci(valid, attempted, level)
    s$availability_lo <- ci[1L]
    s$availability_hi <- ci[2L]
  }
  labels <- c(availability = "Usable interval")
  if (has_null) labels["detection"] <- if (null) "Type I error" else "Detection"
  if (condition == "planned" && !is.null(width)) {
    labels["width_attainment"] <- sprintf("Full width <= %g %s", width, unit)
    if (has_null) labels["joint_attainment"] <- if (null) "Type I error and width" else "Detection and width"
  }
  if (condition == "planned" && !is.null(rope))
    labels["rope_attainment"] <- sprintf("Outside [%g, %g] %s", rope[1], rope[2], unit)
  labels["coverage"] <- sprintf("Coverage of %g%% CI", 100 * (1 - alpha))
  keys <- names(labels)
  denominators <- rep(eligible, length(keys))
  denominators[keys == "coverage"] <- valid
  denominators[keys == "availability"] <- attempted
  values <- function(suffix) unlist(s[paste0(keys, suffix)], use.names = FALSE)
  rate <- values("")
  data.frame(candidate = panel, metric = unname(labels), rate = rate, lo = values("_lo"),
    hi = values("_hi"), count = round(rate * denominators), denominator = denominators,
    level = level)
}

design_rate_plot <- function(points, condition, title, subtitle, show_annotations) {
  if (length(unique(points$level)) > 1L) {
    points$candidate <- sprintf("%s | %g%% MC interval", points$candidate, 100 * points$level)
    interval <- "pointwise Wilson MC intervals"
  } else {
    interval <- sprintf("pointwise %g%% Wilson MC intervals", 100 * points$level[1])
  }
  points$candidate <- factor(points$candidate, levels = unique(points$candidate))
  # Order each candidate's own metrics, including different width targets.
  points$row <- factor(seq_len(nrow(points)), levels = rev(seq_len(nrow(points))))
  measured <- is.finite(points$rate)
  counts <- ifelse(points$denominator == 0, "0 eligible",
    sprintf("%.0f/%.0f", points$count, points$denominator))
  points$counts <- ifelse(is.na(points$denominator), "", counts)
  points$missing <- ifelse(measured, NA_character_,
    ifelse(is.na(points$denominator), "No zero-effect null", "Not estimable"))
  p <- ggplot2::ggplot(points, ggplot2::aes(y = .data$row)) +
    ggplot2::geom_text(ggplot2::aes(label = .data$counts), x = 1.06, hjust = 0, size = 3) +
    ggplot2::geom_segment(data = points[measured, ], ggplot2::aes(x = .data$lo, xend = .data$hi,
      yend = .data$row), linewidth = .75, colour = plot_colours$interval) +
    ggplot2::geom_point(data = points[measured, ], ggplot2::aes(x = .data$rate),
      size = 1.45, colour = plot_colours$point) +
    ggplot2::geom_text(data = points[!measured, ], ggplot2::aes(label = .data$missing),
      x = .5, size = 3, colour = "grey35") +
    ggplot2::facet_wrap(~candidate, scales = "free_y", ncol = 2) +
    ggplot2::scale_y_discrete(labels = function(i) points$metric[as.integer(i)]) +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, .25), limits = c(-.045, 1.55),
      labels = function(v) paste0(100 * v, "%"), expand = c(0, 0)) +
    ggplot2::labs(title = title, subtitle = subtitle, y = NULL,
      x = sprintf("%s condition | Rate (%s) | Events/eligible", condition, interval),
      caption = "Coverage uses replications with a usable interval.") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(), plot.caption = ggplot2::element_text(hjust = 0))
  style_plot_annotations(p, show_annotations)
}

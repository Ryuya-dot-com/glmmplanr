#' Evaluate a Specified Set of Independent Participant-by-Item Studies
#'
#' Each row represents a new study drawing its own participants and items from
#' the same populations. Each replication fits the planned primary-study models
#' and pools their estimates using random-effects REML and a Knapp-Hartung
#' interval from the suggested package **metafor**. The supported response
#' model uses an ordinary logistic link (`chance = 0`) without a trial process.
#' Shared item banks require a different dependence model.
#'
#' @param spec A [specify_target()] specification for the common primary-study
#'   design, estimand, analysis and decision criterion. The width threshold
#'   and criterion here apply to the pooled confidence interval.
#' @param studies Data frame with one row per study and integer columns
#'   `n_subj` and `n_item` (total distinct items). Optional
#'   `items_per_subject` changes presentation by study. An NA in this column
#'   means full presentation. When the column is absent, the design's
#'   presentation applies. Optional unique `study_id` labels are retained in
#'   the output. Partial layouts condition on the design's item seed.
#' @param tau Between-study SD of the focal **conditional logit coefficient**,
#'   even when pooling probability differences. All other coefficients and
#'   random-effect distributions are held fixed. A new coefficient is drawn
#'   from a normal distribution independently in each study and replication.
#' @param nsim Number of outer replications per condition.
#' @param seed Integer seed for independent planned and null simulation streams.
#' @param min_studies Minimum usable studies per synthesis (at least two).
#'   Defaults to the entire specified set. Lower it explicitly if the analysis
#'   will pool available valid studies.
#' @param workers Number of parallel workers.
#' @param parallel_backend Parallel backend as in [optimize_sample_size()].
#' @details The superpopulation target is the mean true study effect, weighting
#'   studies equally in the generating population. For probability effects we
#'   integrate over study heterogeneity as well as the specified within-study
#'   target population. The inverse-variance analysis can deviate from this
#'   target when a study's precision depends on its effect. Coverage records
#'   how often the pooled interval contains the population mean. The null
#'   retains `tau` and calibrates this mean to zero on the target scale.
#'   The null condition is omitted when zero is unattainable.
#'
#'   Detection is two-sided zero exclusion, and equals the Type I error rate
#'   under the null. Widths are full interval widths in the specified units.
#'   Detection, width, joint and ROPE attainment follow the specification's
#'   failure policy. With `"effective"`, unsuccessful syntheses count as
#'   misses. With `"conditional"`, only successful syntheses contribute to
#'   those rates. Coverage and mean width always use successful syntheses.
#'   Wilson intervals quantify Monte Carlo uncertainty. Decision status
#'   applies only to the planned condition and is pointwise for this design.
#'   If the population mean is zero, detection measures Type I error even
#'   in the planned condition. Criteria requiring power have no decision
#'   in that case. Width and ROPE attainment remain available.
#' @return A list with the two-stage `summary`, pooled `replications` with usable
#'   study counts and failure messages, normalized study sizes and scheduled
#'   trial burdens (`studies`), the primary-study `effect`, and the settings.
#'   `effect$assumed_value` applies at the central coefficient. On probability
#'   scales this can differ from `summary$true_mean` when `tau` is positive.
#'   Pooled `tau2` estimates variance in squared units of the reported effect.
#'   [report_plan()] describes the protocol, assumptions, study allocations,
#'   thresholds and results from the saved object.
#'   Use `plot(x, compare = list(Alternative = y))` to compare saved candidates.
#' @examples
#' des <- design_crossed(list(condition = c("A", "B")), allocation = "latin_square")
#' dgp <- calibrate_dgp(des, c(.45, .55), subj_sd = .4, item_sd = .3)
#' spec <- specify_target(dgp, "condition", scale = "pp", prob_se_method = "joint_delta")
#' if (requireNamespace("metafor", quietly = TRUE)) {
#'   studies <- data.frame(n_subj = c(24, 32, 40), n_item = c(12, 16, 16))
#'   # Two draws per condition illustrate the distinction between the central
#'   # study (10 percentage points) and the mean over heterogeneous studies.
#'   pool <- evaluate_design(type = "meta", spec, studies, tau = .15, nsim = 2)
#'   print(pool$effect$assumed_value)
#'   pool$summary[c("condition", "true_mean", "nsim", "n_valid", "mean_width")]
#' }
#' @keywords internal
#' @usage NULL
#' @section Meta arguments:
#' ```r
#' evaluate_design(type = "meta", spec, studies, tau = 0, nsim = 100L, seed = 1L,
#'   min_studies = nrow(studies), workers = 1L,
#'   parallel_backend = c("auto", "mirai", "multicore", "sequential"))
#' ```
evaluate_meta_design <- function(spec, studies, tau = 0, nsim = 100L, seed = 1L,
                                 min_studies = nrow(studies), workers = 1L,
                                 parallel_backend = c("auto", "mirai", "multicore", "sequential")) {
  if (uses_box_muller()) {
    return(isolated_seeded_call("evaluate_meta_design", environment(), match.call()))
  }
  if (!requireNamespace("metafor", quietly = TRUE)) cli::cli_abort("Install metafor to evaluate a meta-analysis design.")
  if (!inherits(spec, "glmmplanr_spec")) cli::cli_abort("Supply a specification from specify_target().")
  check_stored_target(spec)
  if (any(spec$reporting$item_sampling %in% c("fixed_bank", "shared_bank")) ||
      identical(spec$reporting$participant_sampling, "overlapping")) {
    cli::cli_abort("This simulation requires independent samples of participants and items in each study.")
  }
  if (!is.null(spec$dgp$trial_process)) cli::cli_abort("Trial processes require single-study planning.")
  if (spec$dgp$chance != 0) cli::cli_abort("Independent-study synthesis currently supports chance = 0.")
  if (!is.numeric(tau) || !is.null(dim(tau)) || length(tau) != 1L || !is.finite(tau) || tau < 0) cli::cli_abort("tau must be a finite nonnegative SD.")
  if (!is.data.frame(studies) || nrow(studies) < 2L || !all(c("n_subj", "n_item") %in% names(studies))) {
    cli::cli_abort("studies must have at least two rows with n_subj and n_item.")
  }
  if (anyDuplicated(names(studies))) cli::cli_abort("Use unique column names in studies.")
  nsim <- validate_positive_int(nsim, "nsim")
  seed <- validate_integer_seed(seed, "seed")
  workers <- validate_positive_int(workers, "workers")
  parallel_backend <- match.arg(parallel_backend)
  min_studies <- validate_positive_int(min_studies, "min_studies", 2L)
  if (min_studies > nrow(studies)) cli::cli_abort("min_studies exceeds the specified study count.")
  des <- spec$dgp$design
  sizes <- as.data.frame(studies)[c("n_subj", "n_item")]
  if ("study_id" %in% names(studies)) {
    ids <- studies$study_id
    if (!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
        any(!nzchar(trimws(as.character(ids)))) || anyDuplicated(trimws(as.character(ids)))) {
      cli::cli_abort("study_id must identify each study with a unique nonempty label.")
    }
  }
  presented <- if ("items_per_subject" %in% names(studies)) studies$items_per_subject else des$items_per_subject
  if (is.null(presented)) presented <- sizes$n_item
  if (!is.null(dim(presented)) || !(is.numeric(presented) || (is.logical(presented) && all(is.na(presented)))))
    cli::cli_abort("items_per_subject must contain one integer or NA per study.")
  sizes$items_per_subject <- rep_len(presented, nrow(sizes))
  full <- is.na(sizes$items_per_subject)
  sizes$items_per_subject[full] <- sizes$n_item[full]
  for (name in names(sizes)) {
    if (!is.numeric(sizes[[name]]) || !is.null(dim(sizes[[name]])))
      cli::cli_abort("{name} must be an integer column.")
    sizes[[name]] <- vapply(sizes[[name]], validate_positive_int, integer(1), arg = name)
  }
  if (any(as.double(sizes$n_subj) * sizes$items_per_subject * des$trials_per_pair > .Machine$integer.max))
    cli::cli_abort("A study's scheduled trials exceed the supported index range.")
  layouts <- unique(sizes)
  key <- function(d) paste(d$n_subj, d$n_item, d$items_per_subject, sep = "/")
  layout_index <- match(key(sizes), key(layouts))
  schedules <- lapply(seq_len(nrow(layouts)), function(i) {
    d <- des
    d$items_per_subject <- layouts$items_per_subject[i]
    if (d$items_per_subject %% d$testlet_size != 0L) cli::cli_abort("Partial presentation must use whole testlets.")
    if (is.null(d$item_seed)) d$item_seed <- 1L
    generate_design_schedule(d, layouts$n_subj[i], layouts$n_item[i])
  })
  sizes$scheduled_trials <- vapply(schedules, function(s) nrow(s$trials), integer(1))[layout_index]
  if ("study_id" %in% names(studies)) sizes$study_id <- trimws(as.character(ids))
  effect <- synthesis_effect(spec)
  centers <- list(planned = spec$dgp$beta)
  if (can_define_null_target(spec)) {
    centers$null <- meta_null_center(spec, tau)
  }
  bases <- make_lecuyer_streams(seed, 2L)
  blocks <- split_indices(nsim, min(nsim, workers))
  tasks <- list()
  for (condition in names(centers)) {
    streams <- derive_rep_substreams(bases[[match(condition, c("planned", "null"))]], nsim)
    for (idx in blocks) tasks[[length(tasks) + 1L]] <- list(
      condition = condition, center = centers[[condition]], rep_idx = idx, streams = streams[idx])
  }
  run_block <- function(task) {
    sp <- spec
    sp$dgp$beta <- task$center
    sp$dgp$mu_cells[] <- drop(des$X_cells %*% task$center)
    caches <- lapply(schedules, function(s) {
      if (sp$engine %in% c("cpp_laplace", "bayes_laplace")) prepare_cpp_schedule_cache(sp, s)
    })
    rows <- lapply(seq_along(task$rep_idx), function(i) {
      with_rng_stream(task$streams[[i]], {
        shifts <- stats::rnorm(length(layout_index), sd = tau)
        estimates <- vapply(seq_along(layout_index), function(j) {
          ix <- layout_index[j]
          study <- sp
          study$dgp$beta[sp$effect_col] <- task$center[sp$effect_col] + shifts[j]
          shift <- des$X_cells[, sp$effect_col] * shifts[j]
          study$dgp$mu_cells <- sp$dgp$mu_cells + shift
          schedule <- schedules[[ix]]
          study$dgp$design$items_per_subject <- schedule$items_per_subject
          if (is.null(study$dgp$design$item_seed)) study$dgp$design$item_seed <- 1L
          cache <- caches[[ix]]
          if (!is.null(cache)) cache$mu_trial <- study$dgp$mu_cells[cache$cell_id]
          fit <- execute_single_replication(study, schedule, cache, sp$engine,
            sp$analysis_re, fast_stage = FALSE, do_compare = FALSE)$primary
          if (!isTRUE(valid_target_fit(fit$est, fit$se, fit$converged, fit$status,
                                       fit$prob_est, fit$prob_se, effect$scale))) {
            return(c(NA_real_, NA_real_))
          }
          if (effect$scale == "logit") return(c(fit$est, fit$se))
          # A common fitting unit keeps REML stopping tolerances invariant.
          c(fit$prob_est, fit$prob_se) * 100
        }, numeric(2))
        pooled <- pool_meta_estimates(estimates[1, ], estimates[2, ], min_studies, sp$alpha)
        if (effect$scale == "prob") {
          fields <- c("estimate", "lower", "upper")
          pooled[fields] <- pooled[fields] / 100
          pooled$tau2 <- pooled$tau2 / 100^2
        }
        pooled
      })
    })
    data.frame(condition = task$condition, rep = task$rep_idx, do.call(rbind, rows))
  }
  draws <- do.call(rbind, run_parallel_tasks(tasks, run_block, workers, parallel_backend))
  summaries <- lapply(names(centers), function(condition) {
    truth <- meta_effect_mean(spec, centers[[condition]], tau)
    summarize_meta_draws(draws[draws$condition == condition, ], spec, truth, nrow(sizes))
  })
  structure(list(summary = do.call(rbind, summaries), replications = draws, studies = sizes,
    effect = effect, spec = spec, tau = tau, min_studies = min_studies, seed = seed),
    class = c("glmmplanr_meta_design", "list"))
}

# Early 0.1.1 plans were saved as plain lists.
is_meta_design <- function(x) {
  inherits(x, "glmmplanr_meta_design") || (is.list(x) &&
    all(c("studies", "summary", "replications", "tau", "min_studies") %in% names(x)) &&
    inherits(x$spec, "glmmplanr_spec"))
}

# Heterogeneity can move the population mean away from the central study.
meta_zero_mean <- function(spec, truth) {
  spec$calibrated_null <- NULL
  zero_target(spec, truth)
}

meta_power_undefined <- function(spec, truth) {
  spec$criterion %in% c("power", "both", "joint") && meta_zero_mean(spec, truth)
}

meta_design_report <- function(x) {
  x$summary <- summary.glmmplanr_meta_design(x)
  sp <- x$spec
  d <- sp$dgp
  e <- synthesis_effect(sp)
  sizes <- x$studies
  ids <- if (is.null(sizes$study_id)) seq_len(nrow(sizes)) else sizes$study_id
  allocations <- sprintf("Study %s: %d participants, %d distinct items, %d items per participant, %d scheduled trials.",
    ids, sizes$n_subj, sizes$n_item, sizes$items_per_subject, sizes$scheduled_trials)
  named_values <- function(v) paste(sprintf("%s=%g", names(v), v), collapse = ", ")
  width <- if (!is.null(sp$ci_width)) sprintf("full width <= %g %s", sp$ci_width, e$unit)
  detection <- sprintf("detection in at least %g%%", 100 * sp$power_min)
  precision <- sprintf("%s in at least %g%%", width, 100 * sp$ci_assurance)
  rule <- switch(sp$criterion, power = detection, ci_width = precision,
    both = paste(detection, "and", precision, "(separate thresholds)"),
    joint = sprintf("detection and %s in the same replication in at least %g%%", width, 100 * sp$power_min),
    rope = sprintf("interval outside [%g, %g] %s in at least %g%%", sp$rope[1L], sp$rope[2L],
      e$unit, 100 * sp$power_min))
  planned <- x$summary$true_mean[x$summary$condition == "planned"]
  if (meta_power_undefined(sp, planned))
    rule <- "no power decision at a zero population mean"
  denominator <- if (sp$failure_policy == "conditional") {
    sprintf("successful syntheses, with a minimum valid fraction of %g", sp$min_valid_rate)
  } else "all replications, counting failed syntheses as misses"
  results <- vapply(seq_len(nrow(x$summary)), function(i) {
    row <- x$summary[i, ]
    null <- row$condition == "null" || meta_zero_mean(sp, row$true_mean)
    metrics <- c(detection = if (null) "Type I error" else "detection",
      width_attainment = "width attainment", joint_attainment = "joint attainment",
      coverage = "coverage")
    if (sp$criterion == "rope") metrics <- c(metrics, rope_attainment = "ROPE exclusion")
    rates <- vapply(names(metrics), function(key) {
      if (key %in% c("width_attainment", "joint_attainment") && is.null(sp$ci_width)) return(NA_character_)
      if (key %in% c("detection", "joint_attainment") && !can_define_null_target(sp)) return(NA_character_)
      denom <- if (key == "coverage") row$n_valid else row$attainment_denominator
      paste(metrics[[key]], report_mc_rate(row[[key]], denom, row[[paste0(key, "_lo")]], row[[paste0(key, "_hi")]]))
    }, character(1))
    paste(c(sprintf("%s condition: population mean %g %s. %s The attainment denominator is %d. Usable primary-study estimates %.0f/%.0f (%d failed).",
      row$condition, row$true_mean, e$unit, report_interval_yield(row$n_valid, row$nsim, row$coverage),
      row$attainment_denominator, row$n_studies * as.double(row$nsim) - row$failed_study_fits, row$n_studies * as.double(row$nsim), row$failed_study_fits),
      paste(rates[!is.na(rates)], collapse = ", "),
      if (row$n_valid) sprintf("Mean interval width %g %s.", row$mean_width, e$unit),
      if (!is.na(row$decision_status)) sprintf("Decision: %s.", row$decision_status)), collapse = " ")
  }, character(1))
  paste(c("Independent-study meta-analysis plan", e$text,
    sprintf("%d studies, %d participants and %d scheduled trials in total. Each study samples its own participants and items from common populations.",
      nrow(sizes), sum(sizes$n_subj), sum(sizes$scheduled_trials)), allocations,
    sprintf("Central-study marginal cell probabilities: %s. Participant SDs: %s. Item SDs: %s.",
      named_values(d$target_cell_probs), named_values(d$tau_subj), named_values(d$tau_item)),
    if (d$design$has_testlet) sprintf("Testlet SDs: %s. Participant-by-testlet SD: %g.",
      named_values(d$tau_testlet), d$participant_testlet_sd),
    sprintf("Between-study SD (tau) = %g on the conditional logit coefficient %s. The population target weights true study effects equally. Each replication pools estimates by inverse variance with REML and a Knapp-Hartung interval.",
      x$tau, e$effect_col), analysis_description(sp),
    sprintf("Pooled %g%% interval criterion: %s. At least %d usable studies per synthesis. Attainment uses %s. Coverage and mean width use successful syntheses.",
      100 * (1 - sp$alpha), rule, x$min_studies, denominator),
    sprintf("Brackets give pointwise %g%% Wilson Monte Carlo intervals. Seed %s.", 100 * sp$mc_conf_level, x$seed),
    results, if (!"null" %in% x$summary$condition) "A zero-effect null is unattainable for this target."),
    collapse = "\n")
}

meta_effect_mean <- function(spec, center, tau) {
  if (spec$scale == "logit") return(unname(center[spec$effect_col]))
  dgp <- spec$dgp
  X <- dgp$design$X_cells
  mu <- drop(X %*% center)
  # Independent normal effects add on the logit scale within each cell.
  # Conditional contrasts average over studies only.
  within <- if (spec$prob_estimand == "marginal") dgp_cell_re_variance(dgp) else 0
  sd <- sqrt(within + (X[, spec$effect_col] * tau)^2)
  probs <- vapply(seq_along(mu), function(i) {
    if (sd[i] == 0) return(stats::plogis(mu[i]))
    stats::integrate(function(z) stats::dnorm(z) * stats::plogis(mu[i] + sd[i] * z),
                     -Inf, Inf, rel.tol = 1e-11)$value
  }, numeric(1))
  weights <- align_cell_weights(dgp$design, spec$contrast_weights)
  sum(weights * probs) * if (spec$scale == "pp") 100 else 1
}

meta_null_center <- function(spec, tau) {
  center <- null_target_spec(spec)$dgp$beta
  if (spec$scale == "logit") return(center)
  # Shift cell logits along the signed contrast. Its mean over heterogeneity
  # increases monotonically along this direction for any attainable zero.
  weights <- spec$contrast_weights / max(abs(spec$contrast_weights))
  direction <- drop(qr.solve(spec$dgp$design$X_cells, weights))
  root <- stats::uniroot(function(s) meta_effect_mean(spec, center + s * direction, tau),
                         c(-1, 1), extendInt = "upX", tol = 1e-12)
  center + root$root * direction
}

pool_meta_estimates <- function(yi, sei, min_studies, alpha) {
  ok <- is.finite(yi) & is.finite(sei) & sei > 0
  result <- data.frame(n_usable = sum(ok), estimate = NA_real_, lower = NA_real_,
                       upper = NA_real_, tau2 = NA_real_, failure = "")
  if (sum(ok) < min_studies) {
    result$failure <- "too few usable studies"
    return(result)
  }
  fit <- tryCatch(metafor::rma.uni(yi = yi[ok], sei = sei[ok], method = "REML",
    test = "knha", level = 100 * (1 - alpha)), error = identity)
  if (inherits(fit, "error")) {
    result$failure <- conditionMessage(fit)
  } else if (!all(is.finite(c(fit$b, fit$ci.lb, fit$ci.ub, fit$tau2)))) {
    result$failure <- "nonfinite pooled result"
  } else {
    result[c("estimate", "lower", "upper", "tau2")] <- list(as.numeric(fit$b), fit$ci.lb, fit$ci.ub, fit$tau2)
  }
  result
}

summarize_meta_draws <- function(draws, spec, truth, k) {
  valid <- draws$failure == ""
  n <- nrow(draws)
  nv <- sum(valid)
  denom <- if (spec$failure_policy == "conditional") nv else n
  lo <- draws$lower[valid]
  hi <- draws$upper[valid]
  width <- hi - lo
  detect <- lo > 0 | hi < 0
  width_ok <- if (is.null(spec$ci_width)) rep(NA, nv) else width <= spec$ci_width
  hits <- c(detection = sum(detect), width_attainment = sum(width_ok),
    joint_attainment = sum(detect & width_ok), rope_attainment = sum(lo > spec$rope[2] | hi < spec$rope[1]),
    coverage = sum(lo <= truth & truth <= hi))
  if (is.null(spec$ci_width)) hits[c("width_attainment", "joint_attainment")] <- NA_integer_
  if (!can_define_null_target(spec)) hits[c("detection", "joint_attainment")] <- NA_integer_
  counts <- c(rep(denom, 4L), nv)
  intervals <- vapply(seq_along(hits), function(i) {
    wilson_mc_ci(hits[i], counts[i], spec$mc_conf_level)
  }, numeric(2))
  planned <- draws$condition[1] == "planned" && !meta_power_undefined(spec, truth)
  gate <- nv > 0 && (spec$failure_policy != "conditional" || nv / n >= spec$min_valid_rate)
  out <- data.frame(condition = draws$condition[1], scale = spec$scale, true_mean = truth,
    nsim = n, n_valid = nv, failure_rate = 1 - nv / n, attainment_denominator = denom,
    n_studies = k, mean_usable = mean(draws$n_usable), failed_study_fits = sum(k - draws$n_usable),
    mean_width = if (nv) mean(width) else NA_real_, decision_status = if (planned)
      compute_decision_status(spec, gate, intervals[, 1], intervals[, 2], intervals[, 4], intervals[, 3])
      else NA_character_)
  for (i in seq_along(hits)) {
    metric <- names(hits)[i]
    out[[metric]] <- if (counts[i]) unname(hits[i]) / counts[i] else NA_real_
    out[[paste0(metric, "_lo")]] <- intervals[1, i]
    out[[paste0(metric, "_hi")]] <- intervals[2, i]
  }
  out
}

# A repeat is another response at the same row of the original assignment.
# Retain both grouping IDs so simulate_fast_y_keep draws shared latent effects.
correlation_schedule <- function(design, row, shuffle = FALSE) {
  n <- compute_scheduled_trials(design, row$n_subj, row$n_item)
  if (as.double(n) * row$repeats > .Machine$integer.max)
    cli::cli_abort("Too many scheduled responses.")
  sc <- generate_design_schedule(design, row$n_subj, row$n_item)
  if (!isTRUE(sc$identifiable)) cli::cli_abort("{sc$identifiability_reason}")
  if (row$repeats == 1L) return(sc)
  if (any(c(design$position_balance, design$transition_balance)) || !is.null(design$max_run))
    cli::cli_abort("Repeated cycles cannot guarantee order constraints across cycle boundaries.")
  n <- nrow(sc$trials)
  m <- n %/% sc$n_subj
  if (shuffle && !is.null(design$order_seed)) {
    # Preserve the first cycle and re-randomize within participants thereafter.
    cycle_seed <- (as.double(design$order_seed) + 1) %% .Machine$integer.max
    tr <- with_rng_stream(cycle_seed, {
      cycles <- lapply(seq_len(row$repeats - 1L), function(k) order_trials(sc$trials, design))
      do.call(rbind, c(list(sc$trials), cycles))
    })
    tr$trial_position <- rep(seq_len(m), times = sc$n_subj * row$repeats)
  } else {
    tr <- sc$trials[rep(seq_len(n), times = row$repeats), , drop = FALSE]
  }
  tr$trial_position <- tr$trial_position + rep(seq_len(row$repeats) - 1L, each = n) * m
  tr$trial_id <- (tr$subj_id - 1L) * (m * row$repeats) + tr$trial_position
  if (!is.null(design$block_size))
    tr$block_id <- 1L + (tr$trial_position - 1L) %/% design$block_size
  sc$trials <- tr
  sc$trials_per_pair <- sc$trials_per_pair * row$repeats
  sc$n_trials_full <- sc$n_trials_scheduled <- nrow(tr)
  sc$n_trials_expected <- as.integer(round(nrow(tr) * (1 - design$attrition) * (1 - dropout_rate(design))))
  stamp_schedule(sc)
}

# The joint covariance is packed by upper triangle in column order, after beta.
# Differentiate atanh(S[1,j] / sqrt(S[1,1] * S[j,j])) on that physical scale.
rho_interval <- function(S, j, V, offset, z) {
  missing <- c(estimate = NA_real_, lo = NA_real_, hi = NA_real_)
  a <- S[1, 1]
  b <- S[j, j]
  if (!is.finite(a) || !is.finite(b) || min(a, b) <= 0) return(missing)
  r <- S[1, j] / sqrt(a * b)
  if (!is.finite(r) || abs(r) >= 1) return(missing)
  k <- offset + c(1, (j - 1) * j / 2 + 1, j * (j + 1) / 2)
  if (is.null(V) || nrow(V) < max(k)) return(missing)
  grad <- c(-r / (2 * a), 1 / sqrt(a * b), -r / (2 * b)) / (1 - r^2)
  v <- drop(crossprod(grad, V[k, k] %*% grad))
  if (!is.finite(v) || v <= 0) return(missing)
  c(estimate = r, lo = tanh(atanh(r) - z * sqrt(v)), hi = tanh(atanh(r) + z * sqrt(v)))
}

correlation_block <- function(task) {
  sp <- task$spec
  des <- sp$dgp$design
  sc <- correlation_schedule(des, task$row, !is.null(task$history))
  cache <- prepare_cpp_schedule_cache(sp, sc)
  if (!is.null(task$history)) cache <- repetition_cache(cache, sc$trials, task$history)
  rows <- lapply(task$streams, function(stream) with_rng_stream(stream, {
    dat <- simulate_fast_y_keep(cache)
    correlation_fit(sp, sc, cache, dat)
  }))
  data.frame(condition = task$condition, k = task$rep_idx, do.call(rbind, rows))
}

correlation_fit <- function(sp, sc, cache, dat) {
  des <- sp$dgp$design
  z <- stats::qnorm(1 - sp$alpha / 2)
  q <- ncol(des$Z_subj_cells)
  js <- match(sp$effect_col, colnames(des$Z_subj_cells))
  ji <- match(sp$effect_col, colnames(des$Z_item_cells))
  p <- ncol(des$X_cells) + length(colnames(dat$history_terms))
  run <- function(engine, re) fit_via_cpp_cached(dat, cache, sp, engine == "bayes_laplace", re, FALSE)
  fit <- apply_fit_policy(run, sp$engine, "maximal", sp$on_singular, FALSE)
  f <- fit$primary
  valid <- isTRUE(valid_target_fit(f$est, f$se, f$converged, f$status, f$prob_est, f$prob_se, sp$scale))
  usable <- valid && !isTRUE(fit$final_sing) && fit$action != "reduce_corr"
  if (usable && !is.null(dat$keep)) {
    obs <- covariance_support(sc$trials[dat$keep, , drop = FALSE], des, "maximal")
    usable <- isTRUE(obs[1] == obs[2])
  }
  s <- i <- rep(NA_real_, 3L)
  if (usable) {
    s <- rho_interval(f$Sigma_subj, js, f$joint_vcov, p, z)
    i <- rho_interval(f$Sigma_item, ji, f$joint_vcov, p + q * (q + 1) / 2, z)
  }
  out <- data.frame(status = f$status, action = fit$action, initial_singular = fit$sing_init,
    valid = valid, beta = f$est, se = f$se, nobs = dat$nobs,
    subj = s[[1]], subj_lo = s[[2]], subj_hi = s[[3]],
    item = i[[1]], item_lo = i[[2]], item_hi = i[[3]])
  if (!is.null(cache$history)) {
    out$restarted <- isTRUE(f$restarted)
    for (nm in c("learning", "differential", "fatigue", "memory")) {
      j <- match(nm, colnames(dat$history_terms))
      out[[nm]] <- if (valid && !is.na(j)) f$beta_full[ncol(des$X_cells) + j] else NA_real_
    }
  }
  out
}

correlation_truth <- function(sp) {
  if (!inherits(sp, "glmmplanr_spec") || sp$criterion != "power" || sp$scale != "logit" ||
      sp$analysis_re != "maximal" || !sp$engine %in% c("bayes_laplace", "cpp_laplace") ||
      sp$failure_policy != "effective" || identical(sp$laplace_failure, "stan_hmc") ||
      sp$analysis_link != "match_dgp")
    cli::cli_abort("Use a maximal native logit power specification with the generating link, effective failures and no HMC fallback.")
  check_search_target(sp)
  g <- sp$dgp
  if (!is.null(g$trial_process) || !is.null(g$position_distribution) || testlet_interaction_sd(g) > 0)
    cli::cli_abort("Use history for repeated responses. Do not combine trial_process or participant-by-testlet interactions with this search.")
  vapply(c(subj = "subj", item = "item"), function(group) {
    Z <- g$design[[paste0("Z_", group, "_cells")]]
    j <- match(sp$effect_col, colnames(Z))
    S <- g[[paste0("Sigma_", group)]]
    if (is.na(j) || j == 1L || colnames(Z)[1] != "(Intercept)" ||
        any(diag(S)[c(1L, j)] <= 0))
      cli::cli_abort("Both groups need positive intercept and target slope SDs for that correlation.")
    stats::cov2cor(S)[1L, j]
  }, numeric(1L))
}

# Require paired accuracy. Multiplying two marginal success rates would assume
# independence of two estimates made using the very same responses.
correlation_summary <- function(draws, sp, truth, max_error, max_width) {
  z <- stats::qnorm(1 - sp$alpha / 2)
  detected <- draws$valid & abs(draws$beta / draws$se) > z
  covered <- draws$valid & abs(draws$beta - sp$true_beta) <= z * draws$se
  mean_if <- function(x, ok) if (any(ok)) mean(x[ok]) else NA_real_
  out <- list(n = nrow(draws), valid = mean(draws$valid),
              coverage = mean_if(covered, draws$valid), detection = mean(detected))
  both <- draws$valid
  for (g in names(truth)) {
    est <- draws[[g]]
    lo <- draws[[paste0(g, "_lo")]]
    hi <- draws[[paste0(g, "_hi")]]
    ok <- draws$valid & is.finite(est) & is.finite(lo) & is.finite(hi)
    err <- est - truth[[g]]
    hit <- ok & abs(err) <= max_error[[g]]
    if (!is.null(max_width)) hit <- hit & hi - lo <= max_width[[g]]
    both <- both & hit
    m <- list(truth = truth[[g]], valid = mean(ok), bias = mean_if(err, ok),
              rmse = sqrt(mean_if(err^2, ok)), width = mean_if(hi - lo, ok),
              coverage = mean_if(lo <= truth[[g]] & truth[[g]] <= hi, ok),
              accuracy = mean(hit))
    out[paste0(g, "_", names(m))] <- m
  }
  out$accuracy <- mean(both)
  out$joint <- mean(both & detected)
  as.data.frame(out)
}

# Equal-tailed Clopper-Pearson bounds, simultaneous over every decision
# in the supplied search. No independence between criteria is assumed.
correlation_checks <- function(rates, sp, assurance, joint_min, min_coverage, max_type1, tail) {
  alt <- rates[rates$condition == "planned", ]
  nul <- rates[rates$condition == "null", ]
  limit <- c(power = unname(sp$power_min), accuracy = assurance, planned_valid = unname(sp$min_valid_rate),
             null_valid = unname(sp$min_valid_rate), joint = joint_min,
             coverage = min_coverage, subj_coverage = min_coverage,
             item_coverage = min_coverage, type1 = max_type1)
  rate <- c(power = alt$detection, accuracy = alt$accuracy, planned_valid = alt$valid,
            null_valid = nul$valid, joint = alt$joint,
            coverage = alt$coverage, subj_coverage = alt$subj_coverage,
            item_coverage = alt$item_coverage, type1 = nul$detection)[names(limit)]
  n <- rep(alt$n, length(limit))
  n[names(limit) == "coverage"] <- round(alt$n * alt$valid)
  n[names(limit) == "subj_coverage"] <- round(alt$n * alt$subj_valid)
  n[names(limit) == "item_coverage"] <- round(alt$n * alt$item_valid)
  k <- round(rate * n)
  k[n == 0] <- 0
  lo <- ifelse(k == 0, 0, stats::qbeta(tail, pmax(1, k), n - k + 1))
  hi <- ifelse(k == n, 1, stats::qbeta(tail, k + 1, pmax(1, n - k), lower.tail = FALSE))
  upper <- names(limit) == "type1"
  pass <- ifelse(upper, hi <= limit, lo >= limit)
  fail <- ifelse(upper, lo > limit, hi < limit)
  data.frame(metric = names(limit), hits = unname(k), denominator = n, rate = unname(rate),
             lo = unname(lo), hi = unname(hi), limit = unname(limit),
             status = ifelse(fail, "fail", ifelse(pass & n > 0, "pass", "indeterminate")),
             row.names = NULL)
}

correlation_limits <- function(x, field) {
  if (is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.null(names(x)))
    x <- c(subj = x, item = x)
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 2L ||
      !setequal(names(x), c("subj", "item")) || any(!is.finite(x) | x <= 0 | x > 2))
    cli::cli_abort("{field} must be in (0, 2], scalar or named subj and item.")
  x
}

rank_correlation_designs <- function(designs, checks) {
  status <- function(id) {
    s <- checks$status[checks$id == id]
    if ("fail" %in% s) "fail" else if (length(s) && all(s == "pass")) "pass" else "indeterminate"
  }
  designs$status <- vapply(designs$id, status, character(1L))
  designs <- designs[order(designs$cost, designs$trials, designs$n_subj,
                           designs$n_item, designs$repeats), , drop = FALSE]
  ok <- which(designs$status == "pass")
  best <- if (length(ok)) designs[ok[1L], , drop = FALSE]
  list(designs = designs, optimal = best,
       minimum_certified = length(ok) > 0L &&
         !any(designs$cost < best$cost & designs$status != "fail"))
}

#' Plan for power and accurate recovery of two random-effect correlations
#'
#' Compare participant counts, item counts and repeated presentations.
#' The targets are the participant and item population correlations between
#' the random intercept and the slope for the selected fixed-effect column.
#' Both the intercept and the interpretation of its correlation depend on
#' the design's contrast coding.
#'
#' @param spec A [specify_target()] logit power target, or a uniquely named
#'   list of targets with the same design, effect, alpha and Monte Carlo
#'   confidence. Every scenario must pass. Use positive intercept and slope
#'   SDs, `analysis_re = "maximal"`, the generating link, `failure_policy =
#'   "effective"` and a native Laplace engine without Stan recovery.
#' @param designs Data frame with unique integer combinations of `n_subj`,
#'   `n_item` and `repeats`. Count cycles including the first. Each cycle
#'   presents every scheduled row once with unchanged people, items and
#'   conditions. A Latin square assigns one condition per scheduled pair.
#'   A fully crossed design can assign several conditions per pair per cycle.
#' @param max_error Maximum absolute estimation error on the correlation
#'   scale. Supply one number or `c(subj = ..., item = ...)` in (0, 2].
#' @param assurance Required probability that both correlations meet their
#'   accuracy limits in the same planned study.
#' @param max_width Optional maximum full interval width in correlation
#'   units, specified like `max_error`. When set, the accuracy event also
#'   requires both intervals to meet their respective width limits.
#' @param joint_min Optional minimum probability of detection and accurate
#'   recovery of both correlations in the same planned study.
#' @param min_coverage Optional minimum coverage for the fixed effect and
#'   each correlation among their usable intervals under the planned effect.
#' @param max_type1 Optional maximum unconditional null detection probability.
#' @param costs Nonnegative unit costs named `subj`, `item`, `trial`.
#'   At least one cost must be positive. The default minimizes the total
#'   number of scheduled responses.
#' @param nsim Monte Carlo replications per allocation, scenario and condition.
#'   This is separate from the number of repeated presentations.
#' @param seed Integer seed. Designs share random streams for paired
#'   comparisons. Use a fresh seed to confirm a selected design.
#' @param workers Number of workers for replication blocks.
#' @param keep_estimates Return replication-level estimates and intervals,
#'   including fitted history coefficients when applicable.
#' @param history Optional [repetition_process()] shared across scenarios,
#'   or a named list matching the targets. Uses [repeated_schedule()].
#'   The target is the initial direct coefficient. The two correlations
#'   refer to the random intercept and this slope before practice.
#' @param max_responses Optional positive integer cap on scheduled responses
#'   per person before dropout. Excludes over-limit allocations before
#'   simulation and multiplicity adjustment, recording a responses failure.
#'
#' @details
#' The model draws participant and item effects once per study. Without
#' history, responses are independent given the random effects. Dropout removes
#' all of that person's trials. With history, simulation conditions on previous
#' responses. By default the analysis estimates practice, differential practice,
#' position and memory when pairs recur. Set `adjust = FALSE` in
#' [repetition_process()] to assess omission of these predictors. Multiple
#' cycles cannot resolve exact confounding of the grouping factors.
#'
#' A design must have full scheduled latent covariance rank. A deficient
#' rank fails the check. An unavailable rank leaves it indeterminate.
#' A singular final ML fit, removed correlation,
#' deficient observed rank or unusable interval cannot count as successful
#' recovery. Fixed-effect detection follows the specified singularity policy.
#' All attempts count in power, accuracy and joint attainment. Bias, root
#' mean squared error, interval width and coverage use usable estimates.
#' Approximate correlation intervals use a Fisher transformation and the
#' delta method with the full fitted joint covariance. Their calibration
#' depends on the design and regularization. Include plausible nonzero and
#' zero correlations to assess shrinkage. Accuracy at one truth alone
#' cannot establish identifiability.
#'
#' Both planned and null fixed-effect validity must meet `spec$min_valid_rate`.
#' Detection under the planned effect must meet `spec$power_min`. All
#' decision bounds use exact binomial intervals with a Bonferroni adjustment
#' over the feasible grid, scenarios and active checks at the specified
#' Monte Carlo confidence. A point estimate above a threshold may still
#' leave a decision indeterminate. Prespecify the grid and simulation
#' budget. Exploration across multiple searches requires fresh confirmation.
#'
#' @return A list with ranked `designs`, the cheapest passing `optimal` row
#'   (NULL when none pass), and `minimum_certified` indicating that every
#'   cheaper candidate in the supplied grid failed. Ties favor fewer trials,
#'   participants, items and repeats in that order. `results` contains null
#'   and planned performance by scenario for estimable designs. `checks`
#'   gives counts, bounds, limits and decisions by design ID. Also returns
#'   `specs`, `settings` and optional `estimates`. A one-row grid evaluates a
#'   single allocation.
#' @examples
#' d <- design_crossed(list(method = c("A", "B")))
#' g <- calibrate_dgp(d, c(.60, .70), chance = 1/3, subj_sd = c(.8, .32),
#'                    item_sd = c(.6, .28), corr_structure = .35)
#' sp <- specify_target(g, "method", "logit", analysis_re = "maximal")
#' choices <- expand.grid(n_subj = c(24, 48), n_item = 24, repeats = c(1, 2))
#' # A cap of 36 answers excludes the 48-answer schedules. Three simulations
#' # cannot confirm 80% accuracy, even if both correlations meet the limit
#' # in every study. Use a larger prespecified budget for decisions.
#' p <- optimize_correlation(sp, choices, max_error = .25, max_responses = 36,
#'                           nsim = 3, seed = 84)
#' p$designs[c("n_subj", "n_item", "repeats", "per_participant", "status")]
#' @seealso [optimize_sample_size()], [validate_design_point()], [fit_repeated_responses()]
#' @export
optimize_correlation <- function(
  spec, designs, max_error, assurance = .8, max_width = NULL, joint_min = NULL,
  min_coverage = NULL, max_type1 = NULL, costs = c(subj = 0, item = 0, trial = 1),
  nsim = 500L, seed = 2026L, workers = 1L, keep_estimates = FALSE,
  history = NULL, max_responses = NULL
) {
  if (uses_box_muller())
    return(isolated_seeded_call("optimize_correlation", environment(), match.call()))
  specs <- if (inherits(spec, "glmmplanr_spec")) list(main = spec) else spec
  if (!is.list(specs) || !length(specs) || is.null(names(specs)) ||
      anyNA(names(specs)) || any(!nzchar(trimws(names(specs)))) || anyDuplicated(names(specs)))
    cli::cli_abort("Supply a target or a named list of targets with unique scenario names.")
  truths <- lapply(specs, correlation_truth)
  main <- specs[[1L]]
  des <- main$dgp$design
  comparable <- function(s) {
    d <- s$dgp$design
    d[c("fixed_rhs", "subj_rhs", "item_rhs", "testlet_rhs")] <- NULL
    list(design = d, effect = s$effect_col, alpha = s$alpha, confidence = s$mc_conf_level)
  }
  histories <- repetition_scenarios(history, specs, des)
  if (!is.null(max_responses)) max_responses <- validate_positive_int(max_responses, "max_responses")
  common <- comparable(main)
  if (!all(vapply(specs, function(s) identical(common, comparable(s)), logical(1L))))
    cli::cli_abort("Use the same design, target coefficient, alpha and Monte Carlo confidence in each scenario.")
  fields <- c("n_subj", "n_item", "repeats")
  if (!is.data.frame(designs) || !nrow(designs) || ncol(designs) != 3L ||
      !setequal(names(designs), fields) || anyDuplicated(designs))
    cli::cli_abort("Supply one unique row per design with n_subj, n_item and repeats.")
  designs <- as.data.frame(designs)[fields]
  rownames(designs) <- NULL
  for (nm in fields) {
    x <- designs[[nm]]
    if (!is.numeric(x) || !is.null(dim(x)) ||
        any(!is.finite(x) | x != floor(x) | x < 1 | x > .Machine$integer.max))
      cli::cli_abort("Design counts must be positive integers.")
    designs[[nm]] <- as.integer(x)
  }
  if (!is.numeric(costs) || !is.null(dim(costs)) || length(costs) != 3L ||
      !setequal(names(costs), c("subj", "item", "trial")) ||
      any(!is.finite(costs) | costs < 0) || !any(costs > 0))
    cli::cli_abort("Use finite nonnegative costs named subj, item and trial with at least one positive cost.")
  max_error <- correlation_limits(max_error, "max_error")
  if (!is.null(max_width)) max_width <- correlation_limits(max_width, "max_width")
  for (x in list(assurance, joint_min, min_coverage, max_type1)) {
    if (!is.null(x) && (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1))
      cli::cli_abort("Probability thresholds must be strictly between zero and one.")
  }
  if (is.null(assurance)) cli::cli_abort("Specify the required correlation assurance.")
  if (!rlang::is_bool(keep_estimates)) cli::cli_abort("keep_estimates must be TRUE or FALSE.")
  nsim <- validate_positive_int(nsim, "nsim")
  seed <- validate_integer_seed(seed)
  workers <- validate_positive_int(workers, "workers")
  designs$id <- seq_len(nrow(designs))
  designs$rank <- designs$parameters <- NA_real_
  m <- if (is.null(des$items_per_subject)) designs$n_item else des$items_per_subject
  per_pair <- if (is.null(des$trials_per_pair)) 1L else des$trials_per_pair
  designs$per_participant <- as.double(m) * per_pair * designs$repeats
  designs$trials <- as.double(designs$n_subj) * designs$per_participant
  feasible <- if (is.null(max_responses)) rep(TRUE, nrow(designs)) else
    designs$per_participant <= max_responses
  for (id in designs$id[feasible]) {
    sc <- correlation_schedule(des, designs[id, ], !is.null(histories))
    support <- covariance_support(sc$trials, des, "maximal")
    designs$rank[id] <- support[["rank"]]
    designs$parameters[id] <- support[["parameters"]]
    stopifnot(designs$trials[id] == nrow(sc$trials))
  }
  designs$cost <- costs[["subj"]] * designs$n_subj + costs[["item"]] * designs$n_item +
    costs[["trial"]] * designs$trials
  if (any(!is.finite(designs$cost))) cli::cli_abort("Non-finite total cost.")
  if (any(feasible)) {
    streams <- validation_streams(seed, nsim)
    blocks <- split_indices(nsim, min(nsim, workers))
  }
  n_checks <- 4L + length(joint_min) + 3L * length(min_coverage) + length(max_type1)
  tail <- (1 - main$mc_conf_level) / (2 * max(1L, sum(feasible)) * length(specs) * n_checks)
  estimates <- results <- checks <- list()
  for (scenario in names(specs)) {
    sp <- specs[[scenario]]
    conditions <- list(null = null_target_spec(sp), planned = sp)
    for (id in designs$id) {
      if (!feasible[id]) {
        checks[[length(checks) + 1L]] <- data.frame(id = id, scenario = scenario,
          metric = "responses", hits = NA_integer_, denominator = NA_integer_,
          rate = NA_real_, lo = NA_real_, hi = NA_real_, limit = max_responses, status = "fail")
        next
      }
      if (!isTRUE(designs$rank[id] == designs$parameters[id])) {
        checks[[length(checks) + 1L]] <- data.frame(id = id, scenario = scenario, metric = "rank", hits = NA_integer_,
          denominator = NA_integer_, rate = NA_real_, lo = NA_real_, hi = NA_real_, limit = NA_real_,
          status = if (is.na(designs$rank[id])) "indeterminate" else "fail")
        next
      }
      tasks <- list()
      for (cond in names(conditions)) for (idx in blocks) {
        tasks[[length(tasks) + 1L]] <- list(spec = conditions[[cond]], row = designs[id, ], history = histories[[scenario]],
          condition = cond, rep_idx = idx, streams = streams[[cond]][idx])
      }
      draws <- do.call(rbind, run_parallel_tasks(tasks, correlation_block, workers, "auto"))
      rates <- do.call(rbind, lapply(names(conditions), function(cond)
        data.frame(condition = cond, correlation_summary(draws[draws$condition == cond, ],
          conditions[[cond]], truths[[scenario]], max_error, max_width))))
      evidence <- correlation_checks(rates, sp, unname(assurance), unname(joint_min),
                                     unname(min_coverage), unname(max_type1), tail)
      results[[length(results) + 1L]] <- data.frame(id = id, scenario = scenario, rates)
      checks[[length(checks) + 1L]] <- data.frame(id = id, scenario = scenario, evidence)
      if (keep_estimates)
        estimates[[length(estimates) + 1L]] <- data.frame(id = id, scenario = scenario, draws)
    }
  }
  checks <- do.call(rbind, checks)
  ranked <- rank_correlation_designs(designs, checks)
  c(ranked, list(results = do.call(rbind, results), checks = checks,
    estimates = do.call(rbind, estimates), specs = specs,
    settings = list(nsim = nsim, seed = seed, max_error = max_error, max_width = max_width,
      assurance = assurance, joint_min = joint_min, min_coverage = min_coverage,
      max_type1 = max_type1, costs = costs, tail_probability = tail,
      history = histories, max_responses = max_responses)))
}

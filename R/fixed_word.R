#' Plan a Randomized Direct Comparison on a Fixed Word List
#'
#' Compares candidate designs for one study. Learners are randomly allocated
#' between two methods and answer every fixed B word once at Post. A words
#' contribute to workload. The method contrast uses B responses alone.
#' @param designs Data frame with one row per candidate and integer columns
#'   `n_reference`, `n_comparison` (learners assigned to each method, at least
#'   two per arm), `words_a` (zero or more) and `words_b` (one or more).
#'   Optional `design_id` identifies each candidate. Optional list-column
#'   `b_difficulty` supplies a finite vector of fixed logit difficulties per
#'   candidate, one per B word. Higher values mean harder words. Names, when
#'   supplied, identify the B words. A NULL entry uses the default bank.
#' @param post_prob Two marginal B probabilities in reference, comparison
#'   order, strictly between zero and one. Optional unique names label the
#'   methods. Under the null both arms use the reference probability.
#' @param learner_sd Generating SD of the normal learner intercept on the logit scale.
#' @param word_sd Scale of the reference normal difficulty distribution. Default
#'   B banks use its equally spaced midpoint quantiles, ordered hardest first.
#'   Each bank is fixed throughout its simulations.
#' @param width_pp Target full width of the 95 percent interval in percentage points.
#' @param nsim Number of simulated studies for each candidate and condition.
#' @param seed Reproducible random seed. Candidates start from the same seed.
#' @details The estimand is comparison minus reference Post accuracy, averaged
#'   equally over the specified B words and over the target learner population.
#'   Within each arm a Rasch logistic model estimates fixed word difficulties
#'   and a separate learner-intercept variance by marginal maximum likelihood.
#'   The Wald interval uses the joint observed information for word
#'   difficulties and log learner SD. An arm with a constant item, a variance
#'   boundary, or an unavailable SE cannot supply the planned interval. With
#'   just one B word, the learner variance is unidentifiable. With two B
#'   words that both vary, if every learner answering one correctly also
#'   answers the other correctly, the variance has no finite maximum
#'   likelihood estimate. The arm reports `unbounded learner variance`.
#'
#'   Reference responses are shared across null and planned conditions. The
#'   two comparison conditions use the same learner effects and uniforms.
#'   Reusing the seed can correlate results across candidates. Detection,
#'   width and joint attainment count failed fits as misses. Coverage and
#'   mean width use valid intervals. `coverage` divides the number of covering
#'   intervals by the number of valid intervals. `covering_yield` divides it
#'   by all attempts. Monte Carlo intervals are pointwise Wilson intervals.
#'   All calculations condition on the fixed B bank.
#'   Generation assumes a common method shift on the logit scale across B
#'   words and no carryover from A. Changing a B difficulty changes both
#'   arms. A method-by-word interaction requires a different generator.
#' @return A list with `designs` (allocation and response burden), `banks`
#'   (named fixed difficulties), `summary` (counts, rates and Monte Carlo
#'   bounds by candidate and condition), `replications` (estimates, SEs,
#'   interval limits and arm-specific status), `handoff` (one planned
#'   effect per candidate, with empty observed estimate and SE), and `settings`.
#'   Candidate rows are alternative protocols for one study. After data
#'   collection, enter the observed estimate and its sampling SE in the row
#'   for the chosen protocol. [synthesis_effect()] returns the template and
#'   [report_plan()] summarizes the design.
#'   Use [plot()][plot_design_performance] to compare candidates graphically.
#' @examples
#' layouts <- data.frame(n_reference = c(5, 24), n_comparison = c(5, 24),
#'                       words_a = c(3, 10), words_b = c(2, 10))
#' direct <- evaluate_design(type = "fixed_words", layouts,
#'   post_prob = c(paired_association = .62, gap_filling = .67), nsim = 4)
#' # The planned advantage is 5 percentage points. Inspect interval availability
#' # before interpreting detection. Four attempts only illustrate the output.
#' direct$summary[c("design_id", "condition", "truth_pp", "valid",
#'                  "attempted", "detected")]
#' @keywords internal
#' @usage NULL
#' @section Fixed words arguments:
#' ```r
#' evaluate_design(type = "fixed_words", designs, post_prob = c(reference = .62,
#'   comparison = .67), learner_sd = .8, word_sd = .6, width_pp = 8, nsim = 100L,
#'   seed = 1L)
#' ```
evaluate_fixed_word_design <- function(designs, post_prob = c(reference = .62, comparison = .67),
                                       learner_sd = .8, word_sd = .6, width_pp = 8,
                                       nsim = 100L, seed = 1L) {
  if (uses_box_muller()) return(isolated_seeded_call("evaluate_fixed_word_design", environment(), match.call()))
  required <- c("n_reference", "n_comparison", "words_a", "words_b")
  if (!is.data.frame(designs) || !nrow(designs) || anyDuplicated(names(designs)) ||
      !all(required %in% names(designs)))
    cli::cli_abort("Supply a nonempty design table with columns {toString(required)}.")
  layouts <- as.data.frame(designs)[required]
  minimum <- c(2L, 2L, 0L, 1L)
  for (j in seq_along(required)) {
    if (!is.numeric(layouts[[j]]) || !is.null(dim(layouts[[j]])))
      cli::cli_abort("{required[j]} must be a numeric column of integer counts.")
    layouts[[j]] <- vapply(layouts[[j]], validate_positive_int, integer(1), required[j], minimum[j])
  }
  id <- designs[["design_id"]]
  if (!is.null(id) && (!is.atomic(id) || !is.null(dim(id))))
    cli::cli_abort("Supply a unique nonempty design_id for each candidate.")
  layouts$design_id <- if (is.null(id)) as.character(seq_len(nrow(layouts))) else as.character(id)
  if (anyNA(layouts$design_id) || any(!nzchar(trimws(layouts$design_id))) || anyDuplicated(layouts$design_id))
    cli::cli_abort("Supply a unique nonempty design_id for each candidate.")
  if (!is.numeric(post_prob) || !is.null(dim(post_prob)) || length(post_prob) != 2L ||
      any(!is.finite(post_prob) | post_prob <= 0 | post_prob >= 1))
    cli::cli_abort("Supply two finite Post probabilities strictly between zero and one.")
  if (is.null(names(post_prob))) names(post_prob) <- c("reference", "comparison")
  methods <- names(post_prob)
  if (anyNA(methods) || any(!nzchar(trimws(methods))) || anyDuplicated(trimws(methods)))
    cli::cli_abort("Use two distinct nonempty method names.")
  for (key in c("learner_sd", "word_sd", "width_pp")) {
    v <- get(key)
    if (!is.numeric(v) || !is.null(dim(v)) || length(v) != 1L || !is.finite(v) || v < 0)
      cli::cli_abort("{key} must be one finite nonnegative number.")
  }
  if (width_pp == 0) cli::cli_abort("width_pp must be positive.")
  nsim <- validate_positive_int(nsim, "nsim")
  seed <- validate_integer_seed(seed)
  learners <- as.double(layouts$n_reference) + layouts$n_comparison
  layouts$total_responses <- learners * (as.double(layouts$words_a) + layouts$words_b)
  layouts$b_responses <- learners * layouts$words_b
  if (any(layouts$b_responses > .Machine$integer.max))
    cli::cli_abort("The number of B responses exceeds the supported index range.")
  supplied <- designs[["b_difficulty"]]
  if (!is.null(supplied) && (!is.list(supplied) || !is.null(dim(supplied))))
    cli::cli_abort("Supply b_difficulty as a list-column, with one bank per candidate.")
  banks <- lapply(seq_len(nrow(layouts)), function(i) {
    k <- layouts$words_b[i]
    b <- supplied[[i]]
    if (is.null(b)) b <- -word_sd * stats::qnorm((seq_len(k) - .5) / k)
    if (!is.numeric(b) || !is.null(dim(b)) || length(b) != k || any(!is.finite(b)))
      cli::cli_abort("b_difficulty must contain one finite difficulty per B word.")
    if (is.null(names(b))) names(b) <- paste0("B", seq_len(k))
    if (anyNA(names(b)) || any(!nzchar(trimws(names(b)))) || anyDuplicated(trimws(names(b))))
      cli::cli_abort("Use distinct nonempty word names within each B bank.")
    b
  })
  names(banks) <- layouts$design_id
  truth <- 100 * (post_prob[[2L]] - post_prob[[1L]])
  simulations <- lapply(seq_len(nrow(layouts)), function(i) {
    fixed_word_simulate(layouts[i, ], banks[[i]], post_prob, learner_sd, nsim, seed)
  })
  rows <- do.call(rbind, simulations)
  summaries <- lapply(simulations, function(r) {
    rbind(fixed_word_summary(r[r$condition == "planned", ], truth, width_pp),
          fixed_word_summary(r[r$condition == "null", ], 0, width_pp))
  })
  handoff <- data.frame(design_id = layouts$design_id, outcome = "correctness", timepoint = "Post",
    reference_method = methods[1], comparison_method = methods[2],
    comparison = paste(methods[2], "minus", methods[1]), role = "randomized direct comparison",
    estimand = "marginal", population = "target learners, equal weights on the fixed B words",
    scale = "pp", unit = "percentage points", item_sampling = "fixed_bank",
    words_b = layouts$words_b, assumed_value = truth, yi = NA_real_, sei = NA_real_)
  structure(list(designs = layouts, banks = banks, summary = do.call(rbind, summaries),
    replications = rows, handoff = handoff, settings = list(post_prob = post_prob,
      learner_sd = learner_sd, word_sd = word_sd, width_pp = width_pp, nsim = nsim,
      seed = seed)), class = c("glmmplanr_fixed_word", "list"))
}

fixed_word_intercept <- function(target, difficulty, sd) {
  # Integrate over the generating normal distribution, including fixed word heterogeneity.
  marginal <- function(a) {
    p <- function(u) rowMeans(stats::plogis(outer(u * sd + a, difficulty, "-")))
    if (sd == 0) return(p(0))
    stats::integrate(function(u) stats::dnorm(u) * p(u), -Inf, Inf,
                     rel.tol = 1e-10, abs.tol = 0)$value
  }
  limits <- stats::qlogis(target) + range(difficulty) + c(-1, 1) * (10 * sd + 1)
  stats::uniroot(function(a) marginal(a) - target, limits, extendInt = "upX", tol = 1e-12)$root
}

fixed_word_arm <- function(y) {
  n <- nrow(y)
  k <- ncol(y)
  fail <- function(reason) list(mean = NA_real_, variance = NA_real_, status = reason)
  if (k == 1L) return(fail("unidentifiable learner variance"))
  if (any(colSums(y) %in% c(0, n))) return(fail("constant item"))
  trials <- list(subj_id = rep(seq_len(n), k), item_id = rep(seq_len(k), each = n), y = as.vector(y))
  fit <- fit_rasch_fixed_mml(trials, n, k, rep(TRUE, k))
  if (!is.na(fit$error)) return(fail(fit$error))
  if (fit$person_var == 0) return(fail("variance boundary"))

  # Stable estimates need not imply stable curvature. Start with the final
  # MML rule and refine until the marginal mean and sampling SE agree.
  counts <- tabulate(rowSums(y) + 1L, nbins = k + 1L)
  previous <- NULL
  for (level in fit$quadrature_level:7L) {
    result <- fixed_word_information(fit, counts, rasch_quadrature(level))
    if (result$status == "ok" && !is.null(previous) && previous$status == "ok" &&
        abs(result$mean - previous$mean) <= 1e-8 &&
        abs(sqrt(previous$variance / result$variance) - 1) <= 1e-5) return(result)
    previous <- result
  }
  if (result$status != "ok") return(result)
  fail("fixed-word mean or SE did not stabilize")
}

fixed_word_information <- function(fit, counts, q) {
  # Complete fixed-bank responses have a common posterior at each raw score.
  # Louis observed information is for the k difficulties and log learner SD.
  k <- length(fit$b_est)
  fail <- function(reason) list(mean = NA_real_, variance = NA_real_, status = reason)
  theta <- sqrt(fit$person_var) * q$nodes
  eta <- outer(theta, -fit$b_est, "+")
  p <- stats::plogis(eta)
  v <- p * (1 - p)
  log_base <- log(q$weights) + rowSums(stats::plogis(eta, lower.tail = FALSE, log.p = TRUE))
  info <- matrix(0, k + 1L, k + 1L)
  for (s in which(counts > 0L)) {
    raw <- s - 1L
    log_w <- log_base + theta * raw
    w <- exp(log_w - max(log_w))
    w <- w / sum(w)
    slope <- theta * (raw - rowSums(p))
    score <- cbind(p, slope)
    centered <- sweep(score, 2L, drop(crossprod(w, score)), "-")
    cross <- -drop(crossprod(w * theta, v))
    expected <- diag(c(drop(crossprod(w, v)), sum(w * (theta^2 * rowSums(v) - slope))))
    expected[k + 1L, seq_len(k)] <- expected[seq_len(k), k + 1L] <- cross
    info <- info + counts[s] * (expected - crossprod(centered, centered * w))
  }
  root <- tryCatch(chol(info), error = function(e) NULL)
  if (is.null(root)) return(fail("information not positive definite"))
  gradient <- c(-drop(crossprod(q$weights, v)) / k, sum(q$weights * theta * rowMeans(v)))
  variance <- sum(forwardsolve(t(root), gradient)^2)
  if (!is.finite(variance) || variance <= 0) return(fail("invalid contrast variance"))
  list(mean = sum(q$weights * rowMeans(p)), variance = variance, status = "ok")
}

fixed_word_simulate <- function(layout, difficulty, post_prob, sd, nsim, seed) {
  offsets <- vapply(post_prob, fixed_word_intercept, numeric(1), difficulty = difficulty, sd = sd)
  n0 <- layout$n_reference
  n1 <- layout$n_comparison
  k <- layout$words_b
  draws <- with_rng_stream(seed, lapply(seq_len(nsim), function(i) {
    # Independent learners assigned to arms of the prespecified sizes.
    e0 <- outer(stats::rnorm(n0, sd = sd), difficulty, "-")
    e1 <- outer(stats::rnorm(n1, sd = sd), difficulty, "-")
    ref <- fixed_word_arm(stats::runif(n0 * k) < stats::plogis(e0 + offsets[1L]))
    u <- stats::runif(n1 * k)
    one <- function(offset, condition) {
      cmp <- fixed_word_arm(u < stats::plogis(e1 + offset))
      est <- 100 * (cmp$mean - ref$mean)
      se <- 100 * sqrt(cmp$variance + ref$variance)
      half <- stats::qnorm(.975) * se
      data.frame(design_id = layout$design_id, replication = i, condition = condition,
        estimate_pp = est, se_pp = se, lower_pp = est - half, upper_pp = est + half,
        reference_status = ref$status, comparison_status = cmp$status)
    }
    rbind(one(offsets[2L], "planned"), one(offsets[1L], "null"))
  }))
  do.call(rbind, draws)
}

fixed_word_summary <- function(r, truth, limit) {
  ok <- is.finite(r$lower_pp) & is.finite(r$upper_pp)
  lo <- r$lower_pp[ok]
  hi <- r$upper_pp[ok]
  detect <- lo > 0 | hi < 0
  narrow <- hi - lo <= limit
  covered <- sum(lo <= truth & truth <= hi)
  n <- nrow(r)
  valid <- sum(ok)
  out <- data.frame(design_id = r$design_id[1], condition = r$condition[1],
    truth_pp = truth, attempted = n, valid = valid, detected = sum(detect),
    covered = covered, within_width = sum(narrow), detected_within_width = sum(detect & narrow),
    mean_width_pp = if (valid) mean(hi - lo) else NA_real_,
    bias_pp = if (valid) mean(r$estimate_pp[ok]) - truth else NA_real_)
  hits <- c(availability = valid, detection = sum(detect), width_attainment = sum(narrow),
            joint_attainment = sum(detect & narrow), covering_yield = covered, coverage = covered)
  for (key in names(hits)) {
    denominator <- if (key == "coverage") valid else n
    ci <- wilson_mc_ci(hits[[key]], denominator)
    out[[key]] <- if (denominator) hits[[key]] / denominator else NA_real_
    out[[paste0(key, "_lo")]] <- ci[1L]
    out[[paste0(key, "_hi")]] <- ci[2L]
  }
  out
}

fixed_word_report <- function(x) {
  s <- x$summary
  d <- x$designs[match(s$design_id, x$designs$design_id), ]
  h <- x$handoff
  paste(c(sprintf("Randomized direct Post comparison of %s on the same fixed B words. Mean B probabilities %.3g and %.3g (reference and comparison).",
    h$comparison[1], x$settings$post_prob[1], x$settings$post_prob[2]),
    sprintf("Group-specific Rasch models estimate word difficulties and learner variance. Generating learner SD %g. Full 95%% interval width target %g pp.",
      x$settings$learner_sd, x$settings$width_pp),
    "Report the comparison-minus-reference Post difference and its sampling SE in percentage points, averaging equally over B words and over target learners. A words count toward burden only.",
    sprintf("Candidate %s (%d reference, %d comparison, A = %d, B = %d, %.0f total responses), %s truth %g pp. %s Coverage %s. %s %s. Mean full width %s. Width attainment %s. Joint attainment %s.",
      s$design_id, d$n_reference, d$n_comparison, d$words_a, d$words_b, d$total_responses, s$condition, s$truth_pp,
      report_interval_yield(s$valid, s$attempted, s$coverage),
      report_mc_rate(s$coverage, s$valid, s$coverage_lo, s$coverage_hi),
      ifelse(s$condition == "null", "Type I error", "Detection"),
      report_mc_rate(s$detection, s$attempted, s$detection_lo, s$detection_hi),
      ifelse(s$valid > 0, sprintf("%.2f pp", s$mean_width_pp), "unavailable"),
      report_mc_rate(s$width_attainment, s$attempted, s$width_attainment_lo, s$width_attainment_hi),
      report_mc_rate(s$joint_attainment, s$attempted, s$joint_attainment_lo, s$joint_attainment_hi)),
    sprintf("Brackets are pointwise 95%% Wilson Monte Carlo intervals. Seed %d.", x$settings$seed)), collapse = "\n")
}

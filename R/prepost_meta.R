#' Plan Independent Studies of Binary Pretest and Posttest Responses
#'
#' For each simulated meta-analysis, generate fresh learner and item samples in
#' each study, fit both primary GLMMs, and pool each estimand separately by REML
#' with a Knapp-Hartung t interval using **metafor**. The same learners answer
#' all items in their study at both times.
#' @param x A plan from `evaluate_design(type = "prepost")`. Its population, model and
#'   fixed standardization weights apply to every study. Its saved draws and
#'   original sample sizes are not used to generate new studies.
#' @param studies Data frame with one row per independent study, integer
#'   columns `n_per_arm` and `n_item` (each at least two), and optionally a
#'   unique `study_id`. Each learner receives all items in that study.
#' @param pre0_sd_pp Between-study SD in percentage points of the treatment
#'   posttest probability among observed pre-incorrect pairs. Each study draws
#'   either the central probability minus or plus this SD, with equal probability.
#'   Other transition probabilities are fixed. Both endpoints must be in (0,1)
#'   under both the planned effect and the zero-mean condition.
#' @param width_pp Maximum full width of the pooled 95 percent interval in
#'   percentage points. The planned decision evaluates whether the probability
#'   of jointly excluding zero and meeting this width reaches 80 percent
#'   for each nonzero mean separately. At a zero mean, detection measures
#'   Type I error and `decision_status` is `NA`.
#' @param min_studies Minimum number of usable estimates to pool, at least two.
#'   Defaults to the entire proposed set.
#' @param nsim Independent meta-analysis replications **per condition**.
#' @param seed Integer random seed.
#' @return A list with `summary`, pooled `replications`, `study_fits` with
#'   primary estimates, sampling SEs, true effects and diagnostics, `studies`,
#'   the primary plan's template for observed estimates and sampling SEs
#'   (`handoff`), and the generating `settings`.
#'   Estimates, SEs and full widths use percentage points, and pooled tau2
#'   uses squared percentage points. Coverage, bias, empirical SD and mean
#'   reported SE use successful syntheses. Detection and precision attainment
#'   use all attempts, and have pointwise Wilson Monte Carlo intervals.
#' @details Under the null the central treatment transition probabilities equal
#'   the controls, retaining the specified heterogeneity. Coverage refers to
#'   the population mean across studies. The between-study SD of the
#'   standardized effect is `(1 - reference_pre) * pre0_sd_pp` percentage
#'   points. For the pre-incorrect subset it is `pre0_sd_pp`.
#'   The two estimates from the same study overlap. Each synthesis contains
#'   only one estimate per study. Shared item banks, overlapping learners and
#'   joint inference for both targets require a different dependence model.
#' @examples
#' if (requireNamespace("metafor", quietly = TRUE)) {
#'   p <- evaluate_design(type = "prepost", 24, 20, .4,
#'                        c(.30, .42), c(.80, .82), nsim = 1)
#'   studies <- data.frame(n_per_arm = c(24, 32, 24), n_item = c(16, 20, 20))
#'   # With 40% pre-correct, the standardized effect has SD 0.6 * 6 = 3.6 points.
#'   # One draw per condition illustrates the output. Use more to estimate rates.
#'   pool <- evaluate_design(type = "prepost_meta", p, studies,
#'                           pre0_sd_pp = 6, nsim = 1)
#'   pool$summary[c("analysis", "condition", "true_mean", "n_valid", "mean_width")]
#' }
#' @keywords internal
#' @usage NULL
#' @section Arguments for pretest and posttest meta-analysis:
#' ```r
#' evaluate_design(type = "prepost_meta", x, studies, pre0_sd_pp = 0,
#'   width_pp = 8, min_studies = nrow(studies), nsim = 100L, seed = 1L)
#' ```
evaluate_prepost_meta_design <- function(x, studies, pre0_sd_pp = 0, width_pp = 8,
                                         min_studies = nrow(studies), nsim = 100L, seed = 1L) {
  if (uses_box_muller()) return(isolated_seeded_call("evaluate_prepost_meta_design", environment(), match.call()))
  if (!requireNamespace("metafor", quietly = TRUE)) cli::cli_abort("Install metafor to evaluate a meta-analysis design.")
  if (!inherits(x, "glmmplanr_prepost")) cli::cli_abort("Supply a plan from evaluate_design(type = 'prepost').")
  if (any(x$handoff$item_sampling %in% c("fixed_bank", "shared_bank")) ||
      any(x$handoff$participant_sampling %in% "overlapping"))
    cli::cli_abort("Each study requires independent samples of learners and items.")
  if (!is.data.frame(studies) || nrow(studies) < 2L ||
      !all(c("n_per_arm", "n_item") %in% names(studies)) ||
      !all(names(studies) %in% c("study_id", "n_per_arm", "n_item")) || anyDuplicated(names(studies)))
    cli::cli_abort("Supply at least two study rows with n_per_arm, n_item and optionally study_id.")
  k <- nrow(studies)
  ids <- if ("study_id" %in% names(studies)) studies$study_id else seq_len(k)
  if (!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids))
    cli::cli_abort("Supply unique nonempty study_id labels.")
  studies$study_id <- trimws(as.character(ids))
  if (any(!nzchar(studies$study_id)) || anyDuplicated(studies$study_id))
    cli::cli_abort("Supply unique nonempty study_id labels.")
  for (key in c("n_per_arm", "n_item")) {
    if (!is.numeric(studies[[key]]) || !is.null(dim(studies[[key]]))) cli::cli_abort("{key} must be an integer column.")
    studies[[key]] <- vapply(studies[[key]], validate_positive_int, integer(1), arg = key, min_val = 2L)
  }
  if (any(2 * studies$n_per_arm * studies$n_item > .Machine$integer.max))
    cli::cli_abort("The number of learner-item pairs exceeds the supported index range.")
  nsim <- validate_positive_int(nsim, "nsim")
  seed <- validate_integer_seed(seed)
  min_studies <- validate_positive_int(min_studies, "min_studies", 2L)
  if (min_studies > k) cli::cli_abort("min_studies exceeds the study count.")
  for (key in c("pre0_sd_pp", "width_pp")) {
    value <- get(key)
    if (!is.numeric(value) || !is.null(dim(value)) || length(value) != 1L || !is.finite(value))
      cli::cli_abort("{key} must be one finite number.")
  }
  if (pre0_sd_pp < 0 || width_pp <= 0) cli::cli_abort("pre0_sd_pp must be nonnegative and width_pp positive.")
  s <- x$settings
  centers <- list(planned = s, null = s)
  centers$null$post[, 2L] <- s$post[, 1L]
  shifts <- if (pre0_sd_pp > 0) c(-1, 1) * pre0_sd_pp/100 else 0
  populations <- lapply(centers, function(center) lapply(shifts, function(delta) {
    center$post[1L, 2L] <- center$post[1L, 2L] + delta
    if (center$post[1L, 2L] <= 0 || center$post[1L, 2L] >= 1)
      cli::cli_abort("Heterogeneity places a planned or null transition outside (0, 1).")
    list(offsets = prepost_offsets(center), truth = prepost_truth(center))
  }))
  specs <- prepost_specs(s)
  layouts <- unique(studies[c("n_per_arm", "n_item")])
  key <- function(d) paste(d$n_per_arm, d$n_item, sep = "/")
  layout_index <- match(key(studies), key(layouts))
  draws <- lapply(seq_len(nrow(layouts)), function(j)
    prepost_sampler(layouts$n_per_arm[j], layouts$n_item[j], s, specs))
  streams <- make_lecuyer_streams(seed, length(centers))
  by_condition <- lapply(seq_along(centers), function(index) with_rng_stream(streams[[index]], {
    condition <- names(centers)[index]
    pops <- populations[[index]]
    blocks <- lapply(seq_len(nsim), function(i) {
      types <- if (length(pops) == 1L) rep.int(1L, k) else sample.int(2L, k, replace = TRUE)
      fits <- do.call(rbind, lapply(seq_len(k), function(j) {
        pop <- pops[[types[j]]]
        fit <- draws[[layout_index[j]]](i, pop$offsets)
        fit$study_id <- studies$study_id[j]
        fit$truth_pp <- unname(pop$truth[fit$analysis])
        fit
      }))
      pooled <- do.call(rbind, lapply(names(specs), function(id) {
        a <- fits[fits$analysis == id, ]
        data.frame(condition, replication = i, analysis = id,
          pool_meta_estimates(a$estimate_pp, a$se_pp, min_studies, .05))
      }))
      fits$condition <- condition
      list(fits = fits, pooled = pooled)
    })
    list(fits = do.call(rbind, lapply(blocks, "[[", "fits")),
         pooled = do.call(rbind, lapply(blocks, "[[", "pooled")))
  }))
  rows <- do.call(rbind, lapply(by_condition, "[[", "pooled"))
  settings <- list(primary = s, pre0_sd_pp = pre0_sd_pp, width_pp = width_pp,
    nsim = nsim, seed = seed, min_studies = min_studies)
  structure(list(summary = prepost_meta_summary(rows, settings, k, specs),
    replications = rows, study_fits = do.call(rbind, lapply(by_condition, "[[", "fits")),
    studies = studies, handoff = x$handoff, settings = settings),
    class = c("glmmplanr_prepost_meta", "list"))
}

prepost_meta_summary <- function(rows, settings, k, specs = prepost_specs(settings$primary)) {
  truth <- prepost_truth(settings$primary)
  groups <- split(rows, list(rows$condition, rows$analysis), drop = TRUE)
  out <- lapply(groups, function(a) {
    id <- a$analysis[1]
    mu <- if (a$condition[1] == "planned") truth[[id]] else 0
    sp <- specs[[id]]
    sp$ci_width <- settings$width_pp
    sp$criterion <- "joint"
    res <- summarize_meta_draws(a, sp, mu, k)
    good <- a[a$failure == "", ]
    se <- (good$upper - good$lower) / (2 * stats::qt(.975, good$n_usable - 1L))
    data.frame(analysis = id, res, bias_pp = if (nrow(good)) mean(good$estimate - mu) else NA_real_,
      empirical_sd_pp = stats::sd(good$estimate), mean_se_pp = if (length(se)) mean(se) else NA_real_)
  })
  do.call(rbind, unname(out))
}

prepost_meta_report <- function(x) {
  a <- x$summary
  s <- x$settings
  h <- x$handoff
  p <- s$primary
  sizes <- table(sprintf("%d learners per arm, %d items", x$studies$n_per_arm, x$studies$n_item))
  protocol <- intersect(c("outcome", "timepoint", "comparison"), names(h))
  protocol <- protocol[!is.na(h[1, protocol])]
  low <- is.finite(a$coverage_hi) & a$coverage_hi < .95
  paste(c(sprintf("Separate posttest meta-analyses of %d independent studies (%d learners in total).",
    nrow(x$studies), 2 * sum(x$studies$n_per_arm)),
    paste(sprintf("%s (%d %s)", names(sizes), as.integer(sizes), ifelse(sizes == 1L, "study", "studies")), collapse = ". "),
    if (length(protocol)) paste(paste(protocol, unlist(h[1, protocol]), sep = " = "), collapse = ". "),
    "Each contrast is treatment minus control in posttest percentage points.",
    sprintf("Pre-correct probability %g. Planned posttest probabilities in control and treatment are (%g, %g) for pre0 and (%g, %g) for pre1.",
      p$pre_prob, p$post[1,1], p$post[1,2], p$post[2,1], p$post[2,2]),
    sprintf("Learner and item logit SDs are %g and %g, with pre/post correlation %g.",
      p$subj_sd, p$item_sd, p$pre_post_cor),
    sprintf("Adjusted effects use fixed pre-correct weight %g. Pre0 effects use observed pre-incorrect pairs. Between-study SD in the treatment pre0 transition is %g pp.",
      s$primary$reference_pre, s$pre0_sd_pp),
    sprintf("REML and Knapp-Hartung 95%% intervals. Required usable studies %d. The joint target is at least 80%% zero exclusion with full width at most %g pp.",
      s$min_studies, s$width_pp),
    sprintf("%s / %s: true mean %.2f pp. %s Usable primary-study estimates %.0f/%.0f. Coverage %s, detection %s, mean full width %.2f pp, width attainment %s, joint attainment %s.",
      a$condition, a$analysis, a$true_mean, report_interval_yield(a$n_valid, a$nsim, a$coverage),
      as.double(a$nsim)*a$n_studies - a$failed_study_fits, as.double(a$nsim)*a$n_studies,
      report_mc_rate(a$coverage, a$n_valid), report_mc_rate(a$detection, a$attainment_denominator),
      a$mean_width, report_mc_rate(a$width_attainment, a$attainment_denominator),
      report_mc_rate(a$joint_attainment, a$attainment_denominator, a$joint_attainment_lo, a$joint_attainment_hi)),
    if (any(low)) sprintf("The upper Monte Carlo bound for coverage is below 95%% for %s.",
      toString(paste(a$condition[low], a$analysis[low], sep = "/"))),
    sprintf("Coverage and mean width use successful pools. Attainment uses all attempts. Null detection measures false positives. Brackets are pointwise 95%% Wilson Monte Carlo intervals. Seed %d.", s$seed)),
    collapse = "\n")
}

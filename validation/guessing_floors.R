# Run with the tag or candidate installed in a separate R library.
# Send the CSV to stdout and the environment record to stderr.
library(glmmplanr)
ns <- asNamespace("glmmplanr")
message("glmmplanr ", packageVersion("glmmplanr"), " in ", find.package("glmmplanr"))
message("Source fingerprint ", rlang::hash(ns$.glmmplanr_source_md5))
message("RcppEigen ", packageVersion("RcppEigen"))
message("C++ compiler ", system2(file.path(R.home("bin"), "R"), c("CMD", "config", "CXX"),
                                 stdout = TRUE))
message(paste(capture.output(sessionInfo()), collapse = "\n"))

d <- design_crossed(list(condition = c("a", "b")))
schedule <- generate_design_schedule(d, 64L, 24L)
streams <- ns$derive_rep_substreams(ns$allocate_stage_point_streams(818L, 1L, 1L, 1L)[[1]], 6L)
inspect_floor <- function(chance) {
  p <- chance + c(a = .35, b = .70) * (1 - chance)
  g <- calibrate_dgp(d, p, chance = chance, subj_sd = .3, item_sd = .3)
  sp <- specify_target(g, "condition", scale = "logit", engine = "bayes_laplace")
  batch <- evaluate_design_point(sp, 64L, 24L, nsim = 6L, stream_seeds = 818L)
  cache <- ns$prepare_cpp_schedule_cache(sp, schedule)
  stopifnot(sp$analysis_re == "intercept_only", cache$chance_fit == chance)
  ws <- ns$get_cached_cpp_ws(cache, sp$analysis_re)
  do.call(rbind, lapply(seq_along(streams), function(i) {
    single <- evaluate_design_point(sp, 64L, 24L, nsim = 1L, stream_seeds = streams[i])
    y <- ns$with_rng_stream(streams[[i]], ns$simulate_fast_y_keep(cache)$y)
    # The public simulation summary omits the final native iteration diagnostics.
    # Replay the same responses using the full-accuracy settings in run_cpp_glmm_core.
    fit <- tryCatch(ns$cpp_fit_crossed_glmm_ws(ws, y, chance, corr_mode = 0L,
      regularized = TRUE, lkj_eta = sp$lkj_eta, prior_beta_sd = sp$prior_beta_sd,
      prior_tau_sd = sp$prior_tau_sd, max_em_iter = if (chance > 0) 400L else 160L,
      max_pirls_iter = if (chance > 0) 44L else 22L, tol = 1.5e-4),
      error = function(e) list(status = conditionMessage(e), iterations = NA_integer_,
        outer_diff = NA_real_, inner_step = NA_real_, covariance_score_norm = NA_real_,
        logLik = NA_real_, beta = NA_real_, se = NA_real_))
    data.frame(chance, draw = i, stream = paste(streams[[i]], collapse = " "),
      response_hash = rlang::hash(as.raw(y)), incorrect = sum(y == 0L),
      incorrect_trials = paste(which(y == 0L), collapse = " "),
      batch_valid = batch$n_valid, batch_reason = batch$top_error_reason,
      single_valid = single$n_valid, single_reason = single$top_error_reason,
      detected = single$power, width = single$logit_ci_width_mean,
      native_status = fit$status, iterations = fit$iterations,
      estimate = fit$beta[cache$eff_idx], std_error = fit$se[cache$eff_idx],
      outer_diff = fit$outer_diff, inner_step = fit$inner_step,
      covariance_score = fit$covariance_score_norm, log_likelihood = fit$logLik)
  }))
}

rows <- do.call(rbind, lapply(c(0, 1/3, .95, .96, .995), inspect_floor))
write.csv(rows, row.names = FALSE)
write.csv(unique(rows[c("chance", "batch_valid", "batch_reason")]), stderr(), row.names = FALSE)
invalid <- rows$single_valid != 1L | rows$native_status != "converged"
if (any(invalid)) write.csv(rows[invalid, ], stderr(), row.names = FALSE)
stopifnot(nrow(rows) == 30L, !anyDuplicated(rows[c("chance", "draw")]))

# Preserve the failing release as a reference. Every candidate must pass.
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--baseline")) {
  stopifnot(as.character(packageVersion("glmmplanr")) == "0.1.1")
} else {
  if (length(args)) {
    reference <- read.csv(args[[1L]], colClasses = c(incorrect_trials = "character"))
    inputs <- c("draw", "stream", "response_hash", "incorrect_trials")
    stopifnot(identical(rows[inputs], reference[inputs]),
              isTRUE(all.equal(rows$chance, reference$chance)))
    message("All 30 streams and response vectors match the reference.")
  }
  # The ARM workflow runs from the parent of two separate checkouts.
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  stopifnot(length(script) == 1L)
  root <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)))
  # A positive conditional Hessian alone cannot certify joint convergence.
  # Match the same frozen responses as the package regression, not just counts.
  cases <- read.csv(file.path(root, "tests", "testthat", "fixtures", "guessing-floor-rejections.csv"))
  key <- function(x) paste(x$chance, x$draw)
  index <- match(key(cases), key(rows))
  stopifnot(length(index) == 5L, !anyNA(index), !anyDuplicated(index),
            identical(rows$incorrect_trials[index], cases$incorrect_trials))
  ok <- !(seq_len(nrow(rows)) %in% index)
  expected <- ave(as.integer(ok), rows$chance, FUN = sum)
  stopifnot(all(rows$batch_valid == expected), all(rows$single_valid == as.integer(ok)),
            all(rows$native_status[ok] == "converged"),
            all(is.finite(rows$estimate[ok])),
            all(is.finite(rows$std_error[ok]) & rows$std_error[ok] > 0),
            all(is.finite(rows$width[ok]) & rows$width[ok] > 0),
            all(is.finite(rows$log_likelihood[ok])), all(rows$inner_step[ok] < 2e-7),
            all(rows$native_status[!ok] == "joint_score_not_converged"),
            all(is.finite(rows$covariance_score[!ok]) & rows$covariance_score[!ok] > 2e-6),
            all(grepl("covariance scores", rows$single_reason[!ok])),
            all(is.na(rows$log_likelihood[!ok])), all(is.na(rows$width[!ok])),
            all(rows$detected[!ok] == 0))
  message("Verified 25 converged fits and 5 rejected joint scores on the specified draws.")
}

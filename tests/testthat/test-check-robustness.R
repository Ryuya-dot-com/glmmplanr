test_that("named specifications reproduce separate fits on exactly the same observed rows", {
  design <- design_crossed(list(arm = c("A", "B")))
  dgp <- calibrate_dgp(design, c(.45, .65), subj_sd = .7, item_sd = .5)
  baseline <- specify_target(dgp, "arm", scale = "pp", alpha = .1)
  narrow <- specify_target(dgp, "arm", scale = "pp", control = target_control(prior_beta_sd = .8))
  slopes <- specify_target(dgp, "arm", scale = "pp", analysis_re = "uncorrelated")
  specs <- list(planned = baseline, narrower = narrow, slopes = slopes)
  set.seed(18)
  trials <- simulate_dgp_data(dgp, n_subj = 24, n_item = 12)
  trials$y[1L] <- NA_integer_
  observed <- subset(trials, !is.na(y))
  data <- data.frame(correct = as.logical(trials$y), person = factor(trials$subj_id, levels = 1:25),
                     word = paste0("word", trials$item_id), arm = trials$arm)
  result <- check_robustness(specs, data, response = "correct", participant = "person", item = "word")
  rows <- summary(result)
  expect_identical(result$specs, specs)
  expect_identical(result$observed_rows, which(!is.na(data$correct)))
  expect_identical(rows$specification, names(specs))
  expect_true(all(rows$n_participants == 24 & rows$n_items == 12 & rows$n_used == nrow(observed)))
  expect_true(all(rows$estimate_available & rows$interval_available))
  expect_equal(rows$prior_beta_sd, c(2.5, .8, 2.5))
  expect_identical(rows$analysis_re[3L], "uncorrelated")
  expect_true(all(is.na(rows$singular)))
  expect_equal(result$level, .9)
  rownames(observed) <- NULL
  for (i in seq_along(specs)) {
    spec <- specs[[i]]
    spec$prob_se_method <- "joint_delta"
    fit <- fit_single_dataset(observed, spec)
    expect_equal(rows$estimate[i], 100 * fit$prob_est, tolerance = 1e-7)
    expected <- 100 * (fit$prob_est + c(-1, 1) * qnorm(.95) * fit$prob_se)
    expect_equal(as.numeric(confint(result, i)), expected, tolerance = 1e-7)
  }
  expect_equal(rows$change, rows$estimate - rows$estimate[1L])
  expect_equal(unname(confint(result, "slopes")), unname(confint(result)[3L, , drop = FALSE]))
  expect_error(confint(result, "unknown"), "specification")
  expect_error(confint(result, level = 1), "level")
  expect_match(rows$interval_method[1], "Regularized Laplace.*joint delta")
  expect_output(print(result), "B minus A")
  path <- tempfile(fileext = ".rds")
  saveRDS(result, path)
  expect_identical(summary(readRDS(path)), rows)
  expect_s3_class(ggplot2::ggplot_build(plot(readRDS(path), threshold = 3)), "ggplot_built")
})

test_that("incompatible targets and failed reference fits remain visible", {
  dgp <- calibrate_dgp(design_crossed(list(arm = c("A", "B"))), c(.45, .65), subj_sd = .7, item_sd = .5)
  target <- function(...) specify_target(dgp, "arm", scale = "pp", ...)
  regularized <- target()
  set.seed(18)
  trials <- simulate_dgp_data(dgp, n_subj = 24, n_item = 12)
  trials$y[trials$arm == "A"] <- 0
  specs <- list(ml = target(engine = "cpp_laplace"), regularized = regularized,
                conditional = target(control = target_control(prob_estimand = "conditional")),
                logits = specify_target(dgp, "arm"),
                reversed = target(control = target_control(contrast_weights = c(1, -1))),
                population = target(reporting = list(items = "Previously taught words")))
  result <- check_robustness(specs, trials)
  rows <- summary(result)
  expect_identical(rows$status, c("separation", "converged", rep("incompatible", 4)))
  expect_true(all(is.na(rows$change)))
  expect_equal(rows$n_used, c(nrow(trials), nrow(trials), rep(0, 4)))
  expect_identical(rows$estimate_available, c(FALSE, TRUE, rep(FALSE, 4)))
  expect_identical(rows$interval_available, rows$estimate_available)
  expect_true(all(is.na(confint(result)[!rows$interval_available, ])))
  expect_true(all(is.na(rows$singular)))
  expect_match(rows$reason[1], "only one response category")
  expect_match(rows$reason[3], "estimand")
  expect_match(rows$reason[4], "scale")
  expect_match(rows$reason[5], "contrast")
  expect_match(rows$reason[6], "items")
  built <- ggplot2::ggplot_build(plot(result))
  expect_equal(nrow(built$data[[2L]]), 1L)
  expect_length(built$layout$panel_params[[1L]]$y$get_labels(), length(specs))
  expect_error(check_robustness(unname(specs), trials), "uniquely named")
  expect_error(check_robustness(specs[1], trials), "at least two")
  expect_error(check_robustness(specs[c(1, 1)], trials), "uniquely named")
  expect_error(check_robustness(specs, transform(trials, y = 2)), "0, 1")
  expect_error(plot(result, threshold = Inf), "finite")
})

test_that("an unavailable SE preserves the estimate and plots can show all failures", {
  design <- design_crossed(list(arm = c("A", "B")))
  dgp <- calibrate_dgp(design, c(.45, .65), subj_sd = .4, item_sd = .4)
  sp <- specify_target(dgp, "arm", scale = "prob")
  trials <- data.frame(subj_id = 1:2, item_id = 1:2, cell_id = 1:2, y = 0:1)
  calls <- 0L
  local_mocked_bindings(fit_single_dataset = function(df, spec) {
    calls <<- calls + 1L
    stopifnot(identical(spec$prob_se_method, "joint_delta"), nrow(df) == 2L)
    list(converged = TRUE, status = "converged", prob_est = .1, prob_se = NA_real_,
         error_reason = "", beta_full = 1, singular = NA)
  })
  result <- check_robustness(list(primary = sp, repeat_fit = sp), trials)
  rows <- summary(result)
  expect_equal(calls, 2L)
  expect_equal(rows$estimate, c(.1, .1))
  expect_true(all(rows$estimate_available & !rows$interval_available))
  expect_true(all(is.na(rows$lower) & is.na(rows$upper)))
  expect_match(rows$reason[1L], "standard error")
  local_mocked_bindings(fit_single_dataset = function(...) stop("fit failed"))
  failed <- check_robustness(list(primary = sp, repeat_fit = sp), trials)
  expect_identical(failed$results$status, rep("engine_error", 2))
  expect_error(ggplot2::ggplot_build(plot(failed)), NA)
})

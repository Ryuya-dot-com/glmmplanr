test_that("observed case deletion refits each unit from the same full data on the target scale", {
  d <- design_crossed(list(condition = c("A", "B")))
  g <- calibrate_dgp(d, c(.45, .65), subj_sd = .7, item_sd = .5)
  s <- specify_target(g, "condition", scale = "pp", analysis_re = "intercept_only")
  set.seed(18)
  tr <- simulate_dgp_data(g, n_subj = 12, n_item = 6)
  tr$y[1] <- NA
  dat <- data.frame(correct = as.logical(tr$y), person = factor(tr$subj_id, levels = 1:13),
                    word = paste0("w", tr$item_id), condition = as.character(tr$condition))
  saved <- dat
  r <- check_influence(s, dat, response = "correct", participant = "person", item = "word")
  expect_identical(dat, saved)
  expect_identical(s$prob_se_method, "bootstrap")
  expect_equal(r$full$n_used, sum(!is.na(dat$correct)))
  expect_equal(nrow(r$deletions), 19)
  expect_identical(r$scale, "pp")
  expect_s3_class(r, "glmmplanr_influence")
  expect_identical(check_influence(r), r)
  expect_identical(check_influence(unclass(r)), r)
  output <- capture.output(printed <- withVisible(print(r)))
  expect_false(printed$visible)
  expect_identical(printed$value, r)
  expect_true(any(grepl("Full-data estimate", output, fixed = TRUE)))
  expect_false(any(grepl("deletions|covariance", output)))
  expect_identical(summary(r), summary(check_influence(unclass(r))))
  expect_error(check_influence(unclass(r), unit = "item"), "only argument")
  expect_error(check_influence(s), "observed trial")
  by_unit <- summary(r)$by_unit
  expect_identical(by_unit$unit, c("participant", "item"))
  expect_equal(by_unit$n_attempted, c(12L, 6L))
  expect_equal(by_unit$n_estimated, by_unit$n_attempted)
  expect_equal(by_unit$n_unobserved, c(1L, 0L))
  expect_true(all(r$deletions$n_used == r$full$n_used - r$deletions$n_observed))
  unseen <- r$deletions[r$deletions$id == "13", ]
  expect_identical(unseen$status, "unobserved")
  expect_true(is.na(unseen$estimate) && is.na(unseen$change))
  tr <- tr[!is.na(tr$y), ]
  s$prob_se_method <- "joint_delta"
  fit <- fit_single_dataset(tr, s)
  expect_equal(unname(coef(r)), unname(fit$beta_full))
  expect_equal(unname(vcov(r)), unname(fit$vcov_full))
  interval <- confint(r, type = "target", level = .90)
  expect_equal(as.numeric(interval), 100 * (fit$prob_est + stats::qnorm(c(.05, .95)) * fit$prob_se))
  expect_identical(rownames(interval), "target (marginal pp)")
  expect_match(attr(interval, "method"), "Regularized Laplace.*joint delta")
  expect_error(confint(r, type = "target", parm = 1), "only for coefficient")
  expect_error(confint(r, level = 1), "strictly between")
  expect_error(confint(r, method = "profile"), "must be empty")
  no_se <- r
  no_se$full$std_error <- NA_real_
  expect_error(confint(no_se, type = "target"), "no usable standard error")
  no_se$full$std_error <- NULL
  expect_error(confint(no_se, type = "target"), "original trials")
  expect_identical(confint(no_se), confint(r))
  manual <- function(df) {
    f <- fit_single_dataset(df, s)
    expect_true(f$converged)
    f$prob_est * 100
  }
  ref <- manual(tr)
  expect_equal(r$full$estimate, ref)
  for (i in seq_len(nrow(r$deletions))) {
    row <- r$deletions[i, ]
    if (row$n_observed == 0) next
    retained <- if (row$unit == "participant") tr$subj_id != as.integer(row$id) else
      paste0("w", tr$item_id) != row$id
    expected <- manual(tr[retained, ])
    expect_equal(row$estimate, expected)
    expect_equal(row$change, expected - ref)
  }
  s$scale <- "prob"
  p <- check_influence(s, tr, unit = "item")
  expect_equal(100 * as.numeric(confint(p, type = "target", level = .90)), as.numeric(interval))
  legacy <- leave_one_out_influence(s, tr, "item")
  expect_null(attr(legacy, "class"))
  expect_identical(legacy, unclass(p))
  expect_warning(old_summary <- summarize_influence(legacy), class = "deprecatedWarning")
  expect_identical(old_summary, summary(p))
  expect_warning(new_summary <- summarize_influence(p), class = "deprecatedWarning")
  expect_identical(new_summary, summary(p))
  expect_equal(which(p$deletions$unit != "item"), integer())
  expect_equal(p$deletions$change * 100, r$deletions$change[r$deletions$unit == "item"])
})

test_that("deletion summaries preserve denominators, signed changes and tied IDs", {
  x <- list(scale = "pp", contrast_weights = c(-1, 1),
            full = data.frame(estimate = -2, status = "converged"),
            deletions = data.frame(unit = c(rep("participant", 5), rep("item", 2)),
                                  id = letters[1:7], estimate = c(1, -5, 0, NA, NA, -2, NA),
                                  status = c(rep("converged", 3), "separation", "unobserved",
                                             "converged", "insufficient_data")))
  x$deletions$change <- x$deletions$estimate - x$full$estimate
  saved <- check_influence(x)
  out <- summary(saved)
  expect_error(coef(saved), "original trials")
  expect_error(vcov(saved), "original trials")
  expect_error(confint(saved), "original trials")
  expect_error(confint(saved, type = "target"), "original trials")
  fig <- plot(saved, n = 1)
  expect_identical(fig$data$id, c("a", "b", "f"))
  expect_equal(fig$data$change, c(3, -3, 0))
  expect_s3_class(ggplot2::ggplot_build(fig), "ggplot_built")
  expect_equal(nrow(plot(saved, n = Inf)$data), 4L)
  expect_error(plot(saved, n = 0), "positive integer")
  b <- out$by_unit
  expect_equal(b$n_attempted, c(4, 2))
  expect_equal(b$n_failed, c(1, 1))
  expect_equal(b$n_unobserved, c(1, 0))
  expect_equal(b$n_reversed, c(1, 0))
  expect_equal(b$n_zero, c(1, 0))
  expect_equal(b$min_estimate, c(-5, -2))
  expect_equal(b$max_estimate, c(1, -2))
  expect_equal(b$max_abs_change, c(3, 0))
  expect_equal(out$largest_changes$id, c("a", "b"))
  expect_equal(out$largest_changes$change, c(3, -3))

  x$full <- data.frame(estimate = NA_real_, status = "engine_error")
  x$deletions$change[] <- NA_real_
  out <- summary(check_influence(x))
  expect_true(all(is.na(out$by_unit$n_reversed)))
  expect_true(all(is.na(out$by_unit$max_abs_change)))
  expect_equal(out$by_unit$n_estimated, c(3, 1))
  expect_equal(out$by_unit$max_estimate, b$max_estimate)
  expect_equal(nrow(out$largest_changes), 0)
})

test_that("direction requires a signed target and a usable nonzero reference", {
  x <- list(scale = "prob", contrast_weights = 1, full = data.frame(estimate = .5, status = "converged"),
            deletions = data.frame(unit = "item", id = c("a", "b"), status = "converged",
                                   estimate = c(.3, .7), change = c(-.2, .2)))
  expect_true(is.na(summary(check_influence(x))$by_unit$n_reversed))
  x$scale <- "logit"
  x$full$estimate <- 0
  x$deletions$estimate <- x$deletions$change <- c(0, .1)
  b <- summary(check_influence(x))$by_unit
  expect_true(is.na(b$n_reversed))
  expect_equal(b$n_zero, 1)

  x$full$estimate <- 1
  x$deletions$status <- c("unobserved", "engine_error")
  x$deletions$estimate <- x$deletions$change <- rep(NA_real_, 2L)
  out <- summary(check_influence(x))
  expect_equal(out$by_unit$n_failed, 1)
  expect_equal(out$by_unit$n_estimated, 0)
  expect_true(all(is.na(out$by_unit[c("min_estimate", "max_estimate", "n_reversed", "n_zero")])))
  expect_equal(nrow(out$largest_changes), 0)
  expect_error(check_influence(data.frame()), "saved result")
})

test_that("unestimable deletions and a failed full fit remain visible", {
  d <- design_crossed(list(arm = c("A", "B")), allocation = "between_item")
  g <- calibrate_dgp(d, c(.4, .6), subj_sd = .4, item_sd = .4)
  s <- specify_target(g, "arm", engine = "cpp_laplace", analysis_re = "intercept_only")
  tr <- expand.grid(subj_id = 1:8, item_id = c("a", "b", "c"))
  tr$arm <- ifelse(tr$item_id == "a", "A", "B")
  tr$y <- as.integer(tr$subj_id %% 2 == 0)
  tr$y[tr$item_id == "c"] <- 0L
  r <- leave_one_out_influence(s, tr, "item")
  expect_identical(r$deletions$status[1:2], c("insufficient_data", "separation"))
  expect_match(r$deletions$reason[1], "omit required design cells")
  expect_match(r$deletions$reason[2], "only one response category")
  expect_true(all(is.na(r$deletions$singular[1:2])))
  expect_true(all(is.na(r$deletions$change[1:2])))
  tr$y[tr$arm == "B"] <- 0L
  r <- check_influence(s, tr, "item")
  expect_identical(r$full$status, "separation")
  expect_true(all(is.na(r$deletions$change)))
  expect_error(coef(r), "separation")
  expect_error(vcov(r), "separation")
  expect_error(confint(r), "separation")
  expect_error(confint(r, type = "target"), "separation")
  expect_output(print(r), "separation")
  expect_error(plot(r), "no estimable changes")
  tr$arm[1] <- "B"
  expect_error(leave_one_out_influence(s, tr), "constant within each item")
})

test_that("the conditional logit change agrees with a direct glmer refit", {
  d <- design_crossed(list(condition = c("A", "B")))
  g <- calibrate_dgp(d, c(.35, .65), subj_sd = .8, item_sd = .7)
  s <- specify_target(g, "condition", engine = "lme4", analysis_re = "intercept_only")
  set.seed(82)
  tr <- simulate_dgp_data(g, n_subj = 32, n_item = 8)
  tr$focal <- as.integer(tr$condition == "B") - 0.5
  manual <- function(dat) {
    lme4::glmer(y ~ focal + (1 | subj_id) + (1 | item_id),
                data = dat, family = stats::binomial(),
                control = lme4::glmerControl(optimizer = "bobyqa"))
  }
  full <- manual(tr)
  ref <- lme4::fixef(full)[["focal"]]
  omitted <- lme4::fixef(manual(tr[tr$item_id != 2, ]))[["focal"]]
  r <- check_influence(s, tr, "item")
  expect_identical(names(coef(r)), colnames(d$X_cells))
  expect_identical(dimnames(vcov(r)), rep(list(names(coef(r))), 2))
  expect_equal(unname(coef(r)), unname(lme4::fixef(full)), tolerance = 1e-4)
  expect_equal(unname(vcov(r)), unname(as.matrix(stats::vcov(full))), tolerance = 1e-4)
  direct <- stats::confint(full, parm = "beta_", method = "Wald")
  expect_equal(unname(confint(r)), unname(direct), tolerance = 1e-4)
  expect_identical(confint(r, 2L, level = .9), stats::confint.default(r, names(coef(r))[2], level = .9))
  expect_equal(as.numeric(confint(r, type = "target")), unname(direct["focal", ]), tolerance = 1e-4)
  saved <- r
  saved$full$std_error <- NULL
  expect_equal(confint(saved, type = "target"), confint(r, type = "target"))
  path <- tempfile()
  saveRDS(r, path)
  restored <- readRDS(path)
  expect_identical(coef(restored), coef(r))
  expect_identical(vcov(restored), vcov(r))
  expect_identical(confint(restored, type = "target"), confint(r, type = "target"))
  expect_equal(r$full$estimate, ref, tolerance = 1e-4)
  expect_equal(r$deletions$change[r$deletions$id == "2"], omitted - ref, tolerance = 1e-4)

  # A conditional probability difference has an independent delta-method
  # calculation using just the fixed effects of the direct glmer fit.
  s$scale <- "prob"
  s$prob_estimand <- "conditional"
  conditional <- check_influence(s, tr, "item")
  probs <- stats::plogis(drop(d$X_cells %*% lme4::fixef(full)))
  grad <- drop(crossprod(d$X_cells, s$contrast_weights * probs * (1 - probs)))
  se <- sqrt(drop(t(grad) %*% as.matrix(stats::vcov(full)) %*% grad))
  ci <- confint(conditional, type = "target")
  expect_equal(as.numeric(ci), sum(s$contrast_weights * probs) + stats::qnorm(c(.025, .975)) * se,
               tolerance = 1e-4)
  expect_match(attr(ci, "method"), "conditional delta method")
})

test_that("intervals from saved HMC moments identify the posterior approximation", {
  fit <- structure(list(engine = "stan_hmc", scale = "pp", prob_estimand = "marginal",
    full = data.frame(estimate = 8, std_error = 3, status = "converged"),
    full_model = list(coefficients = c(b = .4), covariance = matrix(.04, 1, 1,
      dimnames = list("b", "b")))), class = c("glmmplanr_influence", "list"))
  ci <- confint(fit, type = "target")
  expect_match(attr(ci, "method"), "Posterior normal approximation")
  expect_equal(as.numeric(ci), 8 + 3 * stats::qnorm(c(.025, .975)))
  expect_match(attr(confint(fit), "method"), "Posterior normal approximation")
})

test_that("observed design levels and passage assignments are checked before fitting", {
  d <- design_testlet(list(group = c("new", "old"), form = c("z", "x")), testlet_size = 2)
  g <- calibrate_dgp(d, c(.4, .5, .6, .65), subj_sd = .3, item_sd = .3)
  s <- specify_target(g, "group", analysis_re = "intercept_only")
  set.seed(31)
  tr <- simulate_dgp_data(g, n_subj = 8, n_item = 8)
  expect_identical(observed_cell_ids(tr[names(d$factors)], d), tr$cell_id)
  r <- leave_one_out_influence(s, tr, "item")
  expect_equal(r$full$status, "converged")
  expect_true(any(is.finite(r$deletions$change)))
  bad <- tr
  bad$cell_id[1] <- bad$cell_id[1] %% 4 + 1L
  expect_error(leave_one_out_influence(s, bad), "disagrees")
  expect_error(leave_one_out_influence(s, tr, testlet = "absent"), "data column")
  bad <- tr
  bad$testlet_id[1] <- 99L
  expect_error(leave_one_out_influence(s, bad), "exactly one passage")
  bad <- tr
  bad$y[1] <- 2
  expect_error(leave_one_out_influence(s, bad), "0, 1")
  bad$y[] <- NA_real_
  expect_error(leave_one_out_influence(s, bad), "observed binary response")
})

test_that("observed diagnostics retain the specified estimator on numerical failure", {
  d <- design_crossed(list(condition = c("A", "B")))
  g <- calibrate_dgp(d, c(.5, .65), subj_sd = .4, item_sd = .4)
  sp <- specify_target(g, "condition", scale = "pp")
  # Exercise the recovery policy without requiring a local Stan installation.
  retry <- sp
  retry$laplace_failure <- "stan_hmc"
  set.seed(18)
  trials <- simulate(g, n_subj = 12, n_item = 6)[[1]]
  calls <- 0L
  local_mocked_bindings(
    fit_via_cpp = function(...) make_failed_fit("non_pd_hessian", "numerical failure"),
    fit_via_stan_hmc = function(...) {
      calls <<- calls + 1L
      make_failed_fit("mcmc_not_converged", "unexpected retry")
    })
  influence <- check_influence(retry, trials, unit = "item")
  models <- check_robustness(list(a = sp, b = retry), trials)
  expect_identical(influence$full$status, "non_pd_hessian")
  expect_true(all(influence$deletions$status == "non_pd_hessian"))
  expect_true(all(models$results$status == "non_pd_hessian"))
  expect_identical(calls, 0L)
  expect_identical(retry$laplace_failure, "stan_hmc")
})

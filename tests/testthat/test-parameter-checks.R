test_that("a shared slope ratio scales each intercept and leaves explicit SDs alone", {
  d <- design_testlet(list(condition = c("a", "b")), testlet_size = 4L)
  g <- calibrate_dgp(d, c(.5, .7), subj_sd = .8, item_sd = 1.2,
                     slope_sd_ratio = .3, control = calibrate_control(testlet_sd = .4))
  expect_equal(unname(g$tau_subj), c(.8, .24))
  expect_equal(unname(g$tau_item), c(1.2, .36))
  expect_equal(unname(g$tau_testlet), c(.4, .12))
  explicit <- calibrate_dgp(d, c(.5, .7), subj_sd = c(.8, .24), item_sd = c(1.2, .36),
                            slope_sd_ratio = .5, control = calibrate_control(testlet_sd = c(.4, .12)))
  expect_equal(g$beta, explicit$beta)
  expect_equal(g$Sigma_subj, explicit$Sigma_subj)
  expect_equal(g$Sigma_item, explicit$Sigma_item)
  expect_equal(g$Sigma_testlet, explicit$Sigma_testlet)
})

test_that("a width supplied for any criterion is a finite positive scalar", {
  g <- calibrate_dgp(design_crossed(list(method = c("a", "b"))),
                     c(.6, .7), chance = 1/3, subj_sd = .8, item_sd = .6)
  for (criterion in c("power", "rope", "both", "joint", "ci_width")) {
    for (width in list(c(1, 80), Inf, NA_real_, 0, -1, "10", matrix(10))) {
      expect_error(specify_target(g, "method", scale = "pp", criterion = criterion,
                                  ci_width = width), "finite positive scalar")
    }
  }
})

test_that("absolute accuracy needs an explicit and attainable exclusion region", {
  g <- calibrate_dgp(design_crossed(list(method = c("a", "b"))),
                     c(.6, .7), chance = 1/3, subj_sd = .8, item_sd = .6)
  absolute <- function(region = NULL, scale = "pp") {
    specify_target(g, "method", scale = scale, criterion = "rope",
                   control = target_control(contrast_weights = c(a = 0, b = 1), rope = region))
  }
  expect_error(absolute(), "explicit region")
  expect_error(absolute(c(-3, 3)), "attainable")
  expect_error(absolute(c(.15, .25), "prob"), "attainable")
  expect_equal(absolute(c(55, 65))$true_effect_target, 70)
  expect_equal(absolute(c(.55, .65), "prob")$true_effect_target, .7)
})

test_that("a delayed contrast and the conditional main coefficient remain distinct", {
  d <- design_crossed(list(method = c("A", "B"), time = c("early", "late")))
  g <- calibrate_dgp(d, c(A_early = .5, A_late = .7, B_early = .7, B_late = .5),
                     subj_sd = .6, item_sd = .4)
  ctl <- target_control(contrast_weights = c(A_early = 0, A_late = -1, B_early = 0, B_late = 1))
  expect_warning(main <- specify_target(g, "method", control = ctl), "conditional coefficient")
  late <- specify_target(g, "method", scale = "pp", control = ctl, prob_se_method = "joint_delta")
  expect_equal(main$true_effect_target, 0, tolerance = 1e-10)
  expect_equal(late$true_effect_target, -20)
  expect_warning(plan <- optimize_sample_size(late, 47, 24, method = "grid", nsim_final = 6L,
                                             seed = 417L, workers = 1L, verbose = FALSE),
                 "List balance adjusted")
  expect_equal(plan$verified$n_subj, 48)
  report <- report_plan(plan, print_output = FALSE)
  expect_match(report, "A_late = -1", fixed = TRUE)
  expect_match(report, "B_late = 1", fixed = TRUE)
  expect_match(report, late$effect_col, fixed = TRUE)
})

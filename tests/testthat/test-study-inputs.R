test_that("direct calls and mode dispatch preserve the same assumptions", {
  d <- design_crossed(list(situ = c("other", "self")), "between_item")
  dat <- transform(lme4::VerbAgg, y = r2 == "Y")
  direct <- dgp_from_pilot(dat, d, participant = "id", item = "item")
  routed <- dgp_from(from = "pilot", dat, d, participant = "id", item = "item")
  expect_identical(direct, routed)
  ref <- reference_data(kind = "study", id = "monaghan_2026")
  expect_identical(dgp_from_parameters(ref), dgp_from(from = "parameters", ref))
  expect_error(dgp_from_pilot(subset(dat, situ == "self"), d, participant = "id",
                              item = "item"), "other")
})

test_that("misplaced uncertainty settings point to the intended call before evaluation", {
  expect_error(plan_control(stage = "target", prob_se_method = stop("evaluated")),
               "specify_target")
  expect_error(specify_target(prob_boot = stop("evaluated")), "plan_control")
})

test_that("reports describe the regularized approximation and its uncertainty", {
  d <- design_crossed(list(condition = c("A", "B")))
  g <- calibrate_dgp(d, c(A = .6, B = .7), subj_prob_range = c(.40, .80),
                     item_prob_range = c(.45, .75), chance = 1/3)
  sp <- specify_target(g, "condition", "pp", prob_se_method = "joint_delta")
  expect_match(analysis_description(sp), "regularized Laplace")
  expect_match(analysis_description(sp), "full fixed-effect and covariance information")
  canonical <- specify_target(g, "condition", "pp", prob_se_method = "joint_delta",
    control = plan_control(stage = "target", analysis_link = "logit"))
  expect_match(analysis_description(canonical), "diagonal approximation")
  expect_false(grepl("regularized Laplace", analysis_description(
    specify_target(g, "condition", engine = "cpp_laplace"))))
  expect_equal(summary(sp, nsim = 500)$bootstrap_refits, 0)
})

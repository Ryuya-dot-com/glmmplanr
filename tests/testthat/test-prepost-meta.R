test_that("independent pre/post studies pool each target and preserve its sampling data", {
  skip_if_not_installed("metafor")
  plan <- evaluate_prepost_design(8, 6, .4, c(.30,.42), c(.80,.82),
    pre_post_cor = .6, nsim = 1, reporting = list(timepoint = "day 7"))
  studies <- data.frame(study_id = c("a","b","c"), n_per_arm = c(12,18,12), n_item = c(12,15,12))
  set.seed(781)
  saved_rng <- .Random.seed
  x <- evaluate_prepost_meta_design(plan, studies, pre0_sd_pp = 6, nsim = 2, seed = 739L)
  expect_identical(saved_rng, .Random.seed)
  fits <- x$study_fits
  expect_equal(nrow(fits), 2*2*3*2)
  expect_setequal(unique(fits$study_id), studies$study_id)
  expect_equal(x$handoff$timepoint, rep("day 7", 2))
  z <- subset(fits, analysis == "adjusted")
  ix <- match(z$study_id, studies$study_id)
  expect_equal(z$n_pairs, 2*studies$n_per_arm[ix]*studies$n_item[ix])
  # Each target in a study saw the same draw of the treatment transition.
  expect_equal(z$truth_pp, .6 * fits$truth_pp[fits$analysis == "pre0"] + ifelse(z$condition == "planned", .8, 0))
  expected <- ifelse(z$condition == "planned", 8, 0)
  expect_equal(abs(z$truth_pp - expected), rep(3.6, nrow(z)))
  expect_true(all(fits$status == "valid"))
  for (i in seq_len(nrow(x$replications))) {
    a <- x$replications[i, ]
    f <- fits[fits$condition == a$condition & fits$analysis == a$analysis & fits$replication == a$replication, ]
    fit <- metafor::rma.uni(yi = f$estimate_pp, vi = f$se_pp^2, method = "REML", test = "knha")
    expect_equal(c(a$estimate, a$lower, a$upper, a$tau2),
                 c(as.numeric(fit$b), fit$ci.lb, fit$ci.ub, fit$tau2))
  }
  for (i in seq_len(nrow(x$summary))) {
    a <- x$summary[i, ]
    r <- x$replications[x$replications$condition == a$condition & x$replications$analysis == a$analysis, ]
    detect <- r$lower > 0 | r$upper < 0
    width <- r$upper - r$lower
    expect_equal(a$joint_attainment, mean(detect & width <= 8))
    expect_equal(a$coverage, mean(r$lower <= a$true_mean & r$upper >= a$true_mean))
    expect_equal(a$mean_se_pp, mean(width/(2*qt(.975, r$n_usable-1L))))
  }
  expect_match(report_plan(unserialize(serialize(x, NULL)), FALSE), "Knapp-Hartung")
  expect_error(evaluate_prepost_meta_design(plan, studies, pre0_sd_pp = 35), "transition")
  expect_error(evaluate_prepost_meta_design(plan, studies, min_studies = 4), "exceeds")
  expect_error(evaluate_prepost_meta_design(plan, transform(studies, study_id = "a")), "unique")
  expect_error(evaluate_prepost_meta_design(plan, transform(studies, n_item = 2.3)), "integer")
  plan$handoff$item_sampling <- "shared_bank"
  expect_error(evaluate_prepost_meta_design(plan, studies), "independent")
})

test_that("missing pretest strata count as misses and coverage keeps its denominator", {
  skip_if_not_installed("metafor")
  p <- evaluate_prepost_design(2, 2, 1-1e-8, c(.1,.2), c(.8,.9),
    reference_pre = 1, subj_sd = 0, item_sd = 0, nsim = 1)
  x <- evaluate_prepost_meta_design(p, data.frame(n_per_arm = c(2,2), n_item = 2), nsim = 2)
  txt <- report_plan(x, FALSE)
  expect_match(txt, "Usable primary-study estimates 0/4", fixed = TRUE)
  expect_match(txt, "joint attainment 0.0% (0/2)", fixed = TRUE)
  expect_true(all(x$replications$failure == "too few usable studies"))
  expect_true(all(x$summary$n_valid == 0 & x$summary$failed_study_fits == 4))
  expect_true(all(x$summary$joint_attainment == 0 & x$summary$detection == 0))
  expect_true(all(is.na(x$summary$coverage) & is.na(x$summary$mean_se_pp)))
})

test_that("a prespecified usable-study threshold pools remaining independent fits", {
  skip_if_not_installed("metafor")
  p <- evaluate_prepost_design(24, 20, .85, c(.30,.42), c(.80,.82), nsim = 1)
  sizes <- data.frame(n_per_arm = c(2,16,20), n_item = c(2,12,16))
  x <- evaluate_prepost_meta_design(p, sizes, min_studies = 2L, nsim = 1, seed = 541L)
  expect_true(all(x$replications$n_usable == 2L & x$replications$failure == ""))
  expect_true(all(x$summary$failed_study_fits == 1L & x$summary$n_valid == 1L))
})

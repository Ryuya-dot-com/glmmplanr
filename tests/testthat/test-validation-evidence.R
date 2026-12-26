test_that("validation reports and counts stay with their own design after saving", {
  ref <- study_reference("monaghan_2026")
  g <- scenario_dgps(dgp_from_parameters(ref), effect_multiplier=c(half=.5))$half
  sp <- specify_target(g, ref$effect, "logit")
  limits <- c(min_valid_rate=.9, min_coverage=.925, max_null_detection=.075)
  # Hand-built intervals. The first 20 miss truth, the first hits exclude zero.
  hits <- 465L
  false_positives <- 20L
  misses <- 20L
  evaluate <- function(spec, n_subj, n_item, nsim, ...) {
    null <- spec$true_beta == 0
    k <- if (null) false_positives else hits
    est <- rep(spec$true_beta, nsim)
    est[seq_len(if (null) k else misses)] <- 1
    ev <- summarize_mc_metrics(est, ifelse(seq_len(nsim) <= k, .01, 2),
      singular = rep(FALSE, nsim), converged = rep(TRUE, nsim), spec = spec,
      n_subj = n_subj, n_item = n_item, nsim = nsim, engine_use = spec$engine)
    ev[c(pattern_columns, fit_count_columns)] <- 0L
    ev
  }
  local_mocked_bindings(evaluate_design_point = evaluate, .package="glmmplanr")
  validate <- function(lim = limits) validate_design_point(sp, 240, 64, 512, 8123L, limits = lim)
  v <- validate()
  expect_identical(summary(v)$decision, "meets_limits")
  expect_identical(summary(validate(NULL))$decision, "hold")
  false_positives <- 34L
  expect_identical(summary(validate())$decision, "hold")
  expect_match(summary(validate())$reason, "null detection indeterminate")
  false_positives <- 60L
  expect_identical(summary(validate())$decision, "revise")
  false_positives <- 20L
  misses <- 65L
  expect_match(summary(validate())$reason, "planned coverage fail")
  misses <- 20L
  hits <- 425L
  borderline <- validate()
  expect_equal(summary(borderline)$detection_lo,
    unname(prop.test(425, 512, correct=FALSE)$conf.int[1]))
  expect_identical(summary(borderline)$decision, "hold")
  expect_match(summary(borderline)$target_evidence, "425/512")
  expect_match(summary(borderline)$next_step, "independent check")
  hits <- 203L
  low <- validate()
  expect_identical(summary(low)$decision, "revise")
  expect_match(summary(low)$next_step, "Revisit feasible allocations")
  for (obj in list(v, borderline, low)) {
    p <- tempfile()
    saveRDS(obj, p)
    saved <- readRDS(p)
    expect_identical(summary(saved), summary(obj))
    txt <- report_plan(saved, FALSE)
    expect_identical(txt, report_plan(obj, FALSE))
    for (label in c("240 participants and 64 items", "15360 trials", "Seed 8123",
                    "Table S2", "multiplied by 0.5", "20/512", "492/512"))
      expect_match(txt, label, fixed=TRUE)
  }
  altered <- v
  attr(altered,"validation_settings")$n_subj <- 120L
  expect_error(summary(altered), "unchanged")
  expect_error(plot(altered), "unchanged")
  expect_error(plot(altered, type = "patterns"), "unchanged")
  attr(altered, "validation_key") <- NULL
  expect_error(plot(altered), "unchanged")
  altered <- v
  attr(altered,"validation_settings")$spec$engine <- "lme4"
  expect_error(report_plan(altered), "unchanged")
  expect_error(report_plan(rbind(v[1,], low[2,])), "unchanged")
  expect_error(report_plan(v[1,]), "unchanged")
  legacy <- v
  attr(legacy, "validation_key") <- NULL
  attr(legacy, "validation_settings")[c("seed","limits","spec","custom_data")] <- NULL
  legacy$singular_rate <- legacy$top_error_reason <- NULL
  expect_identical(summary(legacy)$decision, "hold")
  expect_match(summary(legacy)$next_step, "Recover")
  expect_match(report_plan(legacy, FALSE), "Provenance is unverified")
  for (bad in list(0, limits[-1], unname(limits), c(limits, limits[1]), limits*NA, limits*2))
    expect_error(validate(bad), "limits")
})

test_that("partial schedules, missing truth and all failures keep the correct denominators", {
  d <- design_crossed(list(A=c("a","b")), items_per_subject=4, item_seed=12,
                      participant_dropout=.2, attrition=.1)
  g <- calibrate_dgp(d, c(.35,.65), subj_sd=.4, item_sd=.4)
  sp <- specify_target(g,"A","logit",criterion="joint",ci_width=4)
  lim <- c(min_valid_rate=.9, min_coverage=.925, max_null_detection=.075)
  gen <- function(schedule,spec) simulate_dgp_data(spec$dgp, schedule=schedule)
  v <- suppressMessages(validate_design_point(sp,20,8,nsim=4,data_fn=gen,limits=lim))
  expect_equal(summary(v)$scheduled, 80L)
  expect_equal(summary(v)$expected, 58L)
  expect_true(is.na(summary(v)$null_detection_hi))
  expect_match(summary(v)$reason, "null detection unverified")
  txt <- report_plan(v,FALSE)
  expect_match(txt,"True target unverified")
  expect_match(txt,"Power requires a verified nonzero effect")
  expect_false(grepl("NA NA|status was NA", txt))
  expect_match(txt,"Joint attainment")
  expect_false(grepl("Type I error", txt))
  for (policy in c("conditional", "effective")) {
    sp$failure_policy <- policy
    sp$dgp$design$participant_dropout <- 1 - 1e-12
    v <- validate_design_point(sp,20,8,nsim=4,limits=lim)
    expect_equal(v$n_valid, c(0,0))
    expect_match(summary(v)$reason, "null valid fraction fail")
    expect_match(summary(v)$next_step, "failed fits")
    expect_match(summary(validate_design_point(sp,20,8,nsim=4))$next_step, "failed fits")
    expect_match(summary(v)$target_evidence,
      if (policy == "effective") "0/4" else "0 eligible replications", fixed = TRUE)
    txt <- report_plan(v,FALSE)
    expect_match(txt, "Usable intervals 0/4. Interval obtained and covering truth in 0/4",fixed=TRUE)
    expect_match(txt, "Coverage not estimable")
    expect_match(txt, if (policy=="effective") "Detection 0.0% (0/4)" else "Detection not estimable", fixed=TRUE)
  }
})

test_that("absolute probability precision is assessed without a fictitious null", {
  g <- calibrate_dgp(design_crossed(list()), .6, subj_sd=.4, item_sd=.3)
  sp <- specify_target(g,"(Intercept)","pp",criterion="ci_width",ci_width=50,prob_se_method="joint_delta")
  lim <- c(min_valid_rate=.9,min_coverage=.925)
  v <- suppressMessages(validate_design_point(sp,16,8,nsim=5,limits=lim))
  expect_error(validate_design_point(sp,16,8,nsim=5,limits=c(lim,max_null_detection=.1)),"limits")
  expect_true(is.na(summary(v)$null_valid))
  expect_match(summary(v)$target_evidence, "Width attainment (width <= 50 pp)", fixed = TRUE)
  expect_false(grepl("null", summary(v)$reason))
  txt <- report_plan(v,FALSE)
  expect_match(txt, "Width attainment")
  expect_match(txt, "No zero-contrast null")
  expect_false(grepl("Type I error|Detection", txt))
})

test_that("separate and same-study targets retain the right counts and Wilson bounds", {
  g <- calibrate_dgp(design_crossed(list(A = c("a", "b")), contrast = "treatment"),
                     c(.4, .6), subj_sd = .4, item_sd = .3)
  limits <- c(min_valid_rate = .8, min_coverage = .925, max_null_detection = .075)
  # 700 both, 150 detection only, 150 width only. All valid intervals cover truth.
  u <- specify_target(g, "A", "logit")$true_beta
  evaluate <- function(spec, n_subj, n_item, nsim, ...) {
    est <- u * rep(c(1, 2, .5), c(700, 150, 150))
    if (spec$true_beta == 0) est[] <- 0
    se <- u * rep(c(.32, .7, .32), c(700, 150, 150))
    length(est) <- length(se) <- nsim
    ev <- summarize_mc_metrics(est, se, singular = rep(FALSE, nsim), converged = is.finite(est),
      spec = spec, n_subj = n_subj, n_item = n_item, nsim = nsim, engine_use = spec$engine)
    ev[c(pattern_columns, fit_count_columns)] <- 0L
    ev
  }
  local_mocked_bindings(evaluate_design_point = evaluate, .package = "glmmplanr")
  run <- function(criterion, n = 1000L, policy = "effective", assurance = .80) {
    sp <- specify_target(g, "A", "logit", criterion = criterion, ci_width = 1.5 * u,
      control = target_control(failure_policy = policy, ci_assurance = assurance))
    validate_design_point(sp, 80, 120, nsim = n, limits = limits)
  }
  both <- run("both")
  joint <- run("joint")
  expect_identical(summary(both)$decision, "meets_limits")
  expect_identical(summary(joint)$decision, "revise")
  expect_equal(both$joint_attainment[2], .7)
  expect_equal(joint$detection[2], .85)
  expect_equal(joint$width_attainment[2], .85)
  expect_match(summary(both)$target_evidence, "850/1000.*82.65%.*850/1000.*82.65%")
  expect_match(summary(joint)$target_evidence, "700/1000.*72.76%.*upper bound below")
  expect_match(summary(run("both", assurance = .95))$target_evidence, "upper bound below the 95%")
  for (v in list(both, joint)) {
    expect_match(report_plan(v, FALSE), summary(v)$target_evidence, fixed = TRUE)
    expect_match(report_plan(v, FALSE), summary(v)$next_step, fixed = TRUE)
  }
  cond <- summary(run("both", 1200L, "conditional"))
  expect_match(cond$target_evidence, "850/1000")
  expect_match(cond$reason, "planned valid fraction fail")
  expect_match(cond$next_step, "failed fits")
  expect_identical(cond$decision, "revise")
  expect_match(summary(run("joint", 1200L))$target_evidence, "700/1200")
  rope <- validate_design_point(specify_target(g, "A", "logit", criterion = "rope",
    control = target_control(rope = c(-.1, .1))), 80, 120, nsim = 1000L, limits = limits)
  expect_match(summary(rope)$target_evidence, "ROPE exclusion [-0.1, 0.1] logit", fixed = TRUE)
})

test_that("the two nulls for the published interaction agree with direct integration", {
  ref <- study_reference("monaghan_2026")
  g <- dgp_from_parameters(ref)
  probability <- function(eta) stats::integrate(function(z)
    plogis(eta + sqrt(.29 + .19) * z) * dnorm(z), -Inf, Inf, rel.tol=1e-11)$value
  baseline <- log(1.69 * 1.55^2 * 1.16)
  difference <- function(b) {
    eta <- baseline + c(0, log(1.21), log(.63), log(.63*1.21) + b)
    100 * sum(c(1,-1,-1,1) * vapply(eta, probability, 0))
  }
  logit_null <- null_target_spec(specify_target(g, ref$effect, "logit"))
  pp_null <- null_target_spec(specify_target(g, ref$effect, "pp"))
  expect_equal(logit_null$true_beta, 0)
  expect_equal(logit_null$true_prob_diff_pp, difference(0), tolerance=1e-8)
  expect_equal(difference(0), .676668, tolerance=1e-5)
  # The package shifts all four logits along the contrast. A change only in
  # the last cell would define a different zero-difference population.
  cell_logits <- as.numeric(g$mu_cells)
  weights <- c(1, -1, -1, 1)
  root <- uniroot(function(a)
    sum(weights * vapply(cell_logits + a * weights, probability, 0)), c(-1,1), tol=1e-12)$root
  expect_equal(pp_null$true_beta, sum(weights * (cell_logits + root * weights)), tolerance=1e-7)
  expect_equal(pp_null$true_effect_target,0,tolerance=1e-8)
  expect_equal(report_interval_yield(504L,512L,469/504),
    "Usable intervals 504/512. Interval obtained and covering truth in 469/512 attempts.")
  expect_equal(report_mc_rate(111/512,512),"21.7% (111/512)")
})

test_that("zero and unverified effects cannot supply evidence for a power threshold", {
  g <- calibrate_dgp(design_crossed(list(mode = c("a", "b"))), c(.65, .65),
                     subj_sd = .8, item_sd = .6)
  for (criterion in c("power", "both", "joint", "ci_width")) {
    sp <- specify_target(g, "mode", "pp", criterion = criterion, ci_width = 100,
                         prob_se_method = "joint_delta")
    v <- validate_design_point(sp, 16, 8, nsim = 3L)
    tab <- summary(unserialize(serialize(v, NULL)))
    txt <- report_plan(v, FALSE)
    expect_match(txt, "Type I error")
    expect_false(grepl("NA NA|status was NA", txt))
    if (criterion != "ci_width") {
      expect_true(is.na(tab$target_status))
      expect_equal(tab$decision, "hold")
      expect_match(tab$reason, "not applicable at zero")
      expect_false(grepl("Detection .*80% minimum|detection >= 80%", txt))
    }
    if (criterion %in% c("both", "ci_width")) expect_match(tab$target_evidence, "Width attainment")
  }
})

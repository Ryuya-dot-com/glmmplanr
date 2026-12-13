test_that("a saved GLMM report distinguishes attempts, eligible fits and covering intervals", {
  d <- design_crossed(list(condition = c("A", "B")))
  g <- calibrate_dgp(d, c(.4, .55), subj_sd = .5, item_sd = .3)
  for (policy in c("effective", "conditional")) {
    sp <- specify_target(g, "condition", scale = "logit", criterion = "both", ci_width = 1,
      control = target_control(failure_policy = policy))
    # Two valid intervals both cover truth. Only the first excludes zero and meets width.
    row <- summarize_mc_metrics(c(sp$true_beta, 0, NA), c(.01, 1, NA),
      singular = rep(FALSE, 3), converged = c(TRUE, TRUE, FALSE), spec = sp,
      n_subj = 16L, n_item = 8L, nsim = 3L, engine_use = sp$engine)
    plan <- structure(list(optimal = row, spec = sp, feasible = FALSE), class = "glmmplanr_result")
    txt <- report_plan(unserialize(serialize(plan, NULL)), FALSE)
    expect_match(txt, "lacks the verified rows")
    expect_match(txt, "Usable intervals 2/3. Interval obtained and covering truth in 2/3 attempts.", fixed = TRUE)
    expect_match(txt, "Coverage 100.0% (2/2)", fixed = TRUE)
    fraction <- if (policy == "effective") "33.3% (1/3)" else "50.0% (1/2)"
    for (label in c("Detection", "Width attainment", "Detection and width in the same replication")) {
      expect_match(txt, paste(label, fraction), fixed = TRUE)
    }
    # Older optimized plans can lack the same-replication estimate.
    plan$optimal$joint_prob <- NULL
    expect_false(grepl("Detection and width in the same replication", report_plan(plan, FALSE), fixed = TRUE))
  }
})

test_that("a search distinguishes insufficient fits, uncertainty and clear shortfalls", {
  v <- data.frame(decision_status = c("fail", "indeterminate", "fail"),
    n_valid = c(64L, 64L, 0L), valid_rate = c(1, 1, 0),
    power_mc_hi = c(.95, .95, 0), aipe_mc_hi = c(.9, .9, 0), joint_mc_hi = c(.7, .84, 0))
  x <- list(verified = v, spec = list(criterion = "joint", power_min = .8, ci_assurance = .95,
    failure_policy = "effective"), search_meta = list(excluded_max_run = data.frame(n_subj = 10)))
  message <- unconfirmed_designs(x)
  expect_match(message, "3 verified designs, 1 fell below.*1 remained indeterminate.*1 lacked")
  expect_match(message, "fresh check")
  expect_match(message, "excluded 1")
  expect_false(grepl("Every verified design", message))
  x$verified <- v[1, ]
  expect_match(unconfirmed_designs(x), "upper bound")
  x$spec$criterion <- "both"
  expect_match(unconfirmed_designs(x), "upper bound")
  x$spec$failure_policy <- "conditional"
  x$spec$min_valid_rate <- .9
  x$verified$valid_rate <- .75
  expect_match(unconfirmed_designs(x), "lacked enough valid fits")
  x$verified$aipe_mc_hi <- NULL
  expect_match(unconfirmed_designs(x), "missing counts or bounds")
})

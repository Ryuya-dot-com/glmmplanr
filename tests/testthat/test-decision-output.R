test_that("zero-effect detection retains precision and has no power decision", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- calibrate_dgp(d, c(.65, .65), subj_sd = .8, item_sd = .6, slope_sd_ratio = 0)
  sp <- specify_target(g, "mode", scale = "pp", prob_se_method = "joint_delta")
  for (criterion in c("power", "both", "joint")) {
    sp$criterion <- criterion
    sp$ci_width <- 100
    ev <- evaluate_design_point(sp, 16, 8, nsim = 4L)
    expect_true(is.na(ev$decision_status) && is.na(ev$criterion_met))
    expect_true(is.finite(ev$power))
  }
  custom <- function(schedule, spec) simulate_dgp_data(spec$dgp, schedule = schedule)
  expect_message(v <- validate_design_point(sp, 16, 8, 3, data_fn = custom), "unverified")
  expect_true(all(is.na(v$decision_status)))
  expect_true("Planned-input detection" %in% as.character(plot(v)$data$panel))
  sp$criterion <- "ci_width"
  p <- optimize_sample_size(sp, 16, 8, method = "grid", nsim_final = 4L, verbose = FALSE)
  expect_false(is.na(p$optimal$decision_status))
  outputs <- c(paste(capture_messages(print(p)), collapse = " "), report_plan(p, FALSE),
               as.character(plot(p, metric = "power")$data$panel),
               paste(as_gt(p)[["_boxhead"]]$column_label, collapse = " "))
  for (value in outputs) {
    expect_match(value, "Type I error")
    expect_false(grepl("H1 [Cc]overage|[Pp]ower =|[Pp]ower [(]|not evaluated", value))
  }
  st <- stress_test_models(g, "mode", 16, 8, nsim = 2)
  tbl <- as_gt(st)
  labels <- paste(tbl[["_boxhead"]]$column_label, collapse = " ")
  expect_match(labels, "Type I error [(]planned")
  expect_match(labels, "Mean width (logit)", fixed = TRUE)
  expect_false(grepl("Maximal", tbl[["_heading"]]$subtitle))
})

test_that("surfaces use evaluated scenarios and separate null and non-null rates", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- function(p) calibrate_dgp(d, c(.6, p), subj_sd = .8, item_sd = .6, slope_sd_ratio = 0)
  z <- g(.6)
  a <- g(.7)
  b <- g(.75)
  sp <- specify_target(z, "mode", scale = "pp", prob_se_method = "joint_delta")
  plan <- function(x, y) optimize_sample_size(sp, 16, 8, method = "grid", nsim_final = 3,
    scenarios = list(standard = x, alternative = y), workers = 1, verbose = FALSE)
  p <- plan(a, b)
  expect_equal(as.character(plot(p)$data$panel), "Power (target 80%)")
  fig <- plot(p, type = "scenarios")
  expect_equal(ggplot2::ggplot_build(fig)$data[[1L]]$xintercept, 80)
  expect_true("Power (%)" %in% fig$data$panel)
  expect_equal(p$robust$comparison$worst_case_power[2L], min(p$robust$scenario_evaluations$power))
  expect_equal(switch_preference(p, "fewer_items")$optimal$n_subj, 16)
  sp$criterion <- "ci_width"
  sp$ci_width <- 100
  m <- plan(a, z)
  expect_match(as.character(plot(m)$data$panel), "Width attainment")
  for (type in c("contour", "surface3d")) {
    expect_error(plot(m, type = type, metric = "power"), "cannot share")
  }
  expect_setequal(as_gt(m, "robust")[["_data"]]$rate_kind, c("Power", "Type I error"))
  expect_true(all(is.na(m$surface$pred_power)))
  expect_true(all(is.na(m$robust$comparison$worst_case_power)))
  null <- plan(z, z)
  expect_match(as.character(plot(null, metric = "power")$data$panel), "Type I error")
  null$robust$scenario_evaluations$power <- c(.075, .025)
  ranked <- switch_preference(null, "fewer_items")
  expect_true(all(is.na(ranked$robust$comparison$worst_case_power)))
  expect_equal(ranked$robust$comparison$worst_case_type_I_error, c(.075,.075))
  surfaces <- lapply(c(.075,.025), function(v) data.frame(pred_power = v,
    pred_ci_width = 1, pred_prob_ci_width_pp = 1))
  expect_equal(robust_surface(data.frame(n_subj = 16), surfaces, null$robust$specs)$pred_power, .075)
})

test_that("conditional width successes cannot conceal an insufficient valid-fit rate", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- calibrate_dgp(d, c(.6, .7), subj_sd = .8, item_sd = .6, slope_sd_ratio = 0)
  sp <- specify_target(g, "mode", criterion = "ci_width", ci_width = 100,
    control = target_control(failure_policy = "conditional", min_valid_rate = .98))
  p <- optimize_sample_size(sp, 8, 4, method = "grid", nsim_final = 3, verbose = FALSE)
  # Deterministic counts isolate the valid-fit rule from platform-specific convergence.
  ok <- seq_len(80) <= 77
  row <- summarize_mc_metrics(rep(1, 80), rep(.1, 80), rep(.1, 80), rep(.02, 80),
    rep(NA, 80), ok, status = ifelse(ok, "converged", "non_pd_hessian"),
    spec = sp, n_subj = 8, n_item = 4, nsim = 80, engine_use = sp$engine)
  expect_equal(row$decision_status, "fail")
  expect_gt(row$aipe_mc_lo, sp$ci_assurance)
  p$optimal <- p$verified <- row
  p$feasible <- FALSE
  outputs <- c(paste(capture_messages(print(p)), collapse = " "), report_plan(p, FALSE),
               as_gt(p, "verified")[["_data"]]$fit_reason)
  for (value in outputs) {
    expect_match(value, "77 of 80")
    expect_match(value, "96.25%")
    expect_match(value, "98%")
  }
})

test_that("stored plans are checked before re-ranking, reporting and extra draws", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- function(ch) calibrate_dgp(d, c(.6, .7), chance = ch, subj_sd = .8, item_sd = .6,
                                 slope_sd_ratio = 0)
  g0 <- g(0)
  sp <- specify_target(g0, "mode", scale = "pp", criterion = "rope", prob_se_method = "joint_delta",
    control = target_control(contrast_weights = c(a = 0, b = 1), rope = c(10, 20)))
  p <- optimize_sample_size(sp, 16, 8, method = "grid", nsim_final = 3,
    scenarios = list(standard = g0, three = g0), verbose = FALSE)
  p$robust$specs$standard$rope_explicit <- NULL
  expect_s3_class(switch_preference(p), "glmmplanr_result")
  p$robust$specs$three$dgp <- g(1/3)
  for (f in list(switch_preference, topup_verification, report_plan, as_gt, plot)) {
    expect_error(f(p), "attainable")
  }
  p$robust <- NULL
  p$spec <- specify_target(calibrate_dgp(d, c(.6, .6), subj_sd = .8, item_sd = .6),
                           "mode", scale = "pp")
  expect_error(switch_preference(p), "Type I error")
  expect_error(topup_verification(p), "Type I error")
})

test_that("all-recruit assurance cannot exceed the dropout ceiling", {
  losses <- data.frame(ability = rep(.1, 16), difficulty = .2)
  assess <- function(d, assurance = .8) {
    rasch_attainment(losses, c(ability = 1, difficulty = 1), 24L, d, assurance, .95)
  }
  blocked <- assess(.01)
  expect_true(all(blocked$mc_lo > .8 & blocked$n_met == 16L))
  expect_identical(blocked$decision, c("fail", "pass", "fail"))
  expect_true(all(assess(0)$decision == "pass"))
  expect_true(all(assess(.01, .99^24)$decision == "pass"))
  expect_true(all(rasch_attainment(losses["difficulty"], c(difficulty = 1), 24L,
    .01, .8, .95)$decision == "pass"))

  fixed <- plan_rasch_fixed_bank(seq(-1, 1, length.out = 12), 24, c(ability = 1.5),
    participant_dropout = .01, seed = 62L, nsim = 16L)
  d <- design_crossed(list(), allocation = "crossed", participant_dropout = .01)
  g <- calibrate_dgp(d, .65, subj_sd = .8, item_sd = .6)
  random <- plan_rasch_precision(g, data.frame(n_subj = 24, n_item = 24),
    c(ability = 1.5), seed = 2L, nsim = 16L)
  expect_true(is.na(fixed$recommended_n_subj))
  expect_equal(nrow(random$pareto), 0L)
  for (p in list(fixed, random)) {
    expect_true(all(p$summary$decision == "fail"))
    expect_match(report_plan(p, FALSE), "78.5678%.*unreachable")
    expect_true(all(plot(p)$data$decision == "fail"))
  }
})

test_that("only evaluated designs constrain the common item bank and trial budget", {
  dg <- function(k) {
    d <- design_crossed(list(mode = c("a", "b")), items_per_subject = k)
    calibrate_dgp(d, c(.6, .7), subj_sd = .8, item_sd = .6, slope_sd_ratio = 0)
  }
  scenarios <- list(short = dg(8L), long = dg(12L))
  run <- function(template, bounds) {
    sp <- specify_target(template, "mode", criterion = "ci_width", ci_width = 100,
      scale = "pp", prob_se_method = "joint_delta")
    optimize_sample_size(sp, 24L, bounds, method = "grid", nsim_final = 3L,
      scenarios = scenarios, prefer = "fewer_items", verbose = FALSE,
      control = optimize_control(nsim_sensitivity = 0L))
  }
  p <- run(scenarios$long, c(10,16))
  q <- run(dg(24L), c(10,16))
  expect_identical(p$surface, q$surface)
  expect_identical(p$optimal, q$optimal)
  expect_equal(q$surface$n_item, c(12,14,16))
  expect_true(all(q$surface$n_trials_scheduled == 288L))
  expect_true(all(q$surface$n_trials_expected == 288L))
  expect_true(all(q$surface$n_trials_scheduled_mean == 240))
  expect_error(run(dg(8L), c(8,10)), "items_per_subject")
  expect_equal(common_balance(list(list(k = 4L), list(k = 6L)), "k"), 12L)
})

test_that("custom responses respect scheduled trial multiplicities", {
  d <- design_crossed(list(mode = c("a", "b")), allocation = "crossed")
  sched <- generate_design_schedule(d, 8L, 4L)
  tr <- sched$trials
  tr$y <- rep_len(0:1, nrow(tr))
  expect_warning(validate_custom_data(tr[rev(seq_len(nrow(tr))), ], sched), NA)
  expect_warning(validate_custom_data(tr[-1, ], sched), NA)
  expect_warning(validate_custom_data(tr[FALSE, ], sched), NA)
  bad <- tr
  bad[2, ] <- tr[1, ]
  check <- custom_trial_check(sched$trials)
  expect_warning(validate_custom_data(bad, sched, check), "1 excess trial row")
  expect_warning(validate_custom_data(bad, sched, check), NA)
  expect_warning(validate_custom_data(rbind(tr,tr), sched), "64 excess trial rows")
  sched$trials <- rbind(tr, tr)
  expect_warning(validate_custom_data(rbind(tr,tr), sched), NA)
})

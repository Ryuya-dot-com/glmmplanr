test_that("long-bank MML and posterior means agree with independent integration", {
  n <- 300L
  m <- 80L
  b <- seq(-2, 2, length.out = m)
  d <- design_crossed(list())
  schedule <- generate_design_schedule(d, n, m)
  base <- allocate_stage_point_streams(2026L, 1L, 1L, 1L)[[1L]]
  sim <- with_rng_stream(derive_rep_substreams(base, 1L)[[1L]],
                         simulate_fixed_bank_trials(d, schedule, b, 1.5, TRUE))
  tr <- sim$trials
  fit <- fit_rasch_fixed_mml(tr, n, m, rep(TRUE, m))
  expect_true(is.na(fit$error))
  # Direct marginal likelihood, score-grouped R optimizer, standard-normal mesh .025.
  expect_equal(sqrt(fit$person_var), 1.456593, tolerance = 1e-5)
  expect_equal(sqrt(mean((fit$ability - sim$theta)^2)), .3088692, tolerance = 1e-5)
  for (i in c(1L, 2L, 3L)) {
    response <- tr$subj_id == i
    log_post <- function(t) {
      sum(stats::dbinom(tr$y[response], 1L, plogis(t - fit$b_est[tr$item_id[response]]),
                        log = TRUE)) + dnorm(t, sd = sqrt(fit$person_var), log = TRUE)
    }
    center <- log_post(fit$ability[i])
    f <- function(t) exp(vapply(t, log_post, numeric(1)) - center)
    area <- function(g) integrate(g, -Inf, Inf, rel.tol = 1e-9)$value
    expect_lt(abs(fit$ability[i] - area(function(t) t * f(t)) / area(f)), 1e-5)
  }
})

test_that("ROPE bounds apply to each scenario and irrelevant absolute rates are missing", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- function(chance) calibrate_dgp(d, c(.6, .7), chance = chance, subj_sd = .8, item_sd = .6,
                                     slope_sd_ratio = 0)
  g0 <- g(0)
  g3 <- g(1/3)
  w <- c(a = 0, b = 1)
  for (unit in c("prob", "pp")) {
    factor <- if (unit == "pp") 100 else 1
    ctl <- target_control(contrast_weights = w, rope = c(.1, .2) * factor)
    target <- function(g) specify_target(g, "mode", scale = unit, criterion = "rope", control = ctl)
    expect_error(target(g3), "attainable")
    expect_error(optimize_sample_size(target(g0), 48, 24, method = "grid", nsim_final = 2,
                                     scenarios = list(standard = g0, three = g3), verbose = FALSE),
                 "three.*attainable")
    expect_false(check_rope_range(c(0, 1/3) * factor, g3, w, unit, "ci_width"))
    expect_true(check_rope_range(c(-.1, .1) * factor, g3, c(-1, 1), unit, "rope"))
  }
  width <- function(rope) specify_target(g3, "mode", scale = "pp", criterion = "ci_width",
    ci_width = 10, prob_se_method = "joint_delta", control = target_control(contrast_weights = w, rope = rope))
  a <- suppressMessages(validate_design_point(width(NULL), 48, 24, nsim = 3))
  b <- suppressMessages(validate_design_point(width(c(60, 65)), 48, 24, nsim = 3))
  expect_true(is.na(a$rope_attainment))
  expect_true(is.finite(b$rope_attainment))
  expect_equal(a$width_attainment, b$width_attainment)
})

test_that("search and validation streams are separate and malformed or repeated states fail", {
  s <- validation_streams(2026L, 5L)
  search <- allocate_stage_point_streams(2026L, 2L, 1L, 1L)[[1L]]
  expect_identical(anyDuplicated(c(s$null, s$planned, derive_rep_substreams(search, 5L))), 0L)
  expect_identical(s$planned[1:3], validation_streams(2026L, 3L)$planned)
  d <- design_crossed(list(mode = c("a", "b")))
  sp <- specify_target(calibrate_dgp(d, c(.6, .7), subj_sd = .8, item_sd = .6), "mode")
  evaluate <- function(seeds) evaluate_design_point(sp, 16L, 8L, nsim = 2L, stream_seeds = seeds)
  expect_error(evaluate(rep(s$planned[1L], 2L)), "Duplicate")
  expect_error(evaluate(list(1L, 1L)), "seven-integer")
  expect_error(evaluate(list(s$planned[[1L]], c(10407L, rep(0L, 6L)))), "seven-integer")
  expect_identical(evaluate(s$planned), evaluate(s$planned[1:2]))
  # Changing a generator code does not make a second independent state.
  with_header <- function(code) c(code, s$planned[[1L]][-1L])
  expect_error(evaluate(list(with_header(10407L), with_header(10507L))), "Duplicate")
  for (code in c(110403L, 110307L, 120407L, 210407L, -407L)) {
    expect_error(evaluate(list(with_header(code), s$planned[[2L]])), "seven-integer")
  }
  newer <- list(with_header(110407L), s$planned[[2L]])
  if ("binom.kind" %in% names(formals(base::RNGkind))) {
    expect_equal(evaluate(newer)$nsim, 2L)
    expect_error(evaluate(list(with_header(10407L), newer[[1L]])), "Duplicate")
  } else {
    expect_error(evaluate(newer), "seven-integer")
  }
})

test_that("a zero contrast is a false-positive check and cannot be optimized for power", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- calibrate_dgp(d, c(.65, .65), subj_sd = .8, item_sd = .6)
  sp <- specify_target(g, "mode", scale = "pp", prob_se_method = "joint_delta")
  expect_error(optimize_sample_size(sp, 16, 8, nsim_final = 2, verbose = FALSE), "Type I error")
  expect_true(all(is.na(validate_design_point(sp, 16, 8, 2)$decision_status)))
  expect_equal(plan_plot_metric(sp, "power")$label, "Type I error")
  expect_equal(plan_plot_metric(sp, "power")$target, sp$alpha)
  sp$criterion <- "ci_width"
  sp$ci_width <- 10
  expect_true(is.finite(optimize_sample_size(sp, 16, 8, nsim_final = 2, verbose = FALSE)$verified$aipe_prob))
})

test_that("verification tables report the actual Wilson level, including mixed rows", {
  d <- design_crossed(list(mode = c("a", "b")))
  g <- calibrate_dgp(d, c(.6, .7), subj_sd = .8, item_sd = .6)
  p <- optimize_sample_size(specify_target(g, "mode"), c(16, 18), 8, method = "grid",
    nsim_final = 3, verbose = FALSE, control = optimize_control(mc_adjustment = "bonferroni"))
  expect_equal(p$verified$mc_conf_level_used, rep(.975, 2L))
  expect_match(as.character(as_gt(p, which = "verified")[["_source_notes"]]), "97.5% Wilson", fixed = TRUE)
  p$verified$mc_conf_level_used[1L] <- .99375
  expect_equal(sort(as_gt(p, which = "verified")[["_data"]]$mc_level), c("97.5%", "99.375%"))
})

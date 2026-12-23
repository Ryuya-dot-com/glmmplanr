test_that("signed targets and error checks cannot contradict one another", {
  eq <- range_scenarios(c(-2, 1), 3, "equivalence", 5)
  expect_equal(eq$truth_pp[eq$role == "target"], c(-2, -.5, 0, 1))
  expect_equal(eq$truth_pp[eq$role == "false_equivalence"], c(-7.5, -5.25, -5, 5, 5.25, 7.5))
  expect_equal(range_scenarios(c(-2, -2), 4, "difference", NULL)$truth_pp, c(-2, 0))
  expect_error(range_scenarios(c(-1, 1), 2, "difference", NULL), "zero")
  expect_error(range_scenarios(c(0, 2), 2, "both", 5), "zero")
  expect_error(range_scenarios(c(2, 1), 2, "difference", NULL), "ordered")
  expect_error(range_scenarios(c(-5, 1), 2, "equivalence", 5), "strictly")
  expect_error(range_scenarios(c(1, 6), 2, "both", 5), "strictly")
  expect_error(range_scenarios(c(1, 2), 2, "equivalence", NULL), "margin_pp")
  expect_error(range_scenarios(c(1, 3), 2, "difference", 5), "margin_pp")
})

test_that("both means joint success, with strict TOST and difference endpoints", {
  h <- qnorm(.04, lower.tail = FALSE)
  z <- qnorm(.025, lower.tail = FALSE)
  x <- data.frame(estimate = c(0, 2.5, -2.5, 6, 5-h, h-5, z, NA_real_),
                  std_error = 1, valid = c(rep(TRUE, 7), FALSE))
  r <- range_counts(x, .05, .04, 5)
  expect_equal(unlist(r, use.names = FALSE), c(8, 7, 5, 4, 2))
  x$estimate <- -x$estimate
  expect_identical(range_counts(x, .05, .04, 5), r)
  expect_true(is.na(range_counts(x, .05, .04, NULL)$n_both))
  x$valid[] <- FALSE
  expect_equal(range_counts(x, .05, .04, 5)$n_equivalent, 0)
})

test_that("uncertainty and failures are accounted for separately at each truth", {
  s <- list(goal = "both", mc_conf_level = .95, power_min = .8, max_error = .05, min_valid_rate = .99)
  x <- data.frame(role = c("target", "false_positive", "false_equivalence"),
                  nsim = 10000L, n_valid = 9999L, n_difference = c(9500, 300, 9500),
                  n_equivalent = c(9500, 9999, 600), n_both = c(9000, 0, 0))
  v <- range_decisions(x, s, TRUE)
  expect_equal(v$count, c(9000, 301, 601))
  expect_equal(v$status, c("pass", "pass", "fail"))
  expect_true(all(v$hi > range_decisions(x, s, FALSE)$hi))
  for (i in 1:3) {
    ci <- binom.test(v$count[i], v$nsim[i], conf.level = 1 - .05/6)$conf.int
    expect_equal(c(v$lo[i], v$hi[i]), as.numeric(ci))
  }
  x$n_both[1] <- 8000
  expect_equal(range_decisions(x, s, TRUE)$status[1], "indeterminate")
  x$n_both[] <- x$n_equivalent[] <- x$n_difference[] <- x$n_valid[] <- 0L
  v <- range_decisions(x, s, TRUE)
  expect_equal(v$rate, c(0, 1, 1))
  expect_true(all(v$status == "fail"))
  expect_true(all(v$valid_lo == 0))
  expect_equal(v$hi[-1], c(1, 1))
})

test_that("only verified allocations can be selected, including all trade-offs", {
  d <- design_crossed(list(method = c("A", "B")))
  a <- range_allocations(d, data.frame(n_subj = c(60, 10, 30, 60), n_item = c(20, 10, 20, 10)))
  x <- data.frame(id = rep(1:4, each = 2), truth_pp = c(5, 0),
                  role = c("target", "false_positive"), rate = c(.9, .03),
                  lo = c(.87, .01), hi = c(.93, .04), valid_lo = .997, status = "pass")
  expect_null(range_summary(a, x, x[FALSE, ])$optimal)
  v <- x
  v$status[1] <- "indeterminate"
  r <- range_summary(a, x, v)
  expect_equal(r$candidates$status[1], "indeterminate")
  expect_equal(r$optimal$n_subj, 60)
  expect_equal(r$optimal$n_item, 10)
  expect_equal(r$pareto$n_subj, c(60, 30))
  v$status[3] <- "fail"
  expect_equal(range_summary(a, x, v)$optimal$n_subj, 30)
  partial <- design_crossed(list(method = c("A", "B")), items_per_subject = 8)
  expect_equal(range_allocations(partial, a)$n_trials_scheduled, sort(a$n_subj * 8))
})

test_that("a complete run uses fresh streams and retains evidence across serialization", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(.5, .5), subj_sd = .55, item_sd = .4)
  a <- data.frame(n_subj = c(16, 24), n_item = 12)
  run <- function(pairs) plan_effect_range(g, "method", c(6, 9), pairs,
    alpha = .05, max_error = .05, n_points = 2, nsim = 1, nsim_verify = 8, seed = 667)
  set.seed(721)
  before <- .Random.seed
  p <- run(a)
  expect_identical(.Random.seed, before)
  expect_identical(p$verification, run(a[2:1, ])$verification)
  expect_equal(nrow(p$verification), 6L)
  expect_null(p$optimal)
  expect_true(all(summary(p)$status != "confirmed"))
  expect_match(report_plan(p, FALSE), "No allocation confirmed")
  expect_output(print(p), "Experimental")
  g6 <- scenario_dgps(g, "method", 6)[[1]]
  sp <- specify_target(g6, "method", "pp", prob_se_method = "joint_delta")
  stream <- allocate_stage_point_streams(667, 2, 1, 6)[[1]]
  ev <- evaluate_design_point(sp, 16, 12, 8, stream_seeds = derive_rep_substreams(stream, 8),
                              keep_estimates = TRUE)
  z <- attr(ev, "estimates")
  expect_equal(p$verification$n_difference[1],
               sum(z$valid & 2 * pnorm(-abs(z$estimate / z$std_error)) < .05))
  expect_equal(p$verification$coverage[1], ev$prob_coverage)
  f <- tempfile()
  saveRDS(p, f)
  expect_identical(summary(readRDS(f)), summary(p))
  p$settings$power_min <- .1
  expect_error(report_plan(p), "changed")
})

test_that("invalid allocations, inputs, and inaccessible control points fail before fitting", {
  d <- design_crossed(list(method = c("A", "B")), contrast = "treatment")
  g <- calibrate_dgp(d, c(.96, .96), subj_sd = .5, item_sd = .3)
  a <- data.frame(n_subj = 12, n_item = 8)
  run <- function(pairs = a, ...) plan_effect_range(g, "method", c(1, 2), pairs,
    nsim = 1, nsim_verify = 1, ...)
  expect_error(run(rbind(a, a)), "distinct")
  expect_error(run(transform(a, n_item = 4.2)), "integer")
  expect_error(run(transform(a, n_subj = 11)))
  expect_error(run(goal = "equivalence", margin_pp = 3), "outside")
  expect_error(run(max_error = 0), "max_error")
  expect_error(run(n_points = 1), "n_points")
  expect_error(run(equivalence_alpha = .5), "equivalence_alpha")
  g$trial_process <- trial_process(carryover = c(A = .2, B = 0))
  expect_error(run(), "trial_process")
})

test_that("published assumptions and the chosen marginal comparison are reported", {
  g <- dgp_from_parameters(study_reference("monaghan_2026", table = "5"))
  p <- plan_effect_range(g, cell_contrast_weights(g$design, "training"), c(-1, 1), data.frame(n_subj = 80, n_item = 16),
                         "equivalence", 5, n_points = 3, nsim = 1, nsim_verify = 2)
  txt <- report_plan(p, FALSE)
  expect_match(txt, "Monaghan.*Table 5")
  expect_match(txt, "one_global = -1, one_local = 1, two_global = 0, two_local = 0")
  expect_equal(p$settings$spec$dgp$source, g$source)
  expect_equal(p$screen$truth_pp, c(-1, 0, 1, -7.5, -5.25, -5, 5, 5.25, 7.5))
  expect_equal(p$screen$events, p$screen$n_equivalent)
  p$screen$count[1] <- 500
  expect_error(summary(p), "changed")
})

test_that("the limiting checks retain each allocation's last stage and separate both errors", {
  d <- design_crossed(list(layout = c("A", "B")))
  g <- calibrate_dgp(d, c(.5, .5), subj_sd = .55, item_sd = .4)
  p <- plan_effect_range(g, "layout", c(2, 3),
    data.frame(n_subj = c(12, 24, 16, 32, 48), n_item = c(8, 16, 24, 20, 20)),
    "both", 5, n_points = 2, alpha = .025, equivalence_alpha = .025,
    max_error = .05, nsim = 100, nsim_verify = 10000, stage = "preview")
  a <- p$allocations
  s <- p$settings
  m <- nrow(p$scenarios)
  rows <- function(ids, n) {
    r <- data.frame(id = rep(ids, each = m), p$scenarios, nsim = n, n_valid = n)
    r$n_difference <- ifelse(r$role == "false_positive", 0L, n)
    r$n_equivalent <- ifelse(r$role == "false_equivalence", 0L, n)
    r$n_both <- pmin(r$n_difference, r$n_equivalent)
    r
  }
  result <- function(screen, verification) {
    range_result(c(range_summary(a, screen, verification),
      list(stage = "verified", scenarios = p$scenarios, screen = screen,
           verification = verification)), s)
  }
  screen <- rows(1:5, 100L)
  screen$n_both[1] <- 10L
  screen <- range_decisions(screen, s, FALSE)
  v <- rows(2:5, 10000L)
  v$n_both[v$id == 4 & v$truth_pp == 3] <- 8000L
  i <- v$id == 5 & v$truth_pp == -5
  v$n_valid[i] <- v$n_difference[i] <- 9700L
  v$n_equivalent[i] <- 500L
  v$n_difference[v$id == 5 & v$truth_pp == 0] <- 100L
  x <- result(screen, range_decisions(v, s, TRUE))
  b <- summary(x, details = TRUE)
  expect_identical(summary(x)$status,
    c("screened_out", "confirmed", "confirmed", "indeterminate", "fail"))
  expect_equal(nrow(b), 20)
  expect_equal(b$stage, rep(c("screen", "verification"), c(4, 16)))
  expect_equal(b$nsim, rep(c(100, 10000), c(4, 16)))
  expect_equal(b$truth_pp[b$n_subj == 32 & b$check == "joint_success"], 3)
  last <- b[b$n_subj == 48, ]
  expect_equal(last$check, c("joint_success", "false_positive", "false_equivalence", "valid_fit"))
  expect_equal(last$status, c("pass", "pass", "fail", "fail"))
  expect_equal(last$truth_pp, c(2, 0, -5, -5))
  expect_equal(last$count, c(10000, 100, 800, 9700))
  expect_equal(last$n_invalid, c(0, 0, 300, 300))
  expect_equal(last$rate, last$count / last$nsim)
  expect_equal(last$limit, c(.8, .05, .05, .99))
  ci <- binom.test(800, 10000, conf.level = 1 - .05 / (2 * nrow(v)))$conf.int
  expect_equal(c(last$lo[3], last$hi[3]), as.numeric(ci))
  txt <- report_plan(x, FALSE)
  expect_match(txt, "24 participants x 16 items")
  expect_match(txt, "16 participants x 24 items")
  expect_match(txt, "indeterminate on the joint success")
  expect_match(txt, "failed verification on the false equivalence")
  expect_match(txt, "failed verification on the valid fit")

  # All screened out. There are no simultaneous bounds to report.
  bad <- rows(1:5, 100L)
  bad$n_both[] <- 0L
  bad <- range_decisions(bad, s, FALSE)
  x <- result(bad, bad[FALSE, ])
  expect_true(all(summary(x, details = TRUE)$stage == "screen"))
  expect_match(report_plan(x, FALSE), "5 pairs failed screening")
  expect_false(grepl("simultaneous", report_plan(x, FALSE)))
})

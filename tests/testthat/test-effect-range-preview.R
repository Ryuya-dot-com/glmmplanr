range_example <- function() {
  d <- design_crossed(list(method = c("A", "B")))
  calibrate_dgp(d, c(.5, .5), subj_sd = .55, item_sd = .4)
}

test_that("preview reproduces exact count limits without simulations or RNG changes", {
  g <- range_example()
  a <- data.frame(n_subj = 8 * (2:6), n_item = 12)
  set.seed(312)
  before <- .Random.seed
  p <- plan_effect_range(g, "method", c(4, 5), a, stage = "preview",
                         assumed_error = c(.03, .04, .05, .055))
  expect_identical(.Random.seed, before)
  expect_null(p$screen)
  expect_null(p$verification)
  expect_error(summary(p, details = TRUE), "preview")
  expect_error(summary(p, details = NA), "details")
  expect_output(print(p), "No GLMM fits")
  expect_match(report_plan(p, FALSE), "exceeds the cap")
  b <- summary(p)
  expect_equal(b$retained, rep(c(1, 5), each = 4))
  expect_equal(b$screen_fits, rep(6000, 8))
  expect_equal(b$verification_fits, rep(c(12000, 60000), each = 4))
  expect_equal(b$max_errors, rep(c(72, 68), each = 4))
  expect_equal(b$required_nsim, c(1370, 6017, Inf, Inf, 1747, 7675, Inf, Inf))
  expect_equal(b$pass_probability[5:8], pbinom(68, 2000, c(.03, .04, .05, .055)))
  expect_true(all(b$pass_probability[b$assumed_error >= .05] <= b$tail[b$assumed_error >= .05]))
  for (i in c(1, 5)) {
    ci <- function(k) binom.test(k, 2000, conf.level = 1 - 2 * b$tail[i])$conf.int
    expect_lte(ci(b$max_errors[i])[2], .05)
    expect_gt(ci(b$max_errors[i] + 1)[2], .05)
    expect_gte(ci(b$min_successes[i])[1], .8)
    expect_lt(ci(b$min_successes[i] - 1)[1], .8)
    expect_gte(ci(b$min_valid[i])[1], .99)
    expect_lt(ci(b$min_valid[i] - 1)[1], .99)
  }
})

test_that("the first crossing agrees with exhaustive integer budgets including dips", {
  n <- 1:8200
  tail <- .05 / 120
  # Independently enumerate all n using a beta quantile for the upper bound.
  k <- qbinom(tail, n, .05)
  k <- k - (qbeta(tail, k + 1, n - k, lower.tail = FALSE) > .05)
  for (p in c(0, .01, .03, .04, .041, .049)) {
    prob <- pbinom(k, n, p)
    expect_equal(range_required_n(p, .05, tail, .8, 8200), which(prob >= .8)[1])
  }
  expect_true(pbinom(k[1747], 1747, .03) >= .8)
  expect_true(pbinom(k[1752], 1752, .03) < .8)
  expect_true(is.na(range_required_n(.04, .05, tail, .8, 7674)))
  expect_equal(range_required_n(.04, .05, tail, .8, 7675), 7675)
  expect_equal(range_error_limit(4, .5, 1/16), 0)
  expect_equal(range_required_n(0, .5, 1/16, .8, 4), 4)
})

test_that("preview uses actual scenario counts and flags infeasible budgets", {
  g <- range_example()
  a <- data.frame(n_subj = 16, n_item = 12)
  run <- function(...) plan_effect_range(g, "method", c(2, 3), a, "both", 5,
                                         stage = "preview", ...)
  p <- run(nsim_verify = 10)
  expect_equal(p$levels, c(difference = .05, equivalence = .04))
  expect_match(report_plan(p, FALSE), "perfect outcomes")
  expect_match(report_plan(p, FALSE), "illustration")
  b <- summary(p)
  expect_equal(b$points, c(12, 12))
  expect_equal(b$pass_probability, c(0, 0))
  expect_true(all(b$max_errors == -1 & b$min_valid > 10 & b$best_case_nsim > 10))
  eq <- plan_effect_range(g, "method", c(-2, 1), a, "equivalence", 5,
                          n_points = 3, stage = "preview", max_nsim = 100)
  expect_equal(summary(eq)$points, 10)
  expect_true(is.na(summary(eq)$required_nsim))
  expect_equal(eq$settings$missing_levels, c("equivalence_alpha", "max_error"))
  expect_error(run(assumed_error = c(.05, NA)), "assumed_error")
  expect_error(run(assumed_error = -.01), "assumed_error")
  expect_error(run(check_probability = 1), "check_probability")
  expect_error(run(max_nsim = 0), "max_nsim")
  expect_error(plan_effect_range(g, "method", c(1, 2), a, assumed_error = .03), "preview")
  expect_error(verify_effect_range(p), "screening")
  p$settings$seed <- 22L
  expect_error(screen_effect_range(p), "changed")
})

test_that("split verification reproduces the original streams and locks decisions", {
  g <- range_example()
  a <- data.frame(n_subj = c(16, 24), n_item = 12)
  run <- function(...) plan_effect_range(g, "method", c(6, 9), a,
    n_points = 2, nsim = 1, nsim_verify = 8, seed = 667, ...)
  preview <- run(stage = "preview", alpha = .03, max_error = .05)
  s <- screen_effect_range(preview)
  expect_identical(s$stage, "screen")
  expect_equal(nrow(s$verification), 0)
  expect_true(all(summary(s)$status == "retained"))
  expect_null(s$optimal)
  expect_equal(nrow(s$pareto), 0)
  expect_match(report_plan(s, FALSE), "48 fresh fits")
  expect_match(report_plan(s, FALSE), "budget cannot confirm")
  expect_true(all(summary(s, details = TRUE)$stage == "screen"))
  expect_error(screen_effect_range(s), "preview")
  expect_error(verify_effect_range(s, alpha = .04), "new screen")
  f <- tempfile()
  saveRDS(s, f)
  checked <- verify_effect_range(readRDS(f))
  combined <- run(alpha = .03, max_error = .05)
  expect_identical(checked$screen, s$screen)
  expect_identical(checked$verification, combined$verification)
  expect_identical(summary(checked), summary(combined))
  expect_identical(summary(checked, details = TRUE), summary(combined, details = TRUE))
  expect_true(all(summary(checked, details = TRUE)$stage == "verification"))
  expect_error(verify_effect_range(checked), "unverified")
  s$screen$status[1] <- "fail"
  expect_error(verify_effect_range(s), "changed")
  expect_error(summary(s, details = TRUE), "changed")
})

test_that("only explicit relevant levels allow confirmation", {
  g <- range_example()
  a <- data.frame(n_subj = 16, n_item = 12)
  run <- function(...) plan_effect_range(g, "method", c(2, 2), a, nsim = 1,
                                          nsim_verify = 2, ...)
  expect_message(s <- run(), "Screening only")
  expect_identical(s$stage, "screen")
  expect_error(verify_effect_range(s), "alpha")
  expect_error(verify_effect_range(s, alpha = .05), "max_error")
  expect_identical(verify_effect_range(s, alpha = .05, max_error = .05)$stage, "verified")
  eq <- run(goal = "equivalence", margin_pp = 5, equivalence_alpha = .04, max_error = .05)
  expect_identical(eq$stage, "verified")
  joint <- run(goal = "both", margin_pp = 5, alpha = .03, max_error = .05, stage = "screen")
  expect_error(verify_effect_range(joint), "equivalence_alpha")
  expect_error(verify_effect_range(joint, max_error = .06, equivalence_alpha = .04), "new screen")
  expect_equal(nrow(verify_effect_range(joint, equivalence_alpha = .04)$verification), 8)
})

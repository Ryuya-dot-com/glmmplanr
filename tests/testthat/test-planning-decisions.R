test_that("condition labels survive reordering and matrices cannot reverse a comparison", {
  p <- matrix(c(.60, .70, .40, .60), 2,
    dimnames = list(c("incidental", "instruction"), c("immediate", "delayed")))
  d <- design_crossed(list(learning = rownames(p), delay = colnames(p)))
  make <- function(x) calibrate_dgp(d, x, chance = 1/3, subj_sd = .8, item_sd = .6)
  expect_error(make(p), "vector")
  expect_error(make(array(as.numeric(p), c(2, 1, 2))), "vector")
  expect_error(cell_contrast_weights(d, "learning", p), "vector")
  expect_error(plan_control(stage = "target", contrast_weights = p), "vector")
  named <- c(incidental_immediate = .60, instruction_immediate = .70,
             incidental_delayed = .40, instruction_delayed = .60)
  g <- make(named)
  expect_equal(predict(g)[names(named)], named, tolerance = 1e-6)
  expect_equal(specify_target(g, "learning", "pp")$true_effect_target, 15, tolerance = 1e-6)
  expect_equal(predict(make(unname(named[d$cells$cell_name]))), predict(g))

  named["instruction_delayed"] <- .50
  g <- make(named)
  display <- function(sp) paste(cli::ansi_strip(cli::cli_fmt(print(sp))), collapse = " ")
  sp <- specify_target(g, "learning:delay", "pp")
  expect_equal(sp$true_effect_target, 0, tolerance = 1e-6)
  expect_gt(sp$true_beta, .50)
  text <- display(sp)
  expect_match(text, "Difference of differences")
  expect_match(text, "false positives")
  expect_match(text, "No random slopes")
  expect_match(text, "immediate +10.00 pp", fixed = TRUE)
  expect_match(text, "delayed +10.00 pp", fixed = TRUE)
  expect_match(display(specify_target(g, "learning:delay")), "logit coefficient")
  w <- c(incidental_immediate = -1, instruction_immediate = 1,
         incidental_delayed = 0, instruction_delayed = 0)
  other <- specify_target(g, "learning:delay", "pp",
                          control = plan_control(stage = "target", contrast_weights = w))
  expect_false(grepl("Difference of differences", display(other)))
})

test_that("the workload estimate respects null availability and the interval method", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(A = .55, B = .65), subj_sd = .6, item_sd = .4, slope_sd_ratio = .3)
  sp <- specify_target(g, "method", "pp", analysis_re = "intercept_only")
  expect_match(paste(cli::cli_fmt(print(sp)), collapse = " "), "omits those slopes")
  set.seed(209)
  rng <- .Random.seed
  expect_error(summary(sp, nsim = 0L), "planned count per condition")
  expect_error(summary(sp, nsim = 0), "fits no models")
  expect_identical(rng, .Random.seed)
  budget <- summary(sp, nsim = 500L, seconds_per_simulation = .125)
  expect_identical(rng, .Random.seed)
  expect_equal(budget$studies, 1000)
  expect_equal(budget$bootstrap_refits, 99000)
  expect_equal(budget$estimated_seconds, 125)
  expect_error(summary(sp, seconds_per_simulation = -1), "positive")
  expect_equal(summary(specify_target(g, "method"))$bootstrap_refits, 0)
  expect_equal(summary(specify_target(g, "method", "pp",
                                     prob_se_method = "joint_delta"))$bootstrap_refits, 0)
  absolute <- specify_target(g, "method", "pp", criterion = "ci_width", ci_width = 10,
    control = plan_control(stage = "target", contrast_weights = c(A = 1, B = 0)))
  expect_equal(summary(absolute, nsim = 5L)$studies, 5)
})

test_that("resuming a partial validation recovers the fixed run and rejects mixed evidence", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(A = .55, B = .65), subj_sd = .6, item_sd = .4)
  sp <- specify_target(g, "method", "pp", prob_se_method = "joint_delta")
  check <- function(path, seed = 917L, n = 26L) {
    validate_design_point(sp, 12, 8, nsim = n, seed = seed,
      limits = c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075),
      keep_estimates = TRUE, checkpoint = path)
  }
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  expected <- check(NULL)
  expect_identical(check(path), expected)
  last <- file.path(path, "planned", "block-26.rds")
  expect_true(file.remove(last))
  expect_identical(check(path), expected)
  expect_true(file.exists(last))
  expect_error(check(path, seed = 918L), "differ")
  expect_error(check(path, n = 27L), "differ")
  expect_error(validate_design_point(sp, 12, 8, data_fn = identity, checkpoint = path),
               "built-in")
  expect_true(file.copy(file.path(path, "null", "block-26.rds"), last, overwrite = TRUE))
  expect_error(check(path), "does not match")
})

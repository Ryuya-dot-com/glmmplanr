test_that("the population null cannot pass a power criterion in a planned synthesis", {
  skip_if_not_installed("metafor")
  d <- design_crossed(list(group = c("A", "B")))
  g <- calibrate_dgp(d, c(.5, .5), subj_sd = .6, item_sd = .4)
  sp <- specify_target(g, "group", power_min = .01, engine = "bayes_laplace",
                       analysis_re = "intercept_only")
  x <- evaluate_design(type = "meta", sp, data.frame(n_subj = c(12, 16, 20), n_item = 8),
                       nsim = 8L, seed = 112)
  expect_equal(x$summary$true_mean, c(0, 0), tolerance = 1e-10)
  expect_true(all(is.na(x$summary$decision_status)))
  x$summary$decision_status[1] <- "pass"
  expect_true(all(is.na(summary(x)$decision_status)))
  text <- report_plan(unclass(x), FALSE)
  expect_match(text, "no power decision at a zero population mean")
  expect_false(grepl("Decision: pass", text))
  expect_true("Type I error" %in% plot(x)$data$metric)

  # Even if every simulated interval misses zero, only width can pass at zero.
  draws <- data.frame(condition = "planned", n_usable = rep(3L, 40L),
                      lower = .2, upper = .4, failure = "")
  sp$ci_width <- .5
  sp$ci_assurance <- .8
  decide <- function(truth) summarize_meta_draws(draws, sp, truth, 3L)$decision_status
  for (criterion in c("power", "both", "joint")) {
    sp$criterion <- criterion
    expect_true(is.na(decide(0)))
    expect_identical(decide(.3), "pass")
  }
  sp$criterion <- "ci_width"
  expect_identical(decide(0), "pass")
})

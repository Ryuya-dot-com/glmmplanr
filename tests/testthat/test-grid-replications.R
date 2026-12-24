test_that("the task split changes neither streams nor the assembled point", {
  d <- design_crossed(list(method = c("A", "B")), attrition = .1)
  g <- calibrate_dgp(d, c(A = .55, B = .65), subj_sd = .8, item_sd = .5)
  spec <- specify_target(g, "method")
  grid <- data.frame(n_subj = 12L, n_item = 8L)
  bases <- allocate_stage_point_streams(622L, 1L, 1L, 1L)
  streams <- derive_rep_substreams(bases[[1L]], 7L, offset = 0L)
  jobs <- grid_tasks(grid, list(streams), 1L, 1:7, 1L, FALSE)
  worker <- grid_worker(spec, spec$engine, FALSE, spec$analysis_re, FALSE)
  parts <- lapply(jobs, worker)
  merged <- combine_grid_chunks(rev(parts), 7L)
  expect_error(combine_grid_chunks(parts[-1], 7L), "missing or duplicated")
  expect_error(combine_grid_chunks(c(parts[1], parts[-2]), 7L), "missing or duplicated")
  point <- evaluate_design_point(spec, 12L, 8L, 7L, stream_seeds = streams, keep_estimates = TRUE)
  est <- attr(point, "estimates")
  expect_identical(merged$record$est, est$estimate)
  expect_identical(merged$record$se, est$std_error)
  expect_identical(valid_replications(merged$record, spec$scale), est$valid)
  expect_equal(merged$patterns, unlist(point[pattern_columns]))
  expect_null(merged$record$red_est)
})

test_that("interim failures respect the valid-fit boundary and keep one full candidate", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(A = .55, B = .65), subj_sd = .8, item_sd = .5)
  sp <- specify_target(g, "method", control = plan_control(
    stage = "target", failure_policy = "conditional", min_valid_rate = .50))
  r <- list(nsim = 100L, est = rep(NA_real_, 100L), se = rep(NA_real_, 100L),
            conv = rep(FALSE, 100L), status = rep("engine_error", 100L))
  expect_false(curtail_grid_point(r, sp, 12L, 8L, 200L, sp$engine))
  sp$min_valid_rate <- .51
  expect_true(curtail_grid_point(r, sp, 12L, 8L, 200L, sp$engine))
  grid <- data.frame(n_subj = c(12L, 16L, 12L), n_item = c(8L, 8L, 12L))
  chunk <- list(indices = 1:100, record = r, patterns = empty_pattern_totals)
  parts <- rep(list(list(chunk)), 3L)
  expect_identical(grid_curtailment(parts, grid, sp, 100L, 200L, sp$engine),
                   c(TRUE, FALSE, TRUE))
})

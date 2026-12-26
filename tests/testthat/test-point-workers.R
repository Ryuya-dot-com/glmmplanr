test_that("worker counts and generators are checked before simulation", {
  d <- design_crossed(list(group = c("A","B")))
  g <- calibrate_dgp(d, c(A = .5, B = .6), subj_sd = .6, item_sd = .4)
  sp <- specify_target(g, "group")
  for (w in list(0, 1.5, NA_real_, c(1, 2), TRUE)) {
    expect_error(evaluate_design_point(sp, 12, 8, workers = w), "workers")
    expect_error(validate_design_point(sp, 12, 8, workers = w), "workers")
  }
  expect_error(validate_design_point(sp, 12, 8, data_fn = identity, workers = 2), "workers")
  expect_error(evaluate_design_point(sp, 12, 8, workers = 2, engine_use = "stan_hmc"), "workers")
  expect_equal(point_workers(2L, 1L, sp$engine, NULL), 1L)
})

test_that("parallel replications retain order, RNG and checkpoint boundaries", {
  skip_on_cran()
  d <- design_crossed(list(group = c("A", "B")), items_per_subject = 6L, attrition = .08)
  g <- calibrate_dgp(d, c(A = .5, B = .6), subj_sd = .6, item_sd = .4)
  sp <- specify_target(g, "group", "pp", control = plan_control(stage = "target", prob_boot = 5))
  run <- function(w, path = NULL, verbose = FALSE) validate_design_point(
    sp, 16L, 12L, nsim = 27L, seed = 1027L, checkpoint = path, workers = w,
    keep_estimates = TRUE, verbose = verbose)
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  set.seed(118L)
  before <- .Random.seed
  original <- run(1L)
  expect_identical(suppressMessages(run(2L, path, verbose = TRUE)), original)
  expect_true(file.remove(file.path(path, "planned", "block-26.rds")))
  expect_identical(run(1L, path), original)
  expect_identical(.Random.seed, before)
})

test_that("progress counts finished replications within a checkpoint block", {
  indices <- 26:50
  for (workers in 1:2) {
    finished <- reported <- completed <- integer()
    simulate <- function(i) {
      finished <<- c(finished, i)
      as.list(i)
    }
    update <- function(i) {
      completed <<- c(completed, max(finished))
      reported <<- c(reported, i)
    }
    rows <- point_progress_batches(indices, workers, simulate, update)
    expect_identical(rows, as.list(indices))
    expect_identical(finished, indices)
    expect_identical(reported, completed)
    expect_identical(reported[1], indices[workers])
    expect_true(all(diff(reported) > 0L))
    # The caller records 50 only once the block has been saved.
    expect_true(all(reported < 50L))
  }
})

test_that("a caller-owned worker pool cannot expand the requested concurrency", {
  waves <- list(1:7)
  bounded <- mirai_waves(waves, 7L, 2L, FALSE)
  expect_identical(unname(lengths(bounded)), c(2L, 2L, 2L, 1L))
  expect_identical(unlist(bounded, use.names = FALSE), 1:7)
  expect_identical(mirai_waves(waves, 7L, 2L, TRUE), waves)
})

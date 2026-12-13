test_that("isotonic fits respect feasible neighbours across gaps in the grid", {
  # The three observed cells of this L share a pooled mean of 1/3.
  project <- function(v, up) glmmplanr:::project_2d_monotone_grid(
    v, c(8, 10, 8), c(6, 6, 12), c(8, 10), c(6, 12), increasing = up
  )
  expect_equal(project(c(1, 0, 0), TRUE), rep(1/3, 3), tolerance = 1e-8)
  expect_equal(project(c(0, 1, 1), FALSE), rep(2/3, 3), tolerance = 1e-8)
  expect_equal(project(c(1, 2, 3), TRUE), c(1, 2, 3))

  # After a column projection, row order can still be violated.
  x <- glmmplanr:::project_2d_monotone_grid(
    c(2, 1, 0, 3, 0, 1, 1, 0, 2), rep(1:3, 3), rep(1:3, each = 3), 1:3, 1:3
  )
  expect_equal(x, c(rep(1, 8), 2), tolerance = 1e-8)
  expect_true(all(apply(matrix(x, 3), 1, function(row) all(diff(row) >= 0))))
})

test_that("GP search and top-up keep max_run exclusions for incomplete blocks", {
  d <- design_crossed(list(task = c("a", "b")), order_seed = 4, item_seed = 7,
                      items_per_subject = 6, max_run = 2)
  sp <- specify_target(calibrate_dgp(d, c(.45, .60), subj_sd = .45, item_sd = .35),
                       "task", "pp", prob_se_method = "joint_delta")
  p <- optimize_sample_size(
    sp, c(8, 20), c(6, 16), method = "surrogate_gp", workers = 1, nsim_final = 3,
    verbose = FALSE, seed = 20261119L,
    control = optimize_control(n_eval_init = 5, n_eval_adapt = 1, nsim_init = 3,
                               n_verify = 2, nsim_sensitivity = 0)
  )
  excluded <- p$search_meta$excluded_max_run
  s <- p$surface
  expect_equal(nrow(s) + nrow(excluded), 42L)
  expect_lt(nrow(s), length(unique(s$n_item)) * length(unique(s$n_subj)))
  expect_equal(p$search_meta$n_grid_total, nrow(s))
  expect_true(all(is.finite(s$pred_power) & is.finite(s$pred_ci_width)))
  for (by in list(s$n_subj, s$n_item)) {
    expect_true(all(unlist(lapply(split(s$pred_power, by), diff)) >= 0))
    expect_true(all(unlist(lapply(split(s$pred_ci_width, by), diff)) <= 0))
  }
  q <- topup_verification(p, nsim_extra = 2, verbose = FALSE)
  expect_equal(q$search_meta$topup_rounds, 1L)
  key <- function(x) paste(x$n_subj, x$n_item)
  expect_length(intersect(key(s), key(excluded)), 0L)
  expect_true(all(key(q$verified) %in% key(s)))
  expect_identical(q$search_meta$excluded_max_run, excluded)
})

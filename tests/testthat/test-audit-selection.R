test_that("adaptive verification fixes its Bonferroni family before the first decision", {
  d <- design_crossed(list(condition = c("a", "b")))
  g <- calibrate_dgp(d, c(a = .4, b = .6), subj_sd = .3, item_sd = .3)
  sp <- specify_target(g, "condition", power_min = .8)
  levels_used <- numeric()
  batch <- function(spec, grid_sub, nsim, engine_use, fast_stage, stage_label, ...) {
    if (!fast_stage) levels_used <<- c(levels_used, spec$mc_conf_level)
    k <- if (fast_stage) 98L else if (stage_label == "Verification") 88L else nsim
    rows <- lapply(seq_len(nrow(grid_sub)), function(i) {
      summarize_mc_metrics(as.numeric(seq_len(nsim) <= k), rep(.1, nsim),
        rep(.1, nsim), rep(.01, nsim), rep(NA, nsim), rep(TRUE, nsim),
        spec = spec, n_subj = grid_sub$n_subj[i], n_item = grid_sub$n_item[i],
        nsim = nsim, engine_use = engine_use)
    })
    list(summary = do.call(rbind, rows), raw = vector("list", length(rows)))
  }
  local_mocked_bindings(evaluate_grid_batch = batch, .package = "glmmplanr")
  search <- function(max_n, adjustment = "bonferroni", topup = 0L) {
    levels_used <<- numeric()
    optimize_sample_size(sp, c(8L, max_n), 8L, method = "surrogate_gp",
      nsim_final = 100L, verbose = FALSE, control = optimize_control(
        nsim_init = 100L, n_eval_init = 1L, n_eval_adapt = 0L, n_verify = 1L,
        mc_adjustment = adjustment, nsim_sensitivity = 0L, nsim_topup = topup))
  }

  # At 88/100 the 95% Wilson lower bound exceeds .80 but the 97.5% bound does not.
  expect_equal(search(10L, "none")$optimal$n_subj, 8L)
  small <- search(10L)
  expect_equal(levels_used, c(.975, .975))
  expect_equal(small$verified$decision_status, c("indeterminate", "pass"))
  expect_equal(small$optimal$n_subj, 10L)
  expect_equal(small$search_meta$mc_family_size, 2L)

  # The last reserved design is unnecessary once an alternative passes.
  plan <- search(16L)
  expect_equal(levels_used, c(.9875, .9875))
  expect_equal(plan$search_meta$n_stage2_decisions, 3L)
  expect_equal(plan$search_meta$mc_family_size, 4L)
  expect_match(report_plan(plan, FALSE), "up to 4 decisions [(]3 made[)]")
  more <- topup_verification(plan, nsim_extra = 100L, verbose = FALSE)
  expect_equal(more$search_meta$topup_mc_conf_level, 1 - .05 / (4 * 4))
  expect_equal(tail(levels_used, 1L), more$search_meta$topup_mc_conf_level)
  plan$search_meta$mc_family_size <- NULL
  expect_error(topup_verification(plan, nsim_extra = 100L, verbose = FALSE), "Bonferroni")
  expect_warning(switch_preference(plan, "fewer_items", verbose = FALSE), "saved decisions")

  planned <- search(16L, topup = 100L)
  expect_equal(levels_used, rep(1 - .05 / (2 * 4), 3L))
  expect_equal(planned$search_meta$mc_conf_level_effective, levels_used[1])
})

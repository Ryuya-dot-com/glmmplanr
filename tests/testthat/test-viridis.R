test_that("brighter viridis colours indicate higher rates and narrower intervals", {
  d <- design_crossed(list(method = c("a","b")))
  g <- calibrate_dgp(d, c(.60,.70), 1/3, .7, .4)
  sp <- specify_target(g, "method", "pp", "both", ci_width = 16, prob_se_method = "joint_delta")
  plan <- optimize_sample_size(sp, c(24,26), c(12,14), method = "grid",
    nsim_final = 4, workers = 1L, verbose = FALSE,
    control = optimize_control(nsim_init = 4, nsim_sensitivity = 0L))
  for (m in c("power", "aipe_prob", "ci_width", "prob_ci_width_pp")) {
    width <- m %in% c("ci_width", "prob_ci_width_pp")
    fig <- plot(plan, type = "contour", metric = m)
    palette <- fig$scales$get_scales("fill")$palette
    ends <- c("#440154", "#FDE725")
    expect_equal(toupper(substr(palette(c(0,1)), 1, 7)), if (width) rev(ends) else ends)
    if (requireNamespace("plotly", quietly = TRUE)) {
      p <- plot(plan, type = "surface3d", metric = m)
      surface <- plotly::plotly_build(p)$x$data[[1]]
      expect_equal(surface$colorscale, "Viridis")
      expect_identical(surface$reversescale, width)
    }
  }
})

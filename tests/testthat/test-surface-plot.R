test_that("surface coordinates, simulation labels and target level agree", {
  skip_if_not_installed("plotly")
  d <- design_crossed(list(mode = c("a", "b")))
  g <- calibrate_dgp(d, c(.6, .7), subj_sd = .8, item_sd = .6)
  sp <- specify_target(g, "mode", "pp", prob_se_method = "joint_delta")
  plan <- optimize_sample_size(sp, c(16,20), c(8,10), method = "grid",
    nsim_final = 4L, workers = 1L, verbose = FALSE,
    control = plan_control(stage = "search", nsim_init = 4L, nsim_sensitivity = 0L))
  # A tilted plane gives a known crossing even when rows are shuffled.
  s <- plan$surface[rev(seq_len(nrow(plan$surface))),]
  s$pred_power <- .66 + .04*(s$n_subj-16) + .02*(s$n_item-8)
  plan$surface <- s
  plan$feasible <- FALSE
  plan$verified <- plan$verified[1,,drop=FALSE]
  plan$verified$power <- .7525
  plan$evaluated <- plan$evaluated[1:2,,drop=FALSE]
  build <- function(x) plotly::plotly_build(plot(x, type = "surface3d"))$x
  out <- build(plan)
  z <- out$data[[1]]
  idx <- cbind(match(s$n_item, z$y), match(s$n_subj, z$x))
  expect_equal(as.numeric(z$z[idx]), s$pred_power)
  labels <- sprintf("Participants %d<br>Items %d<br>", s$n_subj, s$n_item)
  expect_true(all(startsWith(z$text[idx], labels)))
  expect_true(any(grepl("Verification estimate 75.25%", z$text, fixed = TRUE)))
  expect_true(any(grepl("Prediction only", z$text, fixed = TRUE)))
  expect_true(z$contours$x$show && z$contours$y$show)
  expect_equal(z$contours$x$size, 2)
  expect_false(z$connectgaps)
  line <- out$data[[2]]
  expect_equal(line$mode, "lines")
  expect_true(all(line$z == .80))
  expect_equal(as.numeric(.66 + .04*(line$x-16) + .02*(line$y-8)), rep(.8,length(line$x)))
  plan$surface$pred_power <- .95
  expect_length(build(plan)$data, 1L)
  plan$surface$n_subj[plan$surface$n_subj==20] <- 24L
  expect_false(build(plan)$data[[1]]$contours$x$show)
})

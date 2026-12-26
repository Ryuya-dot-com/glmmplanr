test_that("distinct contrasts cannot silently share a coefficient name", {
  factors <- list(task = letters[1:12], task1 = c("A", "B"))
  for (order in list(1:2, 2:1)) {
    expect_error(design_crossed(factors[order]), "Duplicate coefficient name .*task11")
  }

  names(factors)[2] <- "group"
  d <- design_crossed(factors)
  calibrate <- function(des) calibrate_dgp(des, rep(c(.55, .65), 12),
    subj_sd = .6, item_sd = .6, slope_sd_ratio = 0)
  g <- calibrate(d)
  s <- specify_target(g, "term=group", "pp")
  expect_equal(s$true_effect_target, 10, tolerance = 1e-7)

  # Older designs could store two different coefficients under task11.
  colnames(d$X_cells)[colnames(d$X_cells) == "group1"] <- "task11"
  g$design <- d
  s$dgp <- g
  expect_error(calibrate(d), "Duplicate coefficient name")
  expect_error(cell_contrast_weights(d, "column=task11"), "Duplicate coefficient name")
  expect_error(specify_target(g, "term=group"), "Duplicate coefficient name")
  expect_error(synthesis_effect(s), "Duplicate coefficient name")
})

test_that("a repeated factor cannot inflate the required allocation multiple", {
  factors <- list(group = c("A", "B"))
  twice <- c("group", "group")
  expect_error(design_crossed(factors, between_subj = twice), "only once")
  expect_error(design_crossed(factors, between_item = twice), "only once")
  expect_equal(design_crossed(factors, between_subj = "group")$k_subj, 2)
  expect_equal(design_crossed(factors, between_item = "group")$k_item, 2)
})

test_that("prediction and simulation use the original assignment of trial positions", {
  d <- design_crossed(list(method = c("A", "B")), allocation = "crossed")
  g <- calibrate_dgp(d, c(.55, .65), subj_sd = 0, item_sd = 0, chance = 1/3,
    trial_process = trial_process(linear = -.5, position = "absolute"))
  s <- generate_design_schedule(d, 4, 4)
  contrast <- function(s) predict(g, weights = c(A = -1, B = 1), schedule = s)
  original <- contrast(s)
  expect_lt(original, 0)
  s$trials <- s$trials[rev(seq_len(nrow(s$trials))), ]
  expect_equal(contrast(s), original)
  s$trials$trial_position <- 9L - s$trials$trial_position
  expect_error(contrast(s), "assignments changed")
  expect_error(simulate(g, schedule = s, seed = 100), "assignments changed")
})

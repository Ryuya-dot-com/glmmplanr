test_that("identical totals can hide different participant-item repetitions", {
  f <- list(method = c("A","B"), time = c("pre","post"))
  for (k in c(12L, 24L)) {
    d <- design_crossed(f, "crossed", between_item = if (k == 24L) "method")
    count <- summary(d, allocations = data.frame(n_subj = 61, n_item = k))
    s <- generate_design_schedule(d, 61, k)
    expect_s3_class(s, "glmmplanr_schedule")
    a <- summary(s)
    expect_equal(a$scheduled, 2928)
    expect_equal(a$items_per_subject, k)
    expect_equal(a$trials_per_pair, 48 / k)
    expect_equal(a$trials_per_subject, 48)
    shared <- intersect(names(a), names(count))
    expect_equal(a[shared], count[shared])
    expect_equal(a$min_people_per_item, 61)
    expect_equal(a$item_sets, 1)
    expect_match(paste(capture.output(print(s)), collapse = " "), "distinct items")
  }
})

test_that("exposure counts distinct people including unused items without resampling", {
  d <- design_crossed(list(time = c("pre","post")), "crossed",
                      items_per_subject = 4, item_seed = 5, order_seed = 72)
  s <- generate_design_schedule(d, 4, 20, diagnostics = TRUE)
  set.seed(753)
  before <- .Random.seed
  x <- summary(s)
  expect_identical(before, .Random.seed)
  seen <- with(s$trials, table(subj, item) > 0)
  expect_equal(x$min_people_per_item, 0)
  expect_equal(x$max_people_per_item, max(colSums(seen)))
  expect_equal(x$item_sets, nrow(unique(seen, MARGIN = 1)))
  expect_equal(x$trials_per_subject, 8)
  s$trials <- s$trials[rev(seq_len(nrow(s$trials))), ]
  expect_identical(summary(s), x)
  s$trials$item_id[1] <- 999L
  expect_error(summary(s), "changed")
  capped <- design_crossed(list(), order_seed = 1, max_run = 2)
  counts <- summary(capped, allocations = data.frame(n_subj = 4, n_item = 6))
  expect_match(counts$order_check, "pending")
  expect_error(generate_design_schedule(capped, 4, 6), "infeasible")
})

test_that("printing identifies the intended comparison, interval and denominator", {
  p <- c(A_now = .45, A_week = .52, B_now = .71, B_week = .60)
  w <- c(B_week = 1, A_now = 0, A_week = -1, B_now = 0)
  show <- function(x) gsub("\\s+", " ", paste(cli::ansi_strip(cli::cli_fmt(print(x))), collapse = " "))
  for (code in c("sum", "treatment")) {
    d <- design_crossed(list(method = c("A","B"), time = c("now","week")), contrast = code)
    g <- calibrate_dgp(d, p, subj_sd = .6, item_sd = .4, slope_sd_ratio = 0)
    make <- function(weights = NULL) specify_target(g, "method", "pp", ci_width = 12,
      minimum = c(precision = .9), alpha = .1, control = plan_control(stage = "target",
        contrast_weights = weights, prob_boot = 27, failure_policy = "conditional"))
    expected <- if (code == "sum") 17 else 26
    expect_equal(make()$true_effect_target, expected, tolerance = 1e-6)
    expect_match(show(make()), if (code == "sum") "mean(B_now, B_week)" else "B_now minus A_now",
                 fixed = TRUE)
    text <- show(make(w))
    for (piece in c("B_week minus A_week", "+8.00 pp", "Study interval: 90%",
                    "Full width <= 12 pp", "at least 90%", "27 refits", "valid fits only"))
      expect_match(text, piece, fixed = TRUE)
    expect_match(show(make(-w)), "A_week minus B_week", fixed = TRUE)
    expect_match(show(make(w * 2)), "Cell weights:", fixed = TRUE)
    expect_false(grepl("Comparison:", show(specify_target(g, "method", "logit")), fixed = TRUE))
  }
})

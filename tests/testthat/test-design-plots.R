test_that("direct plots preserve counts, uncertainty, ordering and saved plans", {
  d <- data.frame(design_id = c("tiny", "larger"), n_reference = c(4, 24),
    n_comparison = c(4, 32), words_a = 2, words_b = c(2, 10))
  x <- evaluate_fixed_word_design(d, nsim = 4)
  original <- serialize(x, NULL)
  p <- plot(unserialize(original))
  expect_s3_class(p, "ggplot")
  expect_null(p$labels$title)
  expect_identical(plot(x, show_annotations = TRUE)$data, p$data)
  expect_equal(p$data$counts[1:5], c(rep("0/4", 4), "0 eligible"))
  for (condition in c("planned", "null")) {
    s <- x$summary[x$summary$condition == condition, ]
    g <- plot(x, condition)
    keys <- if (condition == "planned") c("availability", "detection", "width_attainment",
      "joint_attainment", "coverage") else c("availability", "detection", "coverage")
    for (i in seq_len(nrow(s))) {
      z <- g$data[g$data$candidate == levels(g$data$candidate)[i], ]
      expect_equal(z$rate, unlist(s[i, keys], use.names = FALSE))
      expect_equal(z$lo, unlist(s[i, paste0(keys, "_lo")], use.names = FALSE))
      expect_equal(z$hi, unlist(s[i, paste0(keys, "_hi")], use.names = FALSE))
      expect_equal(z$denominator, c(rep(s$attempted[i], length(keys) - 1L), s$valid[i]))
    }
    axis <- ggplot2::ggplot_build(g)$layout$panel_params[[1]]$y
    expect_equal(rev(axis$get_labels()), head(g$data$metric, length(keys)))
  }
  expect_identical(serialize(x, NULL), original)
  expect_error(plot(x, condition = "unknown"), "arg")
  expect_error(plot(x, show_annotations = NA), "show_annotations")
})

test_that("synthesis plots compare saved candidates with their own eligibility rules", {
  sp <- structure(list(failure_policy = "effective", min_valid_rate = .8, alpha = .1,
    power_min = .8, ci_assurance = .8, mc_conf_level = .9, criterion = "rope",
    ci_width = 1, rope = c(-.1, .1), has_null_target = TRUE, scale = "logit"), class = "glmmplanr_spec")
  d <- data.frame(condition = "planned", n_usable = c(2L, 1L), lower = c(.2, NA),
    upper = c(.6, NA), failure = c("", "too few usable studies"))
  make_plan <- function(sp, d) {
    s <- summarize_meta_draws(d, sp, .4, 2L)
    if (sp$has_null_target) {
      d$condition <- "null"
      s <- rbind(s, summarize_meta_draws(d, sp, 0, 2L))
    }
    list(summary = s, spec = sp, replications = d, tau = 0, min_studies = 2L,
         studies = data.frame(n_subj = c(16L, 24L), scheduled_trials = c(48L, 72L)))
  }
  legacy <- make_plan(sp, d)
  current <- structure(legacy, class = c("glmmplanr_meta_design", "list"))
  sp$failure_policy <- "conditional"
  sp$mc_conf_level <- .95
  conditional <- make_plan(sp, d)
  candidates <- list(effective = legacy, conditional = conditional)
  p <- plot_meta_designs(candidates)
  compare <- list(conditional = conditional)
  expect_identical(plot(current, label = "effective", compare = compare)$data, p$data)
  expect_identical(plot(current, "null", label = "effective", compare = compare)$data,
                   plot_meta_designs(candidates, "null")$data)
  expect_error(plot(current, label = "conditional", compare = compare), "named list")
  expect_error(plot(current, compare = unname(compare)), "named list")
  expect_error(plot(current, compar = compare), "compare")
  expect_match(p$labels$x, "Wilson")
  expect_true(any(grepl("90% MC", levels(p$data$candidate))))
  expect_true(any(grepl("95% MC", levels(p$data$candidate))))
  z <- p$data[p$data$metric == "Detection", ]
  expect_equal(z$counts, c("1/2", "1/1"))
  expect_equal(z$rate, c(.5, 1))
  expect_equal(z$lo, c(legacy$summary$detection_lo[1], conditional$summary$detection_lo[1]))
  a <- p$data[p$data$metric == "Usable interval", ]
  expect_equal(a$counts, c("1/2", "1/2"))
  expect_equal(a$lo[1], unname(wilson_mc_ci(1, 2, .9)[1]))
  expect_true(any(p$data$metric == "Outside [-0.1, 0.1] logit units"))
  expect_equal(plot(current)$data, plot_meta_designs(legacy)$data)
  expect_equal(plot_meta_designs(candidates, "null")$data$metric,
    rep(c("Usable interval", "Type I error", "Coverage of 90% CI"), 2))
  d$failure[] <- "too few usable studies"
  all_failed <- plot_meta_designs(make_plan(sp, d))$data
  expect_equal(all_failed$counts[1:2], c("0/2", "0 eligible"))
  expect_true(is.na(all_failed$rate[2]))
  sp$has_null_target <- FALSE
  sp$ci_width <- NULL
  sp$criterion <- "ci_width"
  absent <- make_plan(sp, d)
  expect_equal(plot_meta_designs(absent)$data$metric, c("Usable interval", "Coverage of 90% CI"))
  n <- plot_meta_designs(list(A = current, B = absent), "null")$data
  expect_equal(tail(n$missing, 1), "No zero-effect null")
  expect_true(is.na(tail(n$rate, 1)))
  expect_error(plot_meta_designs(list(current, legacy)), "named list")
  expect_error(plot_meta_designs(list(A = current, A = legacy)), "named list")
  expect_error(plot_meta_designs(list(other = 1)), "meta-analysis plan")
})

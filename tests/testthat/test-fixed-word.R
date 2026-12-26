test_that("the arm estimator reproduces the exact two-word boundary and interior moments", {
  patterns <- cbind(c(0, 1, 0, 1), c(0, 0, 1, 1))
  for (n in 4:5) {
    counts <- as.matrix(expand.grid(rep(list(0:n), 3L)))
    counts <- cbind(counts, n - rowSums(counts))
    counts <- counts[counts[, 4] >= 0, , drop = FALSE]
    interior <- apply(counts > 0, 1, all) & counts[, 1]*counts[, 4] > counts[, 2]*counts[, 3]
    fits <- apply(counts, 1, function(a) {
      y <- patterns[rep(1:4, a), , drop = FALSE]
      fixed_word_arm(y)
    })
    expect_equal(sum(interior), if (n == 4L) 0L else 2L)
    status <- vapply(fits, "[[", "", "status")
    expect_equal(unname(status == "ok"), unname(interior))
    # Both concordant cells must occur. This excludes constant items.
    nested <- counts[, 1] > 0 & counts[, 4] > 0 & (counts[, 2] == 0 | counts[, 3] == 0)
    expect_equal(unname(status == "unbounded learner variance"), unname(nested))
    expect_true(all(vapply(fits[nested], function(f) is.na(f$mean) && is.na(f$variance), TRUE)))
    for (i in which(interior)) {
      scores <- rep(rowMeans(patterns), counts[i, ])
      expect_lt(abs(fits[[i]]$mean - mean(scores)), 1e-5)
      expect_lt(abs(fits[[i]]$variance - mean((scores - mean(scores))^2)/n), 1e-5)
    }
  }
})

test_that("unpaired observations can support a finite SD despite nested paired responses", {
  # Among the five complete pairs, only 01 is absent. The six single
  # responses favor the opposite difficulty order.
  tr <- data.frame(subj_id = c(1:5, 1:5, 6:11), item_id = c(rep(1:2, each = 5), rep(1:2, each = 3)),
                   y = c(0, 0, 1, 1, 1, 0, 0, 0, 1, 1, rep(0:1, each = 3)))
  fit <- fit_rasch_fixed_mml(tr, 11L, 2L, c(TRUE, TRUE))
  expect_true(is.na(fit$error))
  expect_true(is.finite(fit$person_var) && fit$person_var > 0)
})

test_that("the public direct plan preserves the bank, random stream, and handoff", {
  d <- data.frame(design_id = c("short", "long"), n_reference = 26, n_comparison = 34,
                  words_a = c(0, 8), words_b = 4)
  bank <- c(anchor = 1, apple = .2, pear = -.4, orange = -.8)
  d$b_difficulty <- list(bank, bank)
  set.seed(45)
  old <- .Random.seed
  x <- evaluate_fixed_word_design(d, c(paired = .65, gap = .45), nsim = 12, width_pp = 30)
  expect_identical(.Random.seed, old)
  expect_identical(x$banks, list(short = bank, long = bank))
  expect_equal(x$designs$total_responses, c(240, 720))
  expect_equal(x$designs$b_responses, c(240, 240))
  reps <- split(x$replications, x$replications$design_id)
  expect_equal(as.list(reps$short[-1]), as.list(reps$long[-1]))
  expect_equal(x$summary$truth_pp, c(-20, 0, -20, 0))
  expect_true(any(x$summary$valid > 0))
  for (i in seq_len(nrow(x$summary))) {
    s <- x$summary[i, ]
    r <- subset(x$replications, design_id == s$design_id & condition == s$condition)
    ok <- r$reference_status == "ok" & r$comparison_status == "ok"
    hits <- r$lower_pp[ok] > 0 | r$upper_pp[ok] < 0
    narrow <- r$upper_pp[ok] - r$lower_pp[ok] <= 30
    covered <- r$lower_pp[ok] <= s$truth_pp & r$upper_pp[ok] >= s$truth_pp
    expect_identical(is.finite(r$se_pp), ok)
    expect_equal(unlist(s[c("attempted","valid","detected","within_width","detected_within_width","covered")],
                        use.names = FALSE),
                 c(12, sum(ok), sum(hits), sum(narrow), sum(hits & narrow), sum(covered)))
    expect_equal(s$detection, sum(hits)/12)
    expect_equal(s$coverage, mean(covered))
    expect_equal(s$covering_yield, sum(covered)/12)
  }
  f <- tempfile()
  on.exit(unlink(f))
  saveRDS(x, f)
  y <- readRDS(f)
  expect_identical(report_plan(y, FALSE), report_plan(x, FALSE))
  expect_match(report_plan(y, FALSE), "Type I error")
  h <- synthesis_effect(y)
  expect_identical(h$banks, x$banks)
  expect_identical(h$handoff$comparison, rep("gap minus paired", 2))
  expect_equal(h$handoff$assumed_value, c(-20, -20))
  expect_identical(h$handoff$yi, rep(NA_real_, 2))
  expect_identical(h$handoff$sei, rep(NA_real_, 2))
})

test_that("one-word and zero-effect cases use the stated denominators and targets", {
  d <- data.frame(n_reference = 12, n_comparison = 15, words_a = 3, words_b = c(1, 4))
  x <- evaluate_fixed_word_design(d, c(.4, .4), learner_sd = 0, nsim = 3)
  r <- x$replications
  a <- r[r$design_id == "1", ]
  expect_true(all(a$reference_status == "unidentifiable learner variance"))
  expect_true(all(is.na(a$estimate_pp)))
  expect_true(all(is.na(x$summary$coverage[1:2])))
  expect_equal(x$summary$detection[1:2], c(0, 0))
  expect_match(report_plan(x, FALSE), "not estimable")
  expect_equal(as.list(r[r$condition == "planned", -3]), as.list(r[r$condition == "null", -3]))
  b <- c(-1, -.1, .4, 2)
  for (sd in c(0, .9)) {
    a <- fixed_word_intercept(.39, b, sd)
    p <- vapply(b, function(word) integrate(function(z) dnorm(z)*plogis(a + sd*z - word),
                                             -Inf, Inf, rel.tol = 1e-9)$value, numeric(1))
    expect_equal(mean(p), .39, tolerance = 1e-8)
    expect_true(all(diff(p) < 0))
  }
})

test_that("invalid counts, banks, probabilities and candidate identities fail early", {
  d <- data.frame(n_reference = 4, n_comparison = 5, words_a = 0, words_b = 2)
  expect_error(evaluate_fixed_word_design(d[-2]), "n_comparison")
  expect_error(evaluate_fixed_word_design(transform(d, n_reference = 1)), "at least")
  expect_error(evaluate_fixed_word_design(transform(d, words_b = 1.4)), "integer")
  expect_error(evaluate_fixed_word_design(transform(rbind(d, d), design_id = "same")), "design_id")
  d$b_difficulty <- list(c(word = 0, word = .3))
  expect_error(evaluate_fixed_word_design(d), "word names")
  d$b_difficulty <- list(NA_real_)
  expect_error(evaluate_fixed_word_design(d), "one finite difficulty")
  expect_error(evaluate_fixed_word_design(d, c(1, .5)), "probabilities")
  expect_error(evaluate_fixed_word_design(d, c(a = .2, a = .5)), "method names")
  expect_error(evaluate_fixed_word_design(d, width_pp = 0), "positive")
})

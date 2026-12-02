test_that("existing plans describe the exact contrast and preserve the planning assumption", {
  des <- design_crossed(list(teaching = c("usual", "new"), test = c("now", "later")))
  dgp <- calibrate_dgp(des, c(.4, .45, .5, .6), subj_sd = .4, item_sd = .3)
  nm <- des$cells$cell_name
  w <- setNames(c(-1, 0, 1, 0), nm)
  pp <- specify_target(dgp, "teaching", scale = "pp", control = target_control(contrast_weights = w))
  x <- synthesis_effect(pp)
  expect_equal(x$weights, w)
  expect_equal(x$assumed_value, 10, tolerance = 1e-6)
  expect_equal(x$unit, "percentage points")
  expect_match(x$text, "observed estimate and its sampling SE")
  b <- specify_target(dgp, "teaching:test", control = target_control(contrast_weights = w))
  e <- synthesis_effect(b)
  expect_equal(unname(sum(e$weights * dgp$mu_cells)), e$assumed_value)
  expect_false(isTRUE(all.equal(w, e$weights)))
  legacy <- structure(list(spec = pp, optimal = data.frame()), class = "glmmplanr_result")
  expect_equal(synthesis_effect(unserialize(serialize(legacy, NULL))), x)
})

test_that("guessing-adjusted and ordinary-logit coefficients are distinguished", {
  des <- design_crossed(list(condition = c("A", "B")))
  g <- calibrate_dgp(des, c(.52, .68), chance = 1/3, subj_sd = .4, item_sd = .3)
  matched <- synthesis_effect(specify_target(g, "condition"))
  changed <- synthesis_effect(specify_target(g, "condition", control = target_control(analysis_link = "logit")))
  expect_equal(matched$assumed_value, matched$generating_value)
  expect_equal(changed$generating_value, matched$generating_value)
  expect_true(is.na(changed$assumed_value))
  expect_equal(changed$analysis_chance, 0)
})

test_that("population probability truth and null integrate study heterogeneity", {
  des <- design_crossed(list(teaching = c("A", "B")), contrast = "treatment")
  dgp <- calibrate_dgp(des, c(.2, .35), subj_sd = .6, item_sd = .4)
  spec <- specify_target(dgp, "teaching", scale = "pp")
  tau <- .8
  independent_mean <- function(beta) {
    eta <- drop(des$X_cells %*% beta)
    sds <- sqrt(.6^2 + .4^2 + (des$X_cells[, spec$effect_col] * tau)^2)
    probs <- vapply(seq_along(eta), function(i) stats::integrate(function(z)
      stats::plogis(eta[i] + z * sds[i]) * stats::dnorm(z), -Inf, Inf)$value, numeric(1))
    sum(spec$contrast_weights * probs) * 100
  }
  m <- meta_effect_mean(spec, dgp$beta, tau)
  expect_equal(m, independent_mean(dgp$beta), tolerance = 1e-6)
  expect_gt(abs(m - spec$true_effect_target), .1)
  expect_equal(independent_mean(meta_null_center(spec, tau)), 0, tolerance = 1e-6)
})

test_that("a pooled interval matches the analytic equal-SE Knapp-Hartung result", {
  skip_if_not_installed("metafor")
  y <- c(.22, -.1, .56, .31, NA)
  r <- pool_meta_estimates(y, rep(.12, 5), 4L, .05)
  z <- y[1:4]
  half <- qt(.975, 3) * sd(z) / 2
  expect_equal(unlist(r[c("estimate","lower","upper")], use.names = FALSE),
    mean(z) + c(0, -half, half), tolerance = 1e-7)
  expect_equal(r$n_usable, 4)
  expect_match(pool_meta_estimates(y, rep(.12, 5), 5L, .05)$failure, "too few")
})

test_that("independent-study fits replay against a direct lme4 and metafor analysis", {
  skip_if_not_installed("metafor")
  d <- design_crossed(list(condition = c("A", "B")), allocation = "latin_square")
  g <- calibrate_dgp(d, c(.44,.57), subj_sd = .8, item_sd = .6)
  sp <- specify_target(g, "condition", engine = "lme4", analysis_re = "intercept_only")
  studies <- data.frame(n_subj = c(30L,32L,34L), n_item = c(12L,16L,16L))
  tau <- .25
  r <- evaluate_meta_design(sp, studies, tau, nsim = 1L, seed = 81L)
  base <- parallel::nextRNGStream(with_rng_stream(81L, .Random.seed, kind = "L'Ecuyer-CMRG"))
  ref <- with_rng_stream(parallel::nextRNGSubStream(base), {
    shifts <- rnorm(3, sd = tau)
    pairs <- vapply(seq_len(3L), function(i) {
      gg <- g
      gg$beta[sp$effect_col] <- g$beta[sp$effect_col] + shifts[i]
      gg$mu_cells[] <- drop(d$X_cells %*% gg$beta)
      trials <- simulate_dgp_data(gg, n_subj = studies$n_subj[i], n_item = studies$n_item[i])
      trials$x <- d$X_cells[trials$cell_id, sp$effect_col]
      fit <- lme4::glmer(y ~ x + (1 | subj) + (1 | item), data = trials, family = binomial(),
                         control = lme4::glmerControl(optimizer = "bobyqa"))
      c(lme4::fixef(fit)[["x"]], sqrt(as.matrix(vcov(fit))["x","x"]))
    }, numeric(2))
    metafor::rma.uni(yi = pairs[1, ], sei = pairs[2, ], method = "REML", test = "knha")
  })
  got <- r$replications[1, c("estimate","lower","upper")]
  expect_equal(unlist(got, use.names = FALSE), c(as.numeric(ref$b), ref$ci.lb, ref$ci.ub), tolerance = 1e-4)
})

test_that("unequal study sizes and partial presentation reproduce across target units", {
  skip_if_not_installed("metafor")
  d <- design_crossed(list(condition = c("A", "B")), allocation = "latin_square")
  g <- calibrate_dgp(d, c(.4, .55), subj_sd = .5, item_sd = .3)
  studies <- data.frame(n_subj = c(20, 24, 26), n_item = c(10, 12, 14),
                       items_per_subject = c(NA, 8, 10))
  run <- function(unit) {
    s <- specify_target(g, "condition", scale = unit, prob_se_method = "joint_delta")
    evaluate_meta_design(s, studies, tau = .2, nsim = 2L)
  }
  set.seed(554)
  before <- .Random.seed
  a <- run("prob")
  b <- run("pp")
  expect_identical(.Random.seed, before)
  expect_equal(a$studies$scheduled_trials, c(200, 192, 260))
  expect_equal(a$replications$estimate * 100, b$replications$estimate, tolerance = 1e-5)
  expect_equal(a$replications$lower * 100, b$replications$lower, tolerance = 1e-5)
  expect_equal(a$summary$detection, b$summary$detection)
  expect_equal(b$summary$true_mean[2], 0, tolerance = 1e-8)
  expect_error(evaluate_meta_design(a$spec, studies, tau = -1), "nonnegative")
  expect_error(evaluate_meta_design(a$spec, studies[1, ]), "two rows")
  expect_error(evaluate_meta_design(a$spec, studies, min_studies = 4), "exceeds")
})

test_that("failed meta-analyses remain in the effective denominator", {
  sp <- list(failure_policy = "effective", min_valid_rate = .9, alpha = .05,
    power_min = .8, ci_assurance = .8, mc_conf_level = .95, criterion = "joint",
    ci_width = 1, rope = c(-.1,.1), has_null_target = TRUE, scale = "logit")
  d <- data.frame(condition = "planned", n_usable = c(2L,1L), lower = c(.2, NA),
    upper = c(.6, NA), failure = c("", "too few usable studies"))
  r <- summarize_meta_draws(d, sp, .4, 2L)
  expect_equal(c(r$detection, r$joint_attainment, r$coverage), c(.5, .5, 1))
  expect_equal(r$failed_study_fits, 1)
  sp$failure_policy <- "conditional"
  r <- summarize_meta_draws(d, sp, .4, 2L)
  expect_equal(c(r$detection, r$joint_attainment, r$attainment_denominator), c(1,1,1))
  expect_equal(r$decision_status, "fail")
})

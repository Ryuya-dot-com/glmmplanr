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
  expect_match(x$text, "Multiply both by 100 when converting from probability units", fixed = TRUE)
  expect_match(x$text, "weighted sum of estimated cell probabilities and its sampling SE", fixed = TRUE)
  prob <- synthesis_effect(specify_target(dgp, "teaching", scale = "prob",
    control = target_control(contrast_weights = w)))
  expect_match(prob$text, "its sampling SE in probability units", fixed = TRUE)
  expect_equal(x$assumed_value, 100 * prob$assumed_value)
  expect_warning(
    b <- specify_target(dgp, "teaching:test", control = target_control(contrast_weights = w)),
    "conditional coefficient"
  )
  e <- synthesis_effect(b)
  expect_equal(unname(e$weights), c(1, -1, -1, 1))
  expect_match(e$text, "teaching1 (usual = -0.5, new = 0.5), test1 (now = -0.5, later = 0.5)", fixed = TRUE)
  expect_match(e$text, paste("report the fitted coefficient", b$effect_col, "and its sampling SE directly"), fixed = TRUE)
  expect_equal(unname(sum(e$weights * dgp$mu_cells)), e$assumed_value)
  expect_false(isTRUE(all.equal(w, e$weights)))
  legacy <- structure(list(spec = pp, optimal = data.frame()), class = "glmmplanr_result")
  expect_equal(synthesis_effect(unserialize(serialize(legacy, NULL))), x)
})

test_that("protocol and observed-data columns survive serialization and bind across studies", {
  d <- design_crossed(list(teaching = c("usual", "new")))
  g <- calibrate_dgp(d, c(.4, .55), subj_sd = .5, item_sd = .3)
  bare <- specify_target(g, "teaching", scale = "pp")
  bare$reporting <- NULL  # earlier serialized specifications
  protocol <- list(effect_id = "day-7", outcome = "meaning recognition",
    timepoint = "one week", analysis_set = "timeouts scored zero",
    related_effects = "same learners as day 1")
  spec <- specify_target(g, "teaching", scale = "pp", reporting = protocol)
  e <- synthesis_effect(unserialize(serialize(spec, NULL)))
  rows <- rbind(synthesis_effect(bare)$handoff, e$handoff)
  expect_identical(rows$effect_id, c(NA_character_, "day-7"))
  expect_equal(unname(rows$assumed_value), c(15, 15), tolerance = 1e-6)
  expect_identical(rows$yi, rep(NA_real_, 2))
  expect_identical(rows$sei, rep(NA_real_, 2))
  expect_equal(rows$planned_ci_level, c(.95, .95))
  expect_equal(rows$unit, rep("percentage points", 2))
  expect_match(e$statement, "one week")
  expect_match(e$text, "timeouts scored zero")
  expect_true(is.na(rows$learners[2]))
  expect_error(specify_target(g, "teaching", reporting = list(outcomme = "test")), "names")
  expect_error(specify_target(g, "teaching", reporting = list(outcome = NA_character_)), "nonempty")
  expect_error(specify_target(g, "teaching", reporting = list(role = "a", role = "b")), "uniquely")
})

test_that("predictor coding is distinguished from the signed effect and its scale", {
  for (scheme in c("sum", "treatment", "helmert")) {
    des <- design_crossed(list(teaching = c("new", "usual")), contrast = scheme)
    g <- calibrate_dgp(des, c(new = .6, usual = .4), subj_sd = .4, item_sd = .3)
    e <- synthesis_effect(specify_target(g, "teaching"))
    expected <- if (scheme == "treatment") c(0, 1) else c(-.5, .5)
    expect_equal(e$level_codes$teaching[, 1], setNames(expected, c("new", "usual")))
    expect_equal(e$weights, c(new = -1, usual = 1))
    expect_lt(e$assumed_value, 0)
    expect_match(e$text, sprintf("new = %g, usual = %g", expected[1], expected[2]), fixed = TRUE)
    expect_match(e$text, "usual minus new, computed as -1 * new +1 * usual", fixed = TRUE)
  }
})

test_that("all Helmert columns are labelled and an intercept-only design needs no level codes", {
  des <- design_crossed(list(A = c("a", "b", "c")), contrast = "helmert")
  g <- calibrate_dgp(des, c(.3, .4, .6), subj_sd = .4, item_sd = .3)
  e <- synthesis_effect(specify_target(g, "A2"))
  expect_match(e$text, "A1 (a = -0.5, b = 0.5, c = 0), A2 (a = -0.333333, b = -0.333333, c = 0.666667)", fixed = TRUE)
  expect_equal(e$weights, c(a = -.5, b = -.5, c = 1))
  g0 <- calibrate_dgp(design_crossed(list()), .6, subj_sd = .4, item_sd = .3)
  e0 <- synthesis_effect(specify_target(g0, "(Intercept)", scale = "prob",
    criterion = "ci_width", ci_width = .15))
  expect_length(e0$level_codes, 0)
  expect_match(e0$text, "fixed-effect model has only an intercept", fixed = TRUE)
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

test_that("large between-study SDs preserve probability truth and the zero-mean null", {
  d <- design_crossed(list(group = c("A", "B")), contrast = "treatment")
  g <- calibrate_dgp(d, c(.02, .20), subj_sd = .6, item_sd = .4)
  for (estimand in c("marginal", "conditional")) {
    s <- specify_target(g, "group", scale = "pp", control = target_control(prob_estimand = estimand))
    independent <- function(beta, tau) {
      mu <- drop(d$X_cells %*% beta)
      sigma <- sqrt((d$X_cells[, s$effect_col] * tau)^2 +
                      if (estimand == "marginal") .52 else 0)
      # Exchange the order of integration: average the normal CDF over
      # logistic error, independently of the normal-density implementation.
      p <- mapply(function(m, sd) {
        if (sd == 0) return(plogis(m))
        integrate(function(e) dlogis(e) * pnorm((m - e)/sd), -Inf, Inf, rel.tol = 1e-11)$value
      }, mu, sigma)
      100 * sum(s$contrast_weights * p)
    }
    for (tau in c(0, 5, 10)) {
      expect_equal(meta_effect_mean(s, g$beta, tau), independent(g$beta, tau), tolerance = 1e-8)
      expect_lt(abs(independent(meta_null_center(s, tau), tau)), 1e-8)
    }
  }
})

test_that("ambiguous study layouts fail before allocating trials", {
  skip_if_not_installed("metafor")
  g <- calibrate_dgp(design_crossed(list(arm = c("a", "b"))), c(.4, .5), subj_sd = .6, item_sd = .4)
  s <- specify_target(g, "arm")
  d <- data.frame(n_subj = c(8, 16), n_item = 4)
  duplicate <- d
  duplicate$extra <- 80
  names(duplicate)[3] <- "n_subj"
  expect_error(evaluate_meta_design(s, duplicate), "unique column")
  d$items_per_subject <- I(matrix(c(2, 2, 4, 4), 2))
  expect_error(evaluate_meta_design(s, d), "one integer or NA")
  expect_error(evaluate_meta_design(s, data.frame(n_subj = c(50000, 24), n_item = 50000)),
               "supported index range")
  d$items_per_subject <- NA
  expect_equal(evaluate_meta_design(s, d, nsim = 1)$studies$items_per_subject, c(4L, 4L))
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
  studies <- data.frame(study_id = c("A", "B", "C"), n_subj = c(20, 24, 26), n_item = c(10, 12, 14),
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
  report <- report_plan(unserialize(serialize(a, NULL)), FALSE)
  expect_match(report, "Study B: 24 participants, 12 distinct items, 8 items per participant, 192 scheduled trials", fixed = TRUE)
  expect_match(report, "tau) = 0.2 on the conditional logit coefficient", fixed = TRUE)
  expect_match(report, "Type I error")
  expect_match(report, "attainment denominator")
  expect_identical(report, report_plan(unclass(a), FALSE))
  expect_error(evaluate_meta_design(a$spec, transform(studies, study_id = "same")), "unique")
  for (declared in list(list(item_sampling = "fixed_bank"), list(item_sampling = "shared_bank"),
                        list(participant_sampling = "overlapping"))) {
    sp <- specify_target(g, "condition", reporting = declared)
    expect_error(evaluate_meta_design(sp, studies), "independent samples")
  }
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

  dgp <- calibrate_dgp(design_crossed(list(condition = c("A","B"))), c(.4,.55), subj_sd = .5, item_sd = .3)
  for (policy in c("effective","conditional")) {
    spec <- specify_target(dgp, "condition", criterion = "joint", ci_width = 1,
      control = target_control(failure_policy = policy))
    sizes <- data.frame(n_subj = c(16,16), n_item = c(8,8), items_per_subject = c(8,8),
      scheduled_trials = c(128,128))
    plan <- list(studies = sizes, summary = summarize_meta_draws(d, spec, .4, 2L),
      replications = d, tau = 0, min_studies = 2, spec = spec, seed = 1)
    txt <- report_plan(plan, FALSE)
    expect_match(txt, "Usable primary-study estimates 3/4 (1 failed)", fixed = TRUE)
    expect_match(txt, "coverage 100.0% (1/1)", fixed = TRUE)
    expect_match(txt, "covering truth in 1/2 attempts", fixed = TRUE)
    fraction <- if (policy == "effective") "50.0% (1/2)" else "100.0% (1/1)"
    expect_match(txt, paste("joint attainment", fraction), fixed = TRUE)
    empty <- transform(d, lower = NA_real_, upper = NA_real_, failure = "too few usable studies", n_usable = 1L)
    plan$summary <- summarize_meta_draws(empty, spec, .4, 2L)
    empty_txt <- report_plan(plan, FALSE)
    expect_match(empty_txt, "coverage not estimable (0 eligible replications)", fixed = TRUE)
    expect_match(empty_txt, "covering truth in 0/2 attempts", fixed = TRUE)
    zero <- if (policy == "effective") "0.0% (0/2)" else "not estimable (0 eligible replications)"
    expect_match(empty_txt, paste("detection", zero), fixed = TRUE)
  }
})

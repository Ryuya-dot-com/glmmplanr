test_that("a factor cannot silently select another factor's coefficient", {
  factors <- list(task = c("A", "B"), task1 = c("C", "D"))
  for (order in list(1:2, 2:1)) {
    d <- design_crossed(factors[order])
    g <- calibrate_dgp(d, ifelse(d$cells$task == "B", .75, .35),
                       subj_sd = .4, item_sd = .4, slope_sd_ratio = 0)
    target <- function(effect) specify_target(g, effect, "pp", prob_se_method = "joint_delta")
    expect_error(target("task1"), "Ambiguous effect")
    expect_error(cell_contrast_weights(d, "task1"), "Ambiguous effect")
    a <- target("term=task1")
    b <- target("column=task1")
    expect_identical(a$effect_col, "task11")
    expect_identical(b$effect_col, "task1")
    expect_equal(a$contrast_weights, cell_contrast_weights(d, "task11"))
    expect_identical(names(b$contrast_weights), d$cells$cell_name)
    expect_equal(unname(a$contrast_weights), ifelse(d$cells$task1 == "D", .5, -.5))
    expect_equal(unname(b$contrast_weights), ifelse(d$cells$task == "B", .5, -.5))
    expect_equal(a$true_effect_target, 0, tolerance = 1e-7)
    expect_equal(b$true_effect_target, 40)
    v <- validate_design_point(b, 32, 16, nsim = 2, seed = 987)
    expect_equal(summary(v)$true_target, 40)
    b$effect_input <- "task1"
    expect_error(evaluate_design_point(b, 32, 16, nsim = 1), "Ambiguous effect")
    settings <- attr(v, "validation_settings")
    settings$spec <- b
    attr(v, "validation_settings") <- settings
    attr(v, "validation_key") <- validation_key(v, settings)
    expect_error(summary(v), "Ambiguous effect")
  }
})

test_that("guessing-adjusted fits solve the fixed-effect profile at the returned covariance", {
  # One column per item, participants within item. These are selected counterexamples.
  check_profile <- function(bits, chance) {
    y <- as.integer(strsplit(bits, "")[[1L]])
    ns <- 12L
    ni <- 8L
    s <- rep(0:(ns - 1L), ni)
    i <- rep(0:(ni - 1L), each = ns)
    X <- cbind(1, (s + i) %% 2 - .5)
    zi <- matrix(1, length(y))
    # In the second example the free covariance fit approaches a singular
    # conditional mode. Also retain the original fixed-covariance score test.
    fixed_cov <- chance == .5
    fit <- function(joint, fixed = fixed_cov) cpp_fit_crossed_glmm(
      y, X, s, zi, ns, i, zi, ni, integer(), matrix(numeric(), 0, 0), 0L,
      chance = chance, corr_mode = 0L, regularized = TRUE, max_em_iter = 400L,
      max_pirls_iter = 44L, return_ranef = TRUE, compute_joint_vcov = joint,
      fix_cov = fixed, init_Sigma_subj = if (fixed) matrix(1.052303^2),
      init_Sigma_item = if (fixed) matrix(.6720604^2))
    if (fixed_cov) for (joint in c(TRUE, FALSE)) {
      free <- fit(joint, FALSE)
      expect_false(free$converged)
      expect_true(is.na(free$logLik))
      expect_gt(free$covariance_score_norm, .005)
    }
    f <- fit(TRUE)
    boot <- fit(FALSE)
    expect_true(f$converged && boot$converged)
    expect_lte(max(f$beta_score_norm, boot$beta_score_norm), 1e-5)
    expect_equal(boot$beta, f$beta)
    a <- sqrt(f$Sigma_subj[1])
    b <- sqrt(f$Sigma_item[1])
    Z <- cbind(diag(ns)[s + 1, ] * a, diag(ni)[i + 1, ] * b)
    v <- c(f$u_subj / a, f$u_item / b)
    prior <- 2.5 * c(1.5, 1)
    # Independent dense Newton solves. Include the mode's movement in the
    # analytic derivative of the observed log determinant.
    profile <- function(beta, score = FALSE) {
      h <- v
      for (j in 1:40) {
        p <- plogis(drop(X %*% beta + Z %*% h))
        mu <- chance + (1 - chance) * p
        sc <- ifelse(y == 1, (1 - chance) * p * (1 - p) / mu, -p)
        w <- sc^2 - sc * (1 - 2 * p)
        K <- diag(length(v)) + crossprod(Z, w * Z)
        z <- drop(crossprod(Z, sc)) - h
        if (max(abs(z)) < 1e-10) break
        h <- h + drop(solve(K, z))
      }
      stopifnot(max(abs(z)) < 1e-8)
      if (score) {
        M <- Z %*% solve(K)
        deta <- X - M %*% crossprod(Z, w * X)
        dw <- w * (1 - 2 * p - 2 * sc) + 2 * sc * p * (1 - p)
        return(drop(crossprod(X, sc) - .5 * crossprod(deta, dw * rowSums(M * Z))) -
                 beta / prior^2)
      }
      sum(dbinom(y, 1, mu, log = TRUE)) - .5 * sum(h^2) -
        sum(log(diag(chol(K)))) - .5 * sum((beta / prior)^2)
    }
    beta <- f$beta
    expect_lt(abs(profile(beta) + .5 * sum((beta / prior)^2) - f$logLik), 1e-6)
    fd <- apply(1e-5 * diag(2), 2, function(e) (profile(beta + e) - profile(beta - e)) / 2e-5)
    expect_lt(max(abs(fd - profile(beta, TRUE))), 1e-5)
    expect_lt(max(abs(fd)), 1e-4)
    best <- optim(beta, profile, method = "BFGS",
                  control = list(fnscale = -1, reltol = 1e-12, ndeps = rep(1e-5, 2)))
    expect_equal(best$convergence, 0L)
    expect_lt(abs(best$value - profile(beta)), 1e-8)
    d <- design_crossed(list(method = c("A", "B")))
    g <- calibrate_dgp(d, c(.60, .73), chance = chance, subj_sd = .8, item_sd = .7,
                       slope_sd_ratio = 0)
    fixed <- function(schedule, spec) {
      tr <- schedule$trials
      tr$y <- y[tr$subj_id + ns * (tr$item_id - 1L)]
      tr
    }
    o <- evaluate_design_point(specify_target(g, "method", "logit"), ns, ni,
                               nsim = 1, data_fn = fixed, true_target = 0)
    if (fixed_cov) {
      expect_equal(o$n_valid, 0)
      expect_match(o$top_error_reason, "covariance scores|non_pd_hessian|inner_not_converged")
    } else {
      expect_equal(o$n_valid, 1)
      expect_lt(abs(o$bias - beta[2]), 1e-6)
    }
  }
  check_profile("010101010110101110000011000111011111101010101010011011010111101011111010111101010111101110101010", 1/3)
  check_profile("111111011101111011111011110101110111101011110011010100010111101011010011111100111111101111111011", .5)
})

test_that("conditional validation and alpha selection require valid fits under the null", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(.25, .75), subj_sd = .4, item_sd = .4)
  sp <- specify_target(g, "method", "pp", prob_se_method = "joint_delta",
    control = plan_control(stage = "target", failure_policy = "conditional", min_valid_rate = .9))
  gen <- function(schedule, spec) {
    if (abs(spec$true_effect_target) < 1e-6 && runif(1) < .15) {
      empty <- schedule$trials[0, ]
      empty$y <- integer(0)
      return(empty)
    }
    simulate(spec$dgp, schedule = schedule)[[1]]
  }
  full <- identical(Sys.getenv("NOT_CRAN"), "true")
  v <- validate_design_point(sp, 24, 12, nsim = if (full) 2048 else 128, seed = 31,
    limits = c(min_valid_rate = .80, min_coverage = .925, max_null_detection = .075),
    data_fn = gen, true_target = c(null = 0, planned = 50), keep_estimates = TRUE)
  a <- compare_alpha(v, .05, beta_ratio = 1)
  expect_lt(summary(v)$null_valid, .9)
  expect_gt(summary(v)$null_valid, .8)
  expect_equal(summary(v)$planned_valid, 1)
  expect_equal(summary(v)$decision, "revise")
  expect_match(summary(v)$reason, "null valid fraction fail")
  expect_false(a$valid_ok)
  expect_false(a$candidate)
  if (full) expect_true(a$power_ok && a$null_ok && a$coverage_ok)
  expect_output(print(v), "minimum 90% per condition")
  # Hold every estimate fixed and move the eligibility cutoff past the observed rate.
  for (offset in c(-1L, 0L, 1L)) {
    s <- attr(v, "validation_settings")
    s$spec$min_valid_rate <- (v$n_valid[1] + offset) / v$nsim[1]
    attr(v, "validation_settings") <- s
    attr(v, "validation_key") <- validation_key(v, s)
    expect_identical(compare_alpha(v, .05, 1)$valid_ok, offset <= 0)
    expect_identical(grepl("null valid fraction fail", summary(v)$reason), offset > 0)
  }
})

test_that("ROPE limits use the observed probabilities after lapses", {
  d <- design_crossed(list(method = c("A", "B")))
  target <- function(lapse, rope, weights = c(A = 0, B = 1), scale = "pp") {
    g <- calibrate_dgp(d, c(.5, .55), subj_sd = .4, item_sd = .4,
                       trial_process = trial_process(lapse = lapse, lapse_prob = .5))
    specify_target(g, "method", scale, "rope", prob_se_method = "joint_delta",
      control = plan_control(stage = "target", contrast_weights = weights, rope = rope))
  }
  expect_error(target(.1, c(96, 98)), "attainable")
  expect_error(target(.1, c(95, 98)), "attainable")
  expect_error(target(.1, c(.01, .05), scale = "prob"), "attainable")
  expect_error(target(.1, c(-98, -91), c(A = -1, B = 1)), "attainable")
  expect_equal(target(.1, c(94, 96))$rope, c(94, 96))
  # The envelope reaches 100% but this actual schedule averages a 10% lapse.
  sp <- target(c(0, .20), c(96, 98))
  expect_error(validate_design_point(sp, 32, 16, nsim = 512, seed = 123,
    limits = c(min_valid_rate = .90, min_coverage = .925)), "attainable")
  expect_error(evaluate_design_point(sp, 32, 16, nsim = 1), "attainable")
  expect_error(optimize_sample_size(sp, allocations = data.frame(n_subj = 32, n_item = 16),
    nsim_final = 64, verbose = FALSE), "attainable")
})

test_that("only allocations with applicable scheduled targets enter a power search", {
  d <- design_crossed(list(method = c("A", "B")), allocation = "crossed")
  drift <- trial_process(linear = -(qlogis(.6) - qlogis(.4)) / 8, position = "absolute")
  g <- calibrate_dgp(d, c(.4, .6), subj_sd = 0, item_sd = 0, trial_process = drift)
  sp <- specify_target(g, "method", "pp", prob_se_method = "joint_delta")
  zero <- evaluate_design_point(sp, 32, 8, nsim = 64)
  expect_equal(zero$prob_diff_true_pp, 0, tolerance = 1e-7)
  expect_true(is.na(zero$decision_status))
  search <- function(items, spec = sp, scenarios = NULL) optimize_sample_size(
    spec, allocations = data.frame(n_subj = 32, n_item = items), scenarios = scenarios,
    nsim_final = 64, verbose = FALSE, control = plan_control(stage = "search", nsim_sensitivity = 0))
  p <- search(c(4, 8))
  expect_identical(p$verified, search(4)$verified)
  expect_equal(p$verified$n_item, 4)
  expect_equal(p$search_meta$n_grid_total, 1)
  expect_equal(p$verified$prob_diff_true_pp, 9.765585, tolerance = 1e-6)
  expect_equal(p$search_meta$excluded_target$n_item, 8)
  expect_match(p$search_meta$excluded_target$reason, "zero")
  err <- tryCatch(search(8), glmmplanr_inapplicable_target = identity)
  expect_s3_class(err, "glmmplanr_inapplicable_target")
  expect_equal(err$excluded$n_item, 8)
  base <- calibrate_dgp(d, c(.4, .6), subj_sd = 0, item_sd = 0)
  robust <- search(c(4, 8), scenarios = list(standard = base, fatigue = g))
  expect_equal(robust$search_meta$excluded_target$scenario, "fatigue")
  expect_equal(robust$verified$n_item, 4)
  prec <- specify_target(g, "method", "pp", "ci_width", ci_width = 40,
                         prob_se_method = "joint_delta")
  expect_equal(search(8, prec)$verified$n_item, 8)
})

test_that("fixed-word sampling variance agrees with adaptive marginal integration", {
  # Complementary response pairs balance every item and mirror the raw scores.
  # At equal difficulties the common intercept is orthogonal to both the
  # difficulty contrasts and log SD. Its scalar curvature suffices for the mean.
  k <- 32L
  y <- outer(c(0, 1, 2, 4, 6, 10, 14, 16), seq_len(k), ">=")
  y <- rbind(y, !y)
  nll <- function(sd, a = 0) {
    mass <- function(s) {
      integrate(function(z) dnorm(z) * dbinom(s, k, plogis(a + sd * z)),
                -Inf, Inf, rel.tol = 1e-10)$value
    }
    -sum(log(vapply(rowSums(y), mass, numeric(1))))
  }
  sd <- optimize(nll, c(.1, 8), tol = 1e-8)$minimum
  h <- .001
  info <- (nll(sd, h) - 2 * nll(sd) + nll(sd, -h)) / h^2
  g <- integrate(function(z) dnorm(z) * dlogis(sd * z), -Inf, Inf, rel.tol = 1e-10)$value
  arm <- fixed_word_arm(y)
  expect_equal(arm$mean, .5, tolerance = 1e-7)
  expect_equal(arm$variance, g^2 / info, tolerance = 1e-5)
})

test_that("wide learner variation retains valid planned and null intervals", {
  d <- data.frame(n_reference = 50, n_comparison = 50, words_b = 32, words_a = 0)
  x <- evaluate_design(type = "fixed_words", d, learner_sd = 2, nsim = 3, seed = 1)
  expect_equal(x$summary$valid, c(3, 3))
  # Direct BFGS marginal likelihood and numerical Hessian for the same six
  # contrasts on a standard normal grid from -10 to 10 in increments of .05.
  se <- c(5.004713, 5.107249, 6.174340, 6.162007, 5.802075, 5.920235)
  expect_lt(max(abs(x$replications$se_pp - se)), .0001)
})

test_that("a symmetric guessing model cannot reduce fitted marginal effects to one node", {
  d <- design_crossed(list(arm = c("A", "B")))
  target <- function(n) {
    g <- calibrate_dgp(d, c(2/3, 2/3), chance = 1/3, subj_sd = 2, item_sd = 1,
                       control = plan_control(stage = "calibration", n_quad = n, check_nsim = 100))
    specify_target(g, "arm", scale = "pp")
  }
  specs <- list(low = target(1), high = target(128))
  z <- generate_design_schedule(d, n_subj = 24, n_item = 12)$trials
  z$y <- with_rng_stream(32L, {
    eta <- rnorm(24, sd = 2)[z$subj_id] + rnorm(12)[z$item_id] + 1.2 * (z$cell_id == 2)
    rbinom(nrow(z), 1, 1/3 + 2/3 * plogis(eta))
  })
  observed <- summary(check_robustness(specs, z))
  expect_lt(abs(diff(observed$estimate)), 1e-5)
  expect_lt(abs(diff(observed$std_error)), 1e-5)
  expect_true(all(observed$lower > 0))
  # Check the mean and its two derivatives without using the production rule.
  for (sd in c(.9, 1.8, 4)) {
    q <- marginal_quadrature(1, sd)
    eta <- .8 + sd * q$nodes
    actual <- c(sum(q$weights * plogis(eta)), sum(q$weights * dlogis(eta)),
                sum(q$weights * dlogis(eta) * q$nodes))
    reference <- vapply(list(function(z) plogis(.8 + sd * z),
                             function(z) dlogis(.8 + sd * z),
                             function(z) z * dlogis(.8 + sd * z)),
      function(f) integrate(function(z) dnorm(z) * f(z), -Inf, Inf, rel.tol = 1e-11)$value, 0.)
    expect_lt(max(abs(actual - reference)), 1e-7)
  }
})

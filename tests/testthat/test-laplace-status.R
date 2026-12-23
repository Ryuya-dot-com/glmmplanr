test_that("roundoff does not stall a fixed-covariance 3AFC profile", {
  # Frozen synthetic case 12, replicate 1 from the 128-replication review,
  # with log-SD perturbations (+.01 on participant slope, -.01 on item slope).
  a <- readRDS(test_path("fixtures", "mafc-mode-roundoff.rds"))
  f <- do.call(cpp_fit_crossed_glmm, c(a, list(chance = 1/3, corr_mode = 0L,
    regularized = TRUE, fix_cov = TRUE, max_em_iter = 400L, max_pirls_iter = 44L,
    compute_joint_vcov = FALSE, return_ranef = TRUE)))
  expect_true(f$converged)
  expect_lt(f$inner_step, 2e-7)
  expect_true(is.na(f$covariance_score_norm))

  # Independent observed Hessian and conditional-mode score in standardized effects.
  Ls <- t(chol(f$Sigma_subj)); Li <- t(chol(f$Sigma_item))
  Z <- matrix(0, length(a$y), 2L * (a$n_subj + a$n_item))
  for (j in 1:2) {
    Z[cbind(seq_along(a$y), 2L * a$subj_idx + j)] <- (a$Z_subj %*% Ls)[, j]
    Z[cbind(seq_along(a$y), 2L * (a$n_subj + a$item_idx) + j)] <- (a$Z_item %*% Li)[, j]
  }
  v <- c(as.vector(solve(Ls, t(f$u_subj))), as.vector(solve(Li, t(f$u_item))))
  p <- plogis(drop(a$X %*% f$beta + Z %*% v)); mu <- 1/3 + 2/3 * p
  dp <- 2/3 * p * (1-p); d2p <- dp * (1-2*p)
  score <- (a$y-mu) * dp / (mu * (1-mu))
  w <- (dp^2-(a$y-mu)*d2p)/(mu*(1-mu)) +
    (a$y-mu)*dp^2*(1-2*mu)/(mu^2*(1-mu)^2)
  H <- diag(length(v)) + crossprod(Z, w * Z)
  ll <- sum(dbinom(a$y, 1, mu, log = TRUE)) - .5 * sum(v^2) - sum(log(diag(chol(H))))
  expect_equal(f$logLik, ll, tolerance = 1e-8)
  expect_lt(max(abs(solve(H, drop(crossprod(Z, score))-v))), 2e-7)
})

test_that("three errors at a .995 guessing floor give a verified conditional mode", {
  # Synthetic draw 4 of seed 818, frozen independently of the simulator.
  s <- rep(0:63, 24L)
  i <- rep(0:23, each = 64L)
  y <- rep(1L, length(s))
  y[c(222, 234, 862)] <- 0L
  X <- cbind(1, (s + i) %% 2L - .5)
  intercept <- matrix(1, length(y))
  f <- cpp_fit_crossed_glmm(y, X, s, intercept, 64L, i, intercept, 24L,
    integer(), matrix(numeric(), 0L, 0L), 0L, chance = .995, corr_mode = 0L,
    regularized = TRUE, max_em_iter = 400L, max_pirls_iter = 44L, return_ranef = TRUE)
  expect_true(f$converged)
  expect_lt(f$inner_step, 2e-7)

  # Differentiate the error probability directly and solve the dense system.
  sd_s <- sqrt(f$Sigma_subj[1])
  sd_i <- sqrt(f$Sigma_item[1])
  Z <- cbind(diag(64)[s + 1L, ] * sd_s, diag(24)[i + 1L, ] * sd_i)
  v <- c(f$u_subj / sd_s, f$u_item / sd_i)
  eta <- drop(X %*% f$beta + Z %*% v)
  error <- (1 - .995) * plogis(-eta)
  score <- ifelse(y == 1, (1 - .995) * dlogis(eta) / (1 - error), -plogis(eta))
  w <- score^2 - score * (1 - 2 * plogis(eta))
  H <- diag(length(v)) + crossprod(Z, w * Z)
  ll <- sum(dbinom(1 - y, 1, error, log = TRUE)) - sum(v^2) / 2 - sum(log(diag(chol(H))))
  expect_equal(f$logLik, ll, tolerance = 1e-8)
  expect_lt(max(abs(solve(H, drop(crossprod(Z, score)) - v))), 2e-7)
})

test_that("unavailable native diagnostics are missing rather than zero or working likelihoods", {
  a <- readRDS(test_path("fixtures", "mafc-mode-roundoff.rds"))
  for (chance in c(0, 1/3)) for (corr in 0:1) {
    f <- do.call(cpp_fit_crossed_glmm, c(a, list(chance = chance, corr_mode = corr,
      regularized = TRUE, max_em_iter = 400L, max_pirls_iter = 44L)))
    expect_true(f$converged)
    expect_true(is.finite(f$logLik))
    if (chance == 0 && corr == 0) expect_lt(f$covariance_score_norm, .005)
    else expect_true(is.na(f$covariance_score_norm))
  }
  failed <- do.call(cpp_fit_crossed_glmm, c(a, list(chance = 1/3, corr_mode = 0L,
    regularized = TRUE, max_em_iter = 1L, max_pirls_iter = 1L)))
  expect_false(failed$converged)
  expect_true(is.na(failed$logLik))
  expect_true(is.na(failed$covariance_score_norm))
})

test_that("a small Fisher step at a conditional saddle is not convergence", {
  # Independent dense curvature at the former accepted fit has eigenvalue -1.081659.
  s <- rep(0:3, each = 2L)
  i <- rep(0:1, 4L)
  z <- rep(c(-1, 1), 4L)
  a <- list(y = as.integer(s == 0L), X = cbind(1, z),
    subj_idx = s, Z_subj = cbind(1, z), n_subj = 4L,
    item_idx = i, Z_item = matrix(1, 8L, 1L), n_item = 2L,
    testlet_idx = integer(), Z_testlet = matrix(numeric(), 0L, 0L), n_testlet = 0L,
    chance = 1/3, corr_mode = 0L, regularized = TRUE,
    init_Sigma_subj = diag(c(.01, 16)), init_Sigma_item = matrix(.01),
    fix_cov = TRUE, max_em_iter = 400L, max_pirls_iter = 44L)
  for (swapped in c(FALSE, TRUE)) {
    b <- a
    if (swapped) {
      for (pair in list(c("subj_idx", "item_idx"), c("Z_subj", "Z_item"),
                       c("n_subj", "n_item"), c("init_Sigma_subj", "init_Sigma_item"))) {
        b[pair] <- a[rev(pair)]
      }
    }
    for (joint in c(FALSE, TRUE)) {
      f <- do.call(cpp_fit_crossed_glmm, c(b, list(compute_joint_vcov = joint)))
      expect_false(f$converged)
      expect_identical(f$status, "non_pd_hessian")
      expect_true(is.na(f$logLik))
    }
    # The same response pattern with positive observed curvature remains usable.
    b[[if (swapped) "init_Sigma_item" else "init_Sigma_subj"]] <- diag(c(.01, .25))
    control <- do.call(cpp_fit_crossed_glmm, b)
    expect_true(control$converged)
    expect_true(is.finite(control$logLik))
  }
})

test_that("analysis descriptions distinguish moment convergence from covariance scores", {
  des <- design_crossed(list(condition = c("a", "b")))
  for (g in c(0, 1/3)) for (rho in c(0, .2)) {
    dgp <- calibrate_dgp(des, c(a = .55, b = .65), chance = g,
      subj_sd = c(.8, .35), item_sd = c(.6, .4), corr_structure = rho)
    sp <- specify_target(dgp, "condition")
    description <- analysis_description(sp)
    expect_identical(grepl("approximate moment updates", description), g > 0 || rho != 0)
    if (g > 0 || rho != 0) expect_match(description, "does not include a marginal covariance-score check")
  }
})

test_that("three errors at a .995 guessing floor give a verified conditional mode", {
  # Synthetic draw 4 of seed 818, frozen independently of the simulator.
  s <- rep(0:63, 24L)
  i <- rep(0:23, each = 64L)
  y <- rep(1L, length(s))
  y[c(222, 234, 862)] <- 0L
  X <- cbind(1, (s + i) %% 2L - .5)
  intercept <- matrix(1, length(y))
  f <- cpp_fit_crossed_glmm(y, X, s, intercept, 64L, i, intercept, 24L,
    integer(), matrix(numeric(), 0L, 0L), 0L, chance = .995, corr_mode = 0L,
    regularized = TRUE, max_em_iter = 400L, max_pirls_iter = 44L, return_ranef = TRUE)
  expect_true(f$converged)
  expect_lt(f$inner_step, 2e-7)

  # Differentiate the error probability directly and solve the dense system.
  sd_s <- sqrt(f$Sigma_subj[1])
  sd_i <- sqrt(f$Sigma_item[1])
  Z <- cbind(diag(64)[s + 1L, ] * sd_s, diag(24)[i + 1L, ] * sd_i)
  v <- c(f$u_subj / sd_s, f$u_item / sd_i)
  eta <- drop(X %*% f$beta + Z %*% v)
  error <- (1 - .995) * plogis(-eta)
  score <- ifelse(y == 1, (1 - .995) * dlogis(eta) / (1 - error), -plogis(eta))
  w <- score^2 - score * (1 - 2 * plogis(eta))
  H <- diag(length(v)) + crossprod(Z, w * Z)
  ll <- sum(dbinom(1 - y, 1, error, log = TRUE)) - sum(v^2) / 2 - sum(log(diag(chol(H))))
  expect_equal(f$logLik, ll, tolerance = 1e-8)
  expect_lt(max(abs(solve(H, drop(crossprod(Z, score)) - v))), 2e-7)
})

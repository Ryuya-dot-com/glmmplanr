test_that("joint scores and full uncertainty match dense profiling with reversed block sizes", {
  set.seed(212)
  n <- 12L
  m <- 18L
  s <- rep(0:(n - 1), m)
  i <- rep(0:(m - 1), each = n)
  X <- cbind(1, (s + i) %% 2 - .5)
  noise <- function(k, id) {
    rowSums(X * matrix(rnorm(k * 2), k)[id + 1, ]) * .65
  }
  eta <- .2 + .65 * X[, 2] + noise(n, s) + noise(m, i)
  y <- rbinom(length(s), 1, (1 + 2 * plogis(eta)) / 3)
  f <- cpp_fit_crossed_glmm(y, X, s, X, n, i, X, m, integer(), matrix(0, 0, 0), 0L,
    chance = 1/3, corr_mode = 1L, regularized = TRUE, lkj_eta = 2,
    prior_tau_sd = 1.5, prior_beta_sd = 2.5, max_em_iter = 400L, max_pirls_iter = 44L)
  expect_true(f$converged)
  expect_lt(f$covariance_score_norm, 2e-6)
  expect_equal(f$joint_vcov, t(f$joint_vcov), tolerance = 1e-10)
  encode <- function(S) c(log(sqrt(diag(S))), atanh(cov2cor(S)[2, 1]))
  theta <- c(f$beta, encode(f$Sigma_subj), encode(f$Sigma_item))
  factor_L <- function(x) {
    r <- tanh(x[3])
    diag(exp(x[1:2])) %*% matrix(c(1, r, 0, sqrt(1 - r^2)), 2)
  }
  block <- function(id, x) {
    z <- X %*% factor_L(x)
    do.call(cbind, lapply(unique(id), function(k) z * (id == k)))
  }
  # Independent dense Newton mode, normalized latent effects and determinant.
  objective <- function(x) {
    Z <- cbind(block(s, x[3:5]), block(i, x[6:8]))
    u <- numeric(ncol(Z))
    for (k in 1:30) {
      p <- plogis(drop(X %*% x[1:2] + Z %*% u))
      mu <- (1 + 2 * p) / 3
      a <- ifelse(y == 1, 2 * p * (1 - p) / (3 * mu), -p)
      K <- diag(length(u)) + crossprod(Z, (a^2 - a * (1 - 2 * p)) * Z)
      g <- drop(crossprod(Z, a)) - u
      if (max(abs(g)) < 1e-12) break
      u <- u + drop(solve(K, g))
    }
    stopifnot(max(abs(g)) < 1e-10)
    h <- x[c(3, 4, 6, 7)]
    penalty <- sum((x[1:2] / c(3.75, 2.5))^2) / 2 -
      sum(h + dt(exp(h) / 1.5, 3, log = TRUE)) - 2 * sum(log(1 - tanh(x[c(5, 8)])^2))
    -sum(dbinom(y, 1, mu, log = TRUE)) + sum(u^2) / 2 + sum(log(diag(chol(K)))) + penalty
  }
  diff1 <- function(fn) vapply(seq_along(theta), function(k) {
    h <- (seq_along(theta) == k) * 1e-5
    (fn(theta + h) - fn(theta - h)) / 2e-5
  }, numeric(1))
  expect_lt(max(abs(diff1(objective))), 5e-6)
  V <- solve(optimHess(theta, objective, control = list(ndeps = rep(2e-4, 8))))
  expect_lt(max(abs(f$vcov - V[1:2, 1:2])), 1e-5)

  d <- design_crossed(list(method = c("A", "B")))
  contrast <- function(x) {
    A <- d$Z_subj_cells %*% factor_L(x[3:5])
    B <- d$Z_item_cells %*% factor_L(x[6:8])
    sd <- sqrt(rowSums(A^2 + B^2))
    b <- drop(d$X_cells %*% x[1:2])
    diff(vapply(1:2, function(k) integrate(function(u)
      dnorm(u) * (1 + 2 * plogis(b[k] + sd[k] * u)) / 3,
      -Inf, Inf, rel.tol = 1e-11)$value, numeric(1)))
  }
  delta <- estimate_prob_effect_delta(f$beta, f$vcov, f$Sigma_subj, f$Sigma_item,
    NULL, d, 1/3, c(-1, 1), n_quad = 51L, joint_vcov = f$joint_vcov)
  g <- diff1(contrast)
  expect_equal(delta$est, contrast(theta), tolerance = 1e-6)
  expect_equal(delta$se, sqrt(drop(g %*% V %*% g)), tolerance = 1e-5)
})

test_that("covariance support detects confounded grouping factors even with both cells", {
  d <- design_crossed(list(method = c("A", "B")))
  t <- generate_design_schedule(d, 12, 8)$trials
  expect_equal(unname(covariance_support(t, d, "maximal")), c(6, 6))
  t$item_id <- t$subj_id
  expect_equal(unname(covariance_support(t, d, "maximal")), c(3, 6))
  expect_equal(unname(covariance_support(t, d, "intercept_only")), c(1, 2))
  td <- design_testlet(list(method = c("A", "B")), testlet_size = 2L)
  tt <- generate_design_schedule(td, 12, 8)$trials
  expect_equal(unname(covariance_support(tt, td, "maximal")), c(9, 9))
})

test_that("a failed ML optimizer cannot trigger a singularity refit", {
  fail <- function(engine, re) {
    expect_identical(engine, "cpp_laplace")
    make_failed_fit("max_iter_finite", "iteration limit", singular = TRUE)
  }
  x <- apply_fit_policy(fail, "cpp_laplace", "maximal", "switch_bayes", FALSE)
  expect_false(x$primary$converged)
  expect_true(is.na(x$sing_init))
  expect_identical(x$action, "none")
})

test_that("singular ML refits retain both diagnoses and use boundary-capable diagonal fitting", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(.6, .7), subj_sd = c(.8, .32), item_sd = c(.6, .28),
                     slope_sd_ratio = 0, corr_structure = .35)
  check <- function(policy) {
    sp <- specify_target(g, "method", "logit", engine = "cpp_laplace",
      analysis_re = "maximal", control = target_control(on_singular = policy))
    validate_design_point(sp, 48, 24, nsim = 5, seed = 8602200L, keep_estimates = TRUE)
  }
  x <- check("reduce_corr")
  e <- attr(x, "validation_settings")$estimates$planned
  expect_true(all(e$valid))
  expect_true(e$initial_singular[3] && e$boundary[3])
  expect_identical(e$action[3], "reduce_corr")
  expect_true(e$final_singular[3])
  expect_equal(x$n_refit[2], sum(e$initial_singular))
  expect_equal(x$n_final_singular[2], sum(e$final_singular))
  y <- check("switch_bayes")
  expect_equal(y$n_initial_ml, x$n_initial_ml)
  expect_equal(y$n_final_ml, y$n_initial_ml - y$n_refit)
  expect_equal(y$n_valid, c(5, 5))
  z <- check("invalidate")
  expect_equal(z$n_valid, y$n_final_ml)
  expect_equal(z$n_refit, c(0, 0))
})

test_that("two-dimensional LKJ density and Fisher modes differ by exactly one Jacobian", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(.60, .70), chance = 1/3, subj_sd = c(.8, .32),
                     item_sd = c(.6, .28), corr_structure = .35)
  spec <- function(mode, shape) specify_target(g, "method", "pp", analysis_re = "maximal",
    prob_se_method = "joint_delta", control = target_control(corr_density = mode, lkj_eta = shape))
  expect_error(spec("matrix", 1), "lkj_eta")
  s <- generate_design_schedule(d, 48, 24)
  a <- spec("matrix", 2)
  b <- spec("fisher", 1)
  set.seed(2173)
  df <- simulate_dgp_data(g, schedule = s)
  f <- fit_single_dataset(df, a)
  h <- fit_single_dataset(df, b)
  expect_true(f$converged && h$converged)
  expect_equal(f$Sigma_subj, h$Sigma_subj, tolerance = 1e-7)
  expect_equal(f$prob_se, h$prob_se, tolerance = 1e-7)
  expect_equal(f$joint_vcov, h$joint_vcov, tolerance = 1e-7)
  expect_false(isTRUE(all.equal(f$Sigma_subj, fit_single_dataset(df, spec("fisher", 2))$Sigma_subj)))
  expect_match(analysis_description(a), "correlation matrix")
})

test_that("Stan recovery is explicit, uses the original responses and retains failure reasons", {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(.6, .73), chance = .5, subj_sd = .8, item_sd = .7, slope_sd_ratio = 0)
  sp <- specify_target(g, "method", "logit")
  expect_error(specify_target(g, "method", engine = "cpp_laplace",
    control = target_control(laplace_failure = "stan_hmc")), "regularized|bayes_laplace")
  a <- null_target_spec(sp)
  sc <- generate_design_schedule(d, 12, 8)
  cc <- prepare_cpp_schedule_cache(a, sc)
  stream <- validation_streams(8602500L, 512L)$null[[4]]
  dat <- with_rng_stream(stream, simulate_fast_y_keep(cc))
  original <- fit_via_cpp_cached(dat, cc, a, TRUE, "intercept_only", FALSE)
  expect_identical(original$status, "joint_score_not_converged")
  a$laplace_failure <- "stan_hmc"
  local_mocked_bindings(fit_via_stan_hmc = function(df, X, Z_s, Z_i, Z_t, chance, ...) {
    expect_identical(df$y, dat$y)
    expect_equal(nrow(X), 96L)
    expect_equal(chance, .5)
    make_failed_fit("mcmc_not_converged", "diagnostic failure")
  })
  retry <- with_rng_stream(stream, execute_single_replication(
    a, sc, cc, a$engine, "intercept_only", FALSE, FALSE))
  expect_identical(retry$initial_status, original$status)
  expect_identical(retry$action, "stan_hmc")
  expect_false(retry$primary$converged)
  expect_identical(retry$primary$status, "mcmc_not_converged")
})

test_that("legacy rankings work without engine metadata and affected fits cannot be pooled", {
  old <- list(search_meta = list(simulation_version = 7L))
  why <- function(...) diagnose_saved_plan_incompatibility(old, list(list(...)))
  expect_length(why(criterion = "power"), 0)
  expect_length(why(engine = "bayes_laplace"), 0)
  expect_match(why(engine = "cpp_laplace"), "original fit status")
  expect_match(why(engine = "lme4"), "original fit status")
  expect_match(why(engine = "bayes_laplace", corr_density = "matrix"), "original fit status")
})

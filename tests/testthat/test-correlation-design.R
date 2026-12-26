cor_example <- function(rho = .35, chance = 1/3, engine = "bayes_laplace") {
  d <- design_crossed(list(method = c("A", "B")))
  g <- calibrate_dgp(d, c(.60, .70), chance = chance, subj_sd = c(.8, .32),
                     item_sd = c(.6, .28), slope_sd_ratio = 0, corr_structure = rho)
  specify_target(g, "method", "logit", analysis_re = "maximal", engine = engine,
                 prob_se_method = "joint_delta")
}

test_that("a repeat preserves both random-effect identities and the assigned cell", {
  des <- design_crossed(list(method = c("A", "B")), items_per_subject = 4L,
                        participant_dropout = .1, attrition = .1, item_seed = 12L)
  row <- data.frame(n_subj = 12L, n_item = 8L, repeats = 3L)
  sc <- correlation_schedule(des, row)
  expect_silent(check_schedule_key(sc))
  tr <- sc$trials
  expect_equal(sc$n_trials_expected, round(144 * .81))
  expect_equal(sort(tr$trial_id), seq_len(144))
  expect_true(all(table(tr$subj_id) == 12))
  for (nm in c("subj_id","item_id","cell_id"))
    expect_equal(tr[[nm]], rep(tr[[nm]][1:48], 3))
  expect_equal(unname(covariance_support(tr, des, "maximal")), c(6,6))
  tr$item_id <- tr$subj_id
  expect_equal(unname(covariance_support(tr, des, "maximal")), c(3,6))
})

test_that("one presentation reproduces validation and the optimizer restores the RNG", {
  s <- cor_example()
  grid <- data.frame(n_subj = 24L, n_item = 12L, repeats = c(1L, 2L))
  set.seed(93)
  before <- .Random.seed
  p <- optimize_correlation(s, grid, .25, nsim = 4, seed = 602, keep_estimates = TRUE)
  expect_identical(.Random.seed, before)
  ref <- validate_design_point(s, 24, 12, nsim = 4, seed = 602, keep_estimates = TRUE)
  a <- p$results[p$results$id == 1, ]
  expect_equal(a$detection, ref$detection)
  expect_equal(a$coverage, ref$coverage)
  expect_equal(p$estimates$beta[5:8], attr(ref,"validation_settings")$estimates$planned$estimate)
  expect_equal(p$designs$trials, c(288,576))
  expect_null(p$optimal)
  expect_false(p$minimum_certified)
  f <- tempfile()
  saveRDS(p, f)
  expect_equal(readRDS(f), p)
})

test_that("paired precision, joint power and failure denominators are distinct", {
  s <- cor_example()
  x <- data.frame(valid = c(TRUE,TRUE,TRUE,FALSE), beta = c(.8,0,.8,NA), se = .1,
    subj = c(.35,.35,-.4,NA), item = c(-.4,.35,.35,NA))
  x$subj_lo <- x$subj - .1
  x$subj_hi <- x$subj + .1
  x$item_lo <- x$item - .1
  x$item_hi <- x$item + .1
  truth <- correlation_truth(s)
  calc <- function(x, w = NULL)
    correlation_summary(x, s, truth, c(subj = .25, item = .25), w)
  a <- calc(x)
  expect_equal(c(a$valid,a$detection,a$subj_accuracy,a$item_accuracy,a$accuracy,a$joint),
               c(.75,.5,.5,.5,.25,0))
  expect_equal(a$subj_coverage, 2/3)
  expect_equal(calc(x,c(item=.1,subj=.3))$accuracy, 0)
  x$valid[] <- FALSE
  b <- calc(x)
  expect_equal(b$accuracy, 0)
  expect_true(is.na(b$item_coverage))
  both <- data.frame(condition=c("null","planned"),rbind(a,b))
  checks <- correlation_checks(both,s,.8,.8,.9,.1,.025)
  expect_equal(checks$denominator[checks$metric == "subj_coverage"], 0)
  expect_equal(checks$status[checks$metric == "coverage"], "indeterminate")
  expect_equal(checks$hi[checks$metric=="accuracy"],unname(stats::binom.test(0,4)$conf.int[2]))
})

test_that("the Fisher interval uses all covariances for a nonadjacent slope", {
  S <- matrix(c(4,.1,-.4,.1,1,.2,-.4,.2,.5), 3, 3)
  x <- c(0, 0, S[upper.tri(S,diag=TRUE)])
  V <- diag(seq_along(x)) / 1000 + .0001
  fn <- function(x) atanh(x[6] / sqrt(x[3]*x[8]))
  D <- diag(length(x))*1e-6
  g <- apply(D,1,function(d) (fn(x+d)-fn(x-d))/2e-6)
  se <- sqrt(drop(t(g) %*% V %*% g))
  expect_equal(unname(rho_interval(S,3,V,2,1.96)),
    tanh(fn(x) + c(0,-1,1)*1.96*se), tolerance = 1e-8)
  expect_true(all(is.na(rho_interval(matrix(1,2,2),2,V,2,1.96))))
})

test_that("all scenarios must pass and a cheaper unresolved choice prevents a minimum claim", {
  grid <- data.frame(n_subj=c(10,20,30),n_item=10,repeats=1,id=1:3,
                     cost=c(5,4,6),trials=c(100,200,300))
  tests <- data.frame(id = rep(1:3,2),status=c("pass","indeterminate","pass","fail","pass","pass"))
  fit <- rank_correlation_designs(grid,tests)
  expect_equal(fit$optimal$id,3)
  expect_false(fit$minimum_certified)
  tests$status[2] <- "fail"
  expect_true(rank_correlation_designs(grid,tests)$minimum_certified)
  tests$status[4] <- "pass"
  expect_equal(rank_correlation_designs(grid,tests)$optimal$id,1)
})

test_that("scenario limits, undefined targets and unsupported specifications are checked", {
  grid <- data.frame(n_subj=16,n_item=12,repeats=1)
  s <- cor_example()
  v <- optimize_correlation(list(plus=s,zero=cor_example(0)),grid,c(subj=.25,item=.2),
    max_width=1, joint_min=.75, min_coverage=.9, max_type1=.1, nsim=3)
  expect_equal(nrow(v$checks),18)
  expect_equal(v$settings$tail_probability,.05/36)
  expect_equal(v$results$subj_truth,c(.35,.35,0,0))
  expect_error(optimize_correlation(s,grid,c(subj=.1),nsim=2),"max_error")
  expect_error(optimize_correlation(s,rbind(grid,grid),.2),"unique")
  expect_error(optimize_correlation(s,transform(grid,repeats=1.5),.2),"integers")
  expect_error(optimize_correlation(s,grid,.2,costs=c(1,0,0)),"costs")
  s$analysis_re <- "uncorrelated"
  expect_error(optimize_correlation(s,grid,.2),"maximal")
  z <- cor_example()
  z$dgp$Sigma_item[2,2] <- 0
  expect_error(optimize_correlation(z,grid,.2),"positive")
})

test_that("joint logit differentiation resolves tiny conditional gains on repeated data", {
  sp <- cor_example(chance = 0)
  sc <- correlation_schedule(sp$dgp$design, data.frame(n_subj=96L,n_item=96L,repeats=4L))
  cc <- prepare_cpp_schedule_cache(sp,sc)
  dat <- with_rng_stream(validation_streams(268101L,1L)$planned[[1]],simulate_fast_y_keep(cc))
  f <- fit_via_cpp_cached(dat,cc,sp,TRUE,"maximal",FALSE)
  expect_true(f$converged, info = f$status)
  expect_true(all(is.finite(f$joint_vcov)))
  old <- list(search_meta = list(simulation_version = 8L))
  expect_match(diagnose_saved_plan_incompatibility(old,list(sp)), "conditional likelihood")
  expect_length(diagnose_saved_plan_incompatibility(old,list(cor_example())), 0L)
})

test_that("a reduced model cannot claim to have estimated a zero correlation", {
  s <- cor_example(.35, 0, "cpp_laplace")
  s$on_singular <- "reduce_corr"
  p <- optimize_correlation(s, data.frame(n_subj=48,n_item=24,repeats=1),
    max_error=2, nsim=5, seed=8602200L, keep_estimates=TRUE)
  e <- p$estimates
  reduced <- e$action == "reduce_corr"
  expect_true(any(reduced & e$valid))
  expect_true(all(is.na(e$subj[reduced]) & is.na(e$item[reduced])))
  expect_equal(p$results$accuracy[2], mean(!reduced[e$condition == "planned"]))
})

test_that("different error and coverage criteria have the right simultaneous bounds", {
  s <- cor_example()
  a <- data.frame(n_subj=12,n_item=8,repeats=1)
  p <- optimize_correlation(s,a,.2,nsim=3L,joint_min=.7)
  expect_equal(p$settings$tail_probability,.05/10)
  expect_equal(nrow(p$checks),5L)
  expect_equal(p$checks$hi[1], unname(stats::binom.test(p$checks$hits[1],3,
    conf.level=.99)$conf.int[2]))
})

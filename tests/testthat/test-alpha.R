test_that("each threshold agrees with a separate fixed validation on the same draws", {
  d <- design_crossed(list(method=c("A","B")), order_seed=18)
  g <- calibrate_dgp(d,c(.4,.6),subj_sd=.5,item_sd=.3,
                     trial_process=trial_process(carryover=c(B=.25,A=0)))
  limits <- c(min_valid_rate=.9,min_coverage=.5,max_null_detection=.4)
  run <- function(a,scale,keep=FALSE) validate_design_point(
    specify_target(g,"method",scale,alpha=a,prob_se_method="joint_delta"),
    16,12,nsim=30,seed=77987,limits=limits,keep_estimates=keep)
  for (scale in c("logit","pp","prob")) {
    v <- run(.05,scale,TRUE)
    x <- compare_alpha(v,c(.1,.05),beta_ratio=4)
    y <- run(.10,scale)
    expect_equal(x$alpha,c(.05,.10))
    expect_equal(x$false_positive,c(v$detection[1],y$detection[1]))
    expect_equal(x$power,c(v$detection[2],y$detection[2]))
    expect_equal(x$test_coverage,c(v$coverage[2],y$coverage[2]))
    expect_equal(x$coverage,rep(v$coverage[2],2))
    expect_equal(x$power_lo,c(v$detection_lo[2],y$detection_lo[2]))
    expect_equal(x$beta_hi,1-x$power_lo)
    expect_equal(x$objective,abs(1-x$power-4*x$false_positive))
    expect_null(attr(y,"validation_settings")$estimates)
  }
  f <- tempfile()
  saveRDS(v,f)
  expect_identical(compare_alpha(readRDS(f),c(.1,.05),beta_ratio=4),x)
  expect_error(compare_alpha(y,.05,4),"keep_estimates")
  expect_error(compare_alpha(v,.1,4,cost_ratio=2),"beta_ratio")
  expect_error(compare_alpha(v,.1,cost_ratio=2),"prior_null")
  expect_error(compare_alpha(v,c(.05,.05),4),"alpha")
  expect_error(compare_alpha(v,NA_real_,4),"alpha")
  expect_error(compare_alpha(v,1e-40,4),"alpha")
  attr(v,"validation_settings")$estimates$null$valid[1] <- FALSE
  expect_error(compare_alpha(v,.05,4),"unchanged")
})

test_that("a loss optimum, a ratio target and a feasible choice are distinct", {
  d <- design_crossed(list(m=c("A","B")))
  g <- calibrate_dgp(d,c(.4,.6),subj_sd=.4,item_sd=.3)
  sp <- specify_target(g,"m",power_min=.70)
  limits <- c(min_valid_rate=.9,min_coverage=.8,max_null_detection=.06)
  v <- validate_design_point(sp,16,12,nsim=2,limits=limits,keep_estimates=TRUE)
  # Deterministic z statistics with 0, 20 and 80 null hits per thousand.
  v$nsim <- v$n_valid <- rep(1000L,2)
  v$valid_rate <- v$coverage <- v$coverage_lo <- rep(1,2)
  s <- attr(v,"validation_settings")
  z <- function(a,b,c) data.frame(estimate=c(rep(3,a),rep(2.1,b),rep(1.7,c),rep(0,1000-a-b-c)),
                                  std_error=1,valid=TRUE)
  s$estimates <- list(null=z(0,20,60),planned=z(600,200,150))
  seal <- function(v,s) {
    attr(v,"validation_settings") <- s
    attr(v,"validation_key") <- glmmplanr:::validation_key(v,s)
    v
  }
  a <- c(.01,.05,.1)
  x <- compare_alpha(seal(v,s),a,beta_ratio=1)
  expect_equal(x$false_positive,c(0,.02,.08))
  expect_true(is.na(x$ratio[1]))
  expect_equal(x$power,c(.60,.80,.95))
  expect_equal(a[x$best_on_grid],.1)
  expect_equal(a[x$candidate],.05)
  y <- compare_alpha(seal(v,s),a,cost_ratio=4,prior_null=.5)
  expect_equal(y$objective,.5*(4*x$false_positive+x$beta))
  expect_equal(a[y$best_on_grid],.05)
  s$limits[["max_null_detection"]] <- .01
  expect_false(any(compare_alpha(seal(v,s),a,4)$candidate))
  s$estimates$planned$valid[1:100] <- FALSE
  v$n_valid[2] <- 900L
  v$valid_rate[2] <- .9
  expect_equal(compare_alpha(seal(v,s),.05,4)$power,.7)
  s$failure_policy <- "conditional"
  expect_equal(compare_alpha(seal(v,s),.05,4)$power,700/900)
  v$n_valid[2] <- 0L
  v$valid_rate[2] <- 0
  s$estimates$planned$valid[] <- FALSE
  empty <- compare_alpha(seal(v,s),.05,4)
  expect_true(is.na(empty$power))
  expect_false(empty$candidate || empty$best_on_grid)
})

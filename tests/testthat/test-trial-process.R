test_that("lapse mixes with the specified response and retains attentive inputs", {
  d <- design_crossed(list(task=c("a","b")),order_seed=9)
  s <- generate_design_schedule(d,16,12)
  g <- calibrate_dgp(d,c(.6,.7),1/3,.6,.5,trial_process=trial_process(lapse=.05))
  w <- cell_contrast_weights(d,"task")
  expect_equal(true_prob_effect(g,w),.10)
  expect_equal(true_prob_effect(g,w,schedule=s),.095)
  expect_equal(true_prob_effect(g,c(0,1),schedule=s),.95*.7+.05/3)
  expect_equal(sensitivity_dgps(g)[[1]]$trial_process,g$trial_process)
  expect_equal(scenario_dgps(g,"task",8)[[1]]$trial_process,g$trial_process)
  expect_error(trial_process(lapse=1),"lapse")
  expect_error(trial_process(lapse_prob=-1),"probability")
  expect_error(trial_process(linear=NA),"finite")
  expect_error(calibrate_dgp(d,c(.6,.7),1/3,.6,.5,trial_process=list()),"trial")
})

test_that("position-weighted truth matches independent integration and cached simulation", {
  d <- design_crossed(list(task=c("a","b")),order_seed=21,attrition=.1,participant_dropout=.1)
  s <- generate_design_schedule(d,16,12)
  tr <- s$trials
  g <- calibrate_dgp(d,c(.6,.7),1/3,.8,.5,
    trial_process=trial_process(-.05,.001,"absolute",c(.01,.1),.25))
  w <- cell_contrast_weights(d,"task")
  mu <- g$mu_cells[tr$cell_id]
  x <- tr$trial_position-1
  lapse <- .01+.09*x/11
  pr <- vapply(mu-.05*x+.001*x^2,function(u)
    integrate(function(z) (1/3+2/3*plogis(u+sqrt(.89)*z))*dnorm(z),-Inf,Inf,rel.tol=1e-10)$value,0.)
  expected <- sum(w*tapply((1-lapse)*pr+lapse*.25,tr$cell_id,mean))
  expect_equal(true_prob_effect(g,w,schedule=s),expected,tolerance=1e-8)
  sp <- specify_target(g,"task","pp",prob_se_method="joint_delta")
  cache <- glmmplanr:::prepare_cpp_schedule_cache(sp,s)
  set.seed(39)
  a <- simulate_dgp_data(g,s)
  set.seed(39)
  b <- glmmplanr:::simulate_fast_y_keep(cache)
  expect_identical(a$y,b$y)
  expect_identical(a$trial_position,tr$trial_position[b$keep])
  v <- validate_design_point(sp,16,12,nsim=3)
  expect_equal(v$true_target,c(0,100*expected), tolerance=1e-7)
  ev <- evaluate_design_point(sp,16,12,nsim=3)
  expect_equal(ev$prob_diff_true_pp,100*expected)
  plan <- optimize_sample_size(sp, c(16,24),c(12,16),method="grid",nsim_final=3L,verbose=FALSE,
    workers=1L,control=optimize_control(nsim_sensitivity=0L,nsim_topup=0L))
  expect_equal(subset(plan$verified,n_subj==16 & n_item==12)$prob_diff_true_pp,100*expected)
  expect_match(report_plan(plan,FALSE),"attentive")
  expect_equal(synthesis_effect(plan)$generating_value,plan$optimal$prob_diff_true_pp)
})

test_that("no-op settings reproduce the same generated observations", {
  d <- design_crossed(list(task=c("a","b")))
  g <- calibrate_dgp(d,c(.4,.6),subj_sd=.4,item_sd=.5)
  set.seed(123)
  a <- simulate_dgp_data(g,n_subj=24,n_item=16)
  g$trial_process <- trial_process()
  set.seed(123)
  expect_identical(simulate_dgp_data(g,n_subj=24,n_item=16),a)
})

test_that("scheduled lapse rates can preclude zero for an asymmetric contrast", {
  d <- design_crossed(list(task=c("a","b")))
  g <- calibrate_dgp(d,c(.4,.5),subj_sd=.6,item_sd=.3,trial_process=trial_process(lapse=.8))
  ctrl <- target_control(contrast_weights=c(a=-1,b=2))
  sp <- specify_target(g,"task","pp",prob_se_method="joint_delta",control=ctrl)
  expect_error(validate_design_point(sp,12,12,nsim=2),"outside the attainable")
  prec <- specify_target(g,"task","pp","ci_width",ci_width=40,prob_se_method="joint_delta",control=ctrl)
  r <- evaluate_sequential_design(prec,c(12,24),12,nsim=2)
  expect_equal(summary(r)$condition,"planned")
  expect_equal(summary(r)$true_target,52)
})

test_that("surrogate exploration separates trial processes and retains feasible run sizes", {
  d <- design_crossed(list(task=c("A","B")),order_seed=12)
  g <- calibrate_dgp(d,c(.4,.6),subj_sd=.5,item_sd=.45)
  f <- calibrate_dgp(d,c(.4,.6),subj_sd=.5,item_sd=.45,trial_process=trial_process(lapse=.6))
  sp <- specify_target(g,"task","pp",prob_se_method="joint_delta")
  expect_false(glmmplanr:::dgp_is_equivalent(g,f))
  for (process in list(trial_process(.1),trial_process(quadratic=-.2),
                       trial_process(lapse=.6,lapse_prob=.25),trial_process(lapse=.6,position="absolute"))) {
    altered <- f
    altered$trial_process <- process
    expect_false(glmmplanr:::dgp_is_equivalent(f,altered))
  }
  p <- optimize_sample_size(sp,c(12,24),c(8,16),scenarios=list(standard=g,lapse=f),
    method="surrogate_gp",nsim_final=4,seed=234,workers=1,verbose=FALSE,
    control=optimize_control(n_eval_init=5,n_eval_adapt=1,nsim_init=3,n_verify=1,nsim_sensitivity=0))
  e <- p$robust$exploratory_evaluations
  expect_true(nrow(e$lapse)>0 && all(abs(e$lapse$prob_diff_true_pp-8)<1e-7))
  expect_true(all(abs(e$standard$prob_diff_true_pp-20)<1e-7))

  d <- design_crossed(list(task=c("A","B")),"between_subj",order_seed=17,max_run=8)
  sp <- specify_target(calibrate_dgp(d,c(.45,.55),subj_sd=.4,item_sd=.4),"task","pp",
                       prob_se_method="joint_delta")
  run <- function(items) optimize_sample_size(sp,12,items,method="grid",workers=1,nsim_final=2,
    verbose=FALSE,control=optimize_control(nsim_sensitivity=0))
  p <- run(c(8,10))
  expect_equal(p$verified$n_item,8L)
  expect_equal(p$search_meta$excluded_max_run$n_item,9:10)
  expect_error(run(10),"max_run")
})

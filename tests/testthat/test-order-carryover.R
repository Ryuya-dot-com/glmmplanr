test_that("order checks count scheduled predecessors within people and blocks", {
  d <- design_crossed(list(method = c("restudy","retrieval")), order_seed = 2026,
                      position_balance = TRUE, max_run = 2, block_size = 8)
  s <- generate_design_schedule(d,48,24)
  x <- check_order(s)
  expect_true(all(x$position == 24))
  expect_equal(as.vector(x$transitions), c(126,426,426,126))
  expect_equal(as.vector(x$starts), c(24,24))
  expect_identical(rownames(x$transitions), c("restudy","retrieval"))
  s$trials <- s$trials[rev(seq_len(nrow(s$trials))),]
  expect_identical(check_order(s), x)
  y <- check_order(s,TRUE)
  expect_equal(as.vector(y$transitions), c(100,404,404,100))
  expect_equal(as.vector(y$starts), c(72,72))
  expect_error(check_order(s,1),"reset_by_block")
  s$trials$block_id[1] <- 99
  expect_error(check_order(s),"changed")
  single <- generate_design_schedule(design_crossed(list()), 1, 1)
  expect_equal(sum(check_order(single)$transitions), 0)
  expect_equal(sum(check_order(single)$starts), 1)
})

test_that("matrix shifts follow named previous and current cells, even with interleaved rows", {
  d <- design_crossed(list(task = c("A","B")), block_size = 3)
  s <- generate_design_schedule(d,8,12)
  h <- matrix(c(-.2,.4,.1,-.3),2,dimnames=list(c("B","A"),c("A","B")))
  g <- calibrate_dgp(d,c(.55,.65),1/3,.5,.4,
    trial_process=trial_process(-.1,lapse=c(0,.05),carryover=h,reset_by_block=TRUE))
  t <- s$trials
  pos <- (t$trial_position-1)/11
  shift <- -.1*pos
  for (i in which(t$trial_position %% 3 != 1)) {
    prev <- which(t$subj_id==t$subj_id[i] & t$trial_position==t$trial_position[i]-1)
    shift[i] <- shift[i]+h[as.character(t$task[prev]),as.character(t$task[i])]
  }
  expect_equal(glmmplanr:::trial_adjustments(g,t)$shift,shift)
  mu <- unname(g$mu_cells[t$cell_id])+shift
  p <- vapply(mu,function(u) integrate(function(z)
    (1/3+2/3*plogis(u+sqrt(.41)*z))*dnorm(z),-Inf,Inf,rel.tol=1e-10)$value,0.)
  expected <- as.numeric(diff(tapply((1-.05*pos)*p+.05*pos/3,t$cell_id,mean)))
  expect_equal(true_prob_effect(g,c(-1,1),schedule=s),expected,tolerance=1e-8)
  sp <- specify_target(g,"task","pp",prob_se_method="joint_delta")
  v <- validate_design_point(sp,8,12,nsim=3)
  expect_equal(v$true_target,c(0,100*expected),tolerance=1e-7)
  expect_match(report_plan(v,FALSE),"B to A = -0.2")
  expect_match(report_plan(v,FALSE),"resets each block")
  expect_error(trial_process(carryover=c(.2,0)),"carryover")
  expect_error(trial_process(carryover=c(A=0,A=1)),"carryover")
  expect_error(trial_process(carryover=c(A=0,B=Inf)),"carryover")
  expect_error(trial_process(carryover=matrix(0,2,2)),"carryover")
  expect_error(calibrate_dgp(d,c(.55,.65),subj_sd=.5,item_sd=.4,
    trial_process=trial_process(carryover=c(A=1,C=0))),"every design cell")
})

test_that("history-specific shifts survive cached simulation and cumulative looks", {
  d <- design_crossed(list(task=c("A","B")),order_seed=2026,position_balance=TRUE,max_run=2)
  s <- generate_design_schedule(d,16,12)
  g <- calibrate_dgp(d,c(.4,.6),subj_sd=.6,item_sd=.4,
                     trial_process=trial_process(carryover=c(B=.5,A=0)))
  sp <- specify_target(g,"task","pp",prob_se_method="joint_delta")
  cache <- glmmplanr:::prepare_cpp_schedule_cache(sp,s)
  set.seed(719)
  y <- simulate_dgp_data(g,s)$y
  set.seed(719)
  expect_identical(glmmplanr:::simulate_fast_y_keep(cache)$y,y)
  x <- suppressWarnings(evaluate_sequential_design(sp,c(8,16),12,nsim=2))
  p <- x$true_target_by_look
  expect_equal(p$true_target[p$condition=="planned"], vapply(c(8,16),function(n)
    100*true_prob_effect(g,c(-1,1),schedule=generate_design_schedule(d,n,12)),0.),tolerance=1e-7)
  expect_equal(tail(p$true_target[p$condition=="null"],1),0,tolerance=1e-8)
  expect_true(any(!x$boundaries$can_stop))
  expect_true(x$boundaries$can_stop[2])
  direct <- glmmplanr:::schedule_target(specify_target(g,"task","logit"),s)
  h0 <- glmmplanr:::null_target_spec(direct)
  expect_equal(h0$true_beta,0)
  expect_lt(h0$true_prob_diff_pp, -1)
  expect_false(glmmplanr:::dgp_is_equivalent(g,calibrate_dgp(d,c(.4,.6),subj_sd=.6,item_sd=.4)))
})

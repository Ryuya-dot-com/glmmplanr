history_target <- function(..., rho = .35, floor = 1/3) {
  d <- design_crossed(list(method = c("A","B")), ...)
  g <- calibrate_dgp(d, c(.6,.7), chance = floor, subj_sd = c(.8,.32), item_sd = c(.6,.28),
                     slope_sd_ratio = 0, corr_structure = rho)
  specify_target(g, "method", "logit", analysis_re = "maximal", engine = "bayes_laplace")
}

test_that("burden is a constraint on each assigned participant before missingness", {
  sp <- history_target(items_per_subject = 8, participant_dropout = .5, item_seed = 74)
  h <- repetition_process(.3,.1,-.2,1,10)
  g <- data.frame(n_subj = 24L, n_item = 16L, repeats = c(2,3))
  p <- optimize_correlation(sp,g,.25,history = h,max_responses = 16,nsim = 2, keep_estimates = TRUE)
  expect_equal(p$designs$per_participant, c(16,24))
  expect_equal(p$settings$tail_probability, .05/8)
  expect_equal(p$checks$metric[p$checks$id==2], "responses")
  expect_equal(p$designs$status[2], "fail")
  expect_true(all(p$estimates$id == 1))
  expect_true(all(p$estimates$nobs %% 16 == 0))
  all_out <- optimize_correlation(sp,g,.25,max_responses = 15,nsim = 1)
  expect_null(all_out$optimal)
  expect_null(all_out$results)
  expect_false(all_out$minimum_certified)
  expect_error(optimize_correlation(sp,g,.25,max_responses = 1.2), "positive integer")
  expect_error(optimize_correlation(history_target(attrition = .1),g,.25,history = h), "complete")
})

test_that("history follows the pair and clock through reordering and never crosses people", {
  sp <- history_target(order_seed = 57)
  d <- sp$dgp$design
  set.seed(87)
  before <- .Random.seed
  sc <- repeated_schedule(d, 16, 12, 3)
  expect_identical(.Random.seed, before)
  expect_identical(sc, repeated_schedule(d,16,12,3))
  expect_silent(check_schedule_key(sc))
  tr <- sc$trials
  expect_identical(sort(tr$trial_id), seq_len(576))
  expect_true(all(table(tr$subj_id,tr$item_id) == 3))
  h <- repetition_process(.32,.16,-.15,1,72)
  cc <- repetition_cache(prepare_cpp_schedule_cache(sp,sc),tr,h)
  prev <- cc$history$prev
  j <- which(prev>0)
  gap <- tr$trial_position[j] - tr$trial_position[prev[j]]
  expect_true(all(gap > 0))
  expect_gt(length(unique(gap)), 2)
  expect_equal(tr$subj_id[j],tr$subj_id[prev[j]])
  expect_equal(tr$item_id[j],tr$item_id[prev[j]])
  expect_equal(tr$cell_id[j],tr$cell_id[prev[j]])
  expect_equal(cc$history$terms[,1],log2(ceiling(tr$trial_position/12)))
  data <- with_rng_stream(94, simulate_fast_y_keep(cc))
  expect_true(all(data$history_terms[prev==0,"memory"] == 0))
  expect_equal(data$history_terms[j,"memory"], (data$y[prev[j]] - .5) * 2^(-gap/72))
  expect_equal(data$history_terms[,"fatigue"], (tr$trial_position-1)/100)
  ix <- rev(seq_len(nrow(tr)))
  sc$trials <- tr[ix,]
  alt <- repetition_cache(prepare_cpp_schedule_cache(sp,sc),sc$trials,h)
  expect_equal(ix[alt$history$prev[order(ix)[j]]], prev[j])
})

test_that("the dynamic likelihood uses no future response and the correct covariance offsets", {
  sp <- history_target(order_seed = 749)
  sc <- repeated_schedule(sp$dgp$design,48,24,3)
  h <- repetition_process(.32,.16,-.15,1,72)
  cc <- repetition_cache(prepare_cpp_schedule_cache(sp,sc),sc$trials,h)
  stream <- validation_streams(913471L,1L)$planned[[1]]
  dat <- with_rng_stream(stream,simulate_fast_y_keep(cc))
  f <- fit_via_cpp_cached(dat,cc,sp,TRUE,"maximal",FALSE)
  expect_true(f$converged)
  expect_length(f$beta_full,6)
  expect_equal(dim(f$joint_vcov), c(12,12))
  # Independent TMB objective, using Fisher coordinates and a joint Hessian.
  expect_equal(f$est,.35712818,tolerance=1e-4)
  expect_equal(f$se,.1984734, tolerance=1e-4)
  g <- data.frame(n_subj=48,n_item=24,repeats=3)
  p <- optimize_correlation(sp,g,.25,history=h,max_responses=72,nsim=1,seed=913471L,keep_estimates=TRUE)
  x <- p$estimates[2,]
  expect_equal(x$beta,f$est)
  expect_equal(x$memory,f$beta_full[6])
  expect_equal(x$subj_lo,-.5541732,tolerance=1e-4)
  expect_equal(x$item_hi,.7319057,tolerance=1e-4)
  expect_equal(x$item,cov2cor(f$Sigma_item)[1,2])
  expect_equal(x$subj,cov2cor(f$Sigma_subj)[1,2])
  changed <- cc
  changed$history$fit_decay <- cc$history$decay^3
  other <- with_rng_stream(stream,simulate_fast_y_keep(changed))
  expect_identical(other$y,dat$y)
  expect_false(isTRUE(all.equal(other$history_terms,dat$history_terms)))
  changed$history$adjust <- FALSE
  omitted <- with_rng_stream(stream,simulate_fast_y_keep(changed))
  expect_identical(omitted$y,dat$y)
  expect_null(omitted$history_terms)
  dat$history_terms[,"memory"] <- dat$history_terms[,"learning"]
  expect_equal(fit_via_cpp_cached(dat,cc,sp,TRUE,"maximal",FALSE)$status, "history_rank_deficient")
})

test_that("single exposures, null effects and scenario assumptions are kept distinct", {
  h <- repetition_process(.3,.1,-.1,.8,24)
  expect_error(repetition_process(0,0,0,1,0),"half-lives")
  expect_error(repetition_process(0,0,0,1,20,fit_half_life=NA_real_),"half-lives")
  g <- data.frame(n_subj=24,n_item=12,repeats=1)
  sp <- history_target(order_seed=57)
  expect_error(optimize_correlation(sp,g,.25,history=list(wrong=h)), "named process")
  settings <- list(early=h,late=repetition_process(.2,.4,-.2,1,48))
  p <- optimize_correlation(list(early=sp,late=sp),g,.25,nsim=2,history=rev(settings),keep_estimates=TRUE)
  expect_identical(p$settings$history,settings)
  expect_true(all(is.na(p$estimates$memory)))
  expect_true(all(is.na(p$estimates$learning)))
  expect_true(any(is.finite(p$estimates$fatigue)))
  f <- tempfile()
  saveRDS(p,f)
  expect_equal(readRDS(f),p)
})

test_that("recorded paths reproduce the planned fit without using any generating shift", {
  sp <- history_target(order_seed=749)
  s <- repeated_schedule(sp$dgp$design,48,24,3)
  h <- repetition_process(.32,.16,-.15,1,72)
  cc <- repetition_cache(prepare_cpp_schedule_cache(sp,s),s$trials,h)
  dat <- with_rng_stream(validation_streams(913471L,1L)$planned[[1]], simulate_fast_y_keep(cc))
  tr <- s$trials
  tr$y <- dat$y
  a <- fit_repeated_responses(sp,s,tr,h)
  b <- fit_repeated_responses(sp,s,tr[rev(seq_len(nrow(tr))),],repetition_process(2,-1,.7,-2,36,72))
  expect_equal(a,b)
  expect_true(a$valid)
  expect_equal(a$memory,1.30890256,tolerance=1e-4)
  expect_equal(a$beta,.35712818,tolerance=1e-4)
  expect_equal(a$item_hi,.7319057,tolerance=1e-4)
  expect_error(fit_repeated_responses(sp,s,tr[-1,],h),"one row")
  bad <- tr
  bad$schedule_id <- "another"
  expect_error(fit_repeated_responses(sp,s,bad,h),"schedule_id")
  tr$y[1] <- NA_integer_
  expect_error(fit_repeated_responses(sp,s,tr,h),"complete")
  tr$y[tr$subj_id==tr$subj_id[1]] <- NA
  expect_equal(fit_repeated_responses(sp,s,tr,h)$nobs,47*24*3)
})

test_that("zero history reproduces the stationary law for a fixed order", {
  sp <- history_target()
  sc <- repeated_schedule(sp$dgp$design, 24, 16, 3)
  cc <- prepare_cpp_schedule_cache(sp,sc)
  h <- repetition_process(0,0,0,0,32,adjust=FALSE)
  a <- with_rng_stream(12,simulate_fast_y_keep(cc))
  b <- with_rng_stream(12,simulate_fast_y_keep(repetition_cache(cc,sc$trials,h)))
  expect_identical(a$y,b$y)
  expect_equal(correlation_fit(sp,sc,cc,a),correlation_fit(sp,sc,cc,b))
})

test_that("the stalled joint score fixture returns a checked estimate under the same model", {
  sp <- null_target_spec(history_target(order_seed=749))
  row <- data.frame(n_subj=96L,n_item=96L,repeats=3L)
  r <- correlation_block(list(row=row,spec=sp,history=repetition_process(.32,.16,-.15,1,72),
    streams=validation_streams(913471L,4)$null[4],condition="null",rep_idx=4L))
  expect_true(r$valid)
  expect_equal(r$status,"converged")
  expect_equal(r$beta,-.09920596,tolerance=1e-4)
  expect_equal(r$se,.07945326,tolerance=1e-4)
  expect_equal(r$memory,.914187,tolerance=1e-4)
})

test_that("all conditions per pair count towards the cap", {
  sp <- history_target(allocation="crossed",order_seed=715)
  grid <- data.frame(n_subj=16,n_item=12,repeats=2)
  h <- repetition_process(.3,.2,-.1,1,12)
  p <- optimize_correlation(sp,grid,.25,history=h,max_responses=47,nsim=1)
  expect_equal(p$designs$per_participant,48)
  expect_null(p$results)
  sc <- repeated_schedule(sp$dgp$design,16,12,2)
  cc <- repetition_cache(prepare_cpp_schedule_cache(sp,sc),sc$trials,h)
  expect_equal(length(cc$history$rows),4)
  expect_true(all(table(sc$trials$subj_id,sc$trials$item_id)==4))
})

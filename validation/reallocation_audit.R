# Checks against individual draws, an independently generated first response vector
# for every cell, and the unrounded probabilities from the two one-sided tests.
source("validation/reallocation_results.R")

replay <- function(b) {
  a <- b$arm
  cfg <- sensitivity_setup(a)
  cc <- cfg$cache
  seed <- streams(a)[[1]]
  y <- glmmplanr:::with_rng_stream(seed,glmmplanr:::simulate_fast_y_keep(cc))
  # Use the effect code and SDs directly, independently of cached Z and Cholesky factors.
  stopifnot(abs(ref3$chance-1/3)<1e-12)
  mu <- cfg$sp$dgp$mu_cells
  code <- cc$cell_id-1.5
  response <- glmmplanr:::with_rng_stream(seed,{
    u <- rnorm(a$people)*ref3$subj_sd
    slope_u <- rnorm(a$people)*(.35*ref3$subj_sd)
    v <- rnorm(a$words)*ref3$item_sd
    slope_v <- rnorm(a$words)*(.35*ref3$item_sd)
    eta <- mu[cc$cell_id]+u[cc$sid]+v[cc$iid]+code*(slope_u[cc$sid]+slope_v[cc$iid])
    rbinom(a$total,1,(1+2*plogis(eta))/3)
  })
  stopifnot(all(y$y==response),is.null(y$keep))
  # Direct fit bypasses the evaluation wrapper. Check units and the first saved draw.
  fit <- glmmplanr:::fit_via_cpp_cached(y,cc,cfg$sp,TRUE,"uncorrelated",FALSE)
  valid <- glmmplanr:::valid_target_fit(fit$est,fit$se,isTRUE(fit$converged),
    fit$status,fit$prob_est,fit$prob_se,"pp")
  stopifnot(valid==b$draws$valid[1])
  if(valid) stopifnot(abs(100*fit$prob_est-b$draws$estimate[1])<1e-8,
                     abs(100*fit$prob_se-b$draws$std_error[1])<1e-8)
}

audit_stage <- function(stage,path) {
  x <- readRDS(file.path(path,paste0("reallocation_",stage,".rds")))
  a <- x$settings$arms
  tab <- read.csv(file.path(path,paste0("reallocation_",stage,".csv")),colClasses=c(delta="numeric"))
  stopifnot(isTRUE(all.equal(tab,recount_stage(stage,path),tolerance=1e-12,check.attributes=FALSE)))
  level <- switch(stage,search=.95,confirm=1-.05/20,compare=1-.05/12)
  for(i in seq_len(nrow(tab))) {
    r <- tab[i,]
    bs <- x$blocks[a$plan==r$plan & a$delta==r$delta]
    replay(bs[[1]])
    d <- do.call(rbind,lapply(bs,"[[","draws"))
    v <- d[d$valid,]
    p <- pmax(pnorm((v$estimate-5)/v$std_error),pnorm((-5-v$estimate)/v$std_error))
    k <- sum(p<.04)
    stopifnot(k==r$equivalent,nrow(v)==r$n_valid,r$n==nrow(d))
    check <- function(count,lo,hi) {
      ci <- binom.test(count,r$n,conf.level=level)$conf.int
      stopifnot(max(abs(ci-c(lo,hi)))<1e-12)
    }
    check(k,r$rate_lo,r$rate_hi)
    check(k+r$n-r$n_valid,r$worst_lo,r$worst_hi)
    check(nrow(v),r$valid_lo,r$valid_hi)
  }
  if(stage=="search") {
    ranked <- rank_plans(tab)
    saved <- read.csv(file.path(path,"reallocation_allocations.csv"))
    stopifnot(isTRUE(all.equal(saved,ranked,tolerance=1e-12,check.attributes=FALSE)))
    best <- head(subset(ranked,eligible),1L)
    choice <- read.csv(file.path(path,"reallocation_choice.csv"))
    stopifnot(identical(choice$plan,best$plan))
  }
  if(stage=="compare") {
    d <- read.csv(file.path(path,"reallocation_differences.csv"))
    stopifnot(isTRUE(all.equal(d,compare_plans(tab),tolerance=1e-12,check.attributes=FALSE)))
  }
  cat(stage,nrow(tab),"cells,",sum(a$n),"studies, max truth discrepancy (pp)",
      max(abs(vapply(x$blocks,function(b) b$truth-b$arm$delta,0.))),"\n")
  a
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  path <- if(length(args)) args[1] else "validation"
  which_stages <- if(length(args)>1) args[-1] else stages
  stopifnot(all(which_stages %in% stages))
  a <- do.call(rbind,lapply(which_stages,audit_stage,path=path))
  stopifnot(!anyDuplicated(c(a$seed,a$order_seed)),min(a$seed)>7260160L,
            all(a$order_seed==a$seed+10000000L))
  cat("Replayed one dataset per cell. Counts, exact intervals and seeds verified.\n")
}

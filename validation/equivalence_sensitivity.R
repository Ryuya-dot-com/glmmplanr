# Prespecified diagnostics only. Do not use these draws for screening or confirmation.
source("validation/equivalence_results.R")
cases <- c("low","high","person","word","both","missing","dropout",
           "AB","BA","AB_reset","AB_unshown","AB_missing")
variants <- function(choice) {
  a <- expand.grid(variant=cases,delta=screen_grid,block=1:4,stringsAsFactors=FALSE)
  a$people <- choice$people
  a$words <- choice$words
  a$seed <- 7250000L+seq_len(nrow(a))
  a$order_seed <- 10000000L+a$seed
  a$n <- 128L
  a
}

sensitivity_setup <- function(a) {
  v <- a$variant
  base <- switch(v,low=.45,high=.85,.65)
  labels <- c("restudy","retrieval")
  reset <- v=="AB_reset"
  history <- startsWith(v,"AB") || v=="BA"
  d <- design_crossed(list(method=labels),transition_balance=TRUE,order_seed=a$order_seed,
    block_size=if (reset) a$words/2,attrition=if (v %in% c("missing","AB_missing")) .1 else 0,
    participant_dropout=if(v=="dropout") .1 else 0)
  schedule <- generate_design_schedule(d,a$people,a$words)
  t <- schedule$trials
  if (v=="AB_unshown") {
    set.seed(a$seed+20000000L,kind="Mersenne-Twister")
    t <- t[runif(nrow(t))>=.10,]
    t$trial_position <- sequence(tabulate(t$subj_id))
    schedule$trials <- t
  }
  shift <- numeric(nrow(t))
  proc <- NULL
  if (history) {
    h <- matrix(0,2,2,dimnames=list(labels,labels))
    if (v=="BA") h[2,1] <- .4 else h[1,2] <- .4
    proc <- trial_process(carryover=h,reset_by_block=reset)
    idx <- which(t$trial_position > 1)
    if (reset) idx <- idx[t$block_id[idx]==t$block_id[idx-1L]]
    stopifnot(all(t$subj_id[idx]==t$subj_id[idx-1L]))
    shift[idx] <- h[cbind(t$cell_id[idx-1L],t$cell_id[idx])]
  }
  subject <- ref3$subj_sd*c(1,.35*(v %in% c("person","both")))
  item <- ref3$item_sd*c(1,.35*(v %in% c("word","both")))
  sd <- sqrt(sum((subject^2+item^2)*c(1,.25)))
  marginal <- function(eta) integrate(function(z)
    (1/3+2/3*plogis(eta+sd*z))*dnorm(z),-Inf,Inf,rel.tol=1e-11)$value
  freq <- vapply(1:2,function(j) mean(shift[t$cell_id==j]>.0),0.)
  avg <- function(x,j) (1-freq[j])*marginal(x)+freq[j]*marginal(x+.4)
  target <- c(base,base+a$delta/100)
  initial <- vapply(1:2,function(j) marginal(uniroot(function(x)
    avg(x,j)-target[j],c(-16,16),tol=1e-11)$root),0.)
  g <- calibrate_dgp(d,initial,ref3$chance,subject,item,corr_structure=0,
    trial_process=proc,control=calibrate_control(n_quad=85L))
  sp <- specify_target(g,"method","pp",prob_se_method="joint_delta")
  cache <- glmmplanr:::prepare_cpp_schedule_cache(sp,schedule)
  means <- vapply(1:2,function(j) avg(g$mu_cells[j],j),0.)
  truth <- 100*diff(means)
  stopifnot(max(abs(means-target))<.00001,abs(truth-a$delta)<.001,
    all(g$tau_subj==subject),all(g$tau_item==item))
  if (history) stopifnot(all(cache$adjustments$shift==shift))
  if (v!="AB_unshown") stopifnot(abs(100*true_prob_effect(g,sp$contrast_weights,
    estimand="marginal",schedule=schedule)-truth)<.001)
  list(sp=sp,cache=cache,truth=truth,initial=initial,means=means,freq=freq)
}

run_variant <- function(a) {
  cfg <- sensitivity_setup(a)
  modes <- if (cfg$sp$analysis_re=="uncorrelated") c("uncorrelated","intercept_only") else "intercept_only"
  seeds <- streams(a)
  raw <- lapply(seq_len(a$n),function(i) {
    y <- glmmplanr:::with_rng_stream(seeds[[i]],glmmplanr:::simulate_fast_y_keep(cfg$cache))
    do.call(rbind,lapply(modes,function(mode) {
      f <- glmmplanr:::fit_via_cpp_cached(y,cfg$cache,cfg$sp,TRUE,mode,FALSE)
      valid <- glmmplanr:::valid_target_fit(f$est,f$se,isTRUE(f$converged),f$status,
                                            f$prob_est,f$prob_se,"pp")
      data.frame(id=i,mode,nobs=y$nobs,est=100*f$prob_est,se=100*f$prob_se,
        status=if (valid) "" else paste(f$status,f$error_reason))
    }))
  })
  list(arm=a,calibration=cfg[c("truth","initial","means","freq")],draws=do.call(rbind,raw))
}

if (sys.nframe()==0L) {
  path <- commandArgs(TRUE)[1]
  a <- variants(read.csv(file.path(path,"equivalence_choice.csv")))
  blocks <- parallel::mclapply(seq_len(nrow(a)),function(i) {
    part <- run_variant(a[i,])
    cat(format(Sys.time(),"%T"),"variant",i,"of",nrow(a),"invalid",sum(nzchar(part$draws$status)),"\n")
    part
  },mc.cores=if (.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("EQUIV_CORES","8")),
    mc.set.seed=FALSE,mc.preschedule=FALSE)
  stopifnot(all(vapply(blocks,is.list,TRUE)))
  saveRDS(blocks,file.path(path,"equivalence_sensitivity.rds"))
}

# Source from the package root. See validation/README.md for the frozen stage sequence.
library(glmmplanr)
ref3 <- parameter_reference("3afc")
allocations <- data.frame(
  people = c(36,48,64,48,72,96,72,96,144,96,144,192,128,192,256),
  words  = c(32,24,18,48,32,24,64,48,32,72,48,36,72,48,36))
truths <- c(-7.5,-5.25,-5,-4.75,-2,0,2,4.75,5,5.25,7.5)
screen_grid <- c(-5,-2,0,2,5)
levels_pp <- c(.04,.05)

inside <- function(est,se,alpha,L=-5,U=5) {
  stopifnot(L < U, alpha > 0, alpha < .5)
  h <- qnorm(1-alpha)*se
  is.finite(est) & is.finite(se) & se > 0 & est-h > L & est+h < U
}

settings <- function(a) {
  d <- design_crossed(list(method = c("restudy","retrieval")),
    transition_balance=TRUE, order_seed=a$order_seed)
  g <- calibrate_dgp(d, c(.65,.65+a$delta/100), ref3$chance, ref3$subj_sd,
    ref3$item_sd,corr_structure=0,control=calibrate_control(n_quad=85L))
  spec <- specify_target(g,"method","pp",prob_se_method="joint_delta")
  s <- generate_design_schedule(d,a$people,a$words)
  stopifnot(spec$engine=="bayes_laplace",spec$analysis_re=="intercept_only",
    spec$prob_estimand=="marginal",all(spec$contrast_weights==c(-1,1)),
    abs(spec$true_prob_diff_pp-a$delta)<.001,
    all(check_order(s)$transitions==a$people*(a$words-1)/4))
  list(sp=spec, schedule=s, cache=glmmplanr:::prepare_cpp_schedule_cache(spec,s))
}

# Independent seed for each block, then disjoint response substreams within it.
streams <- function(a) {
  root <- glmmplanr:::allocate_stage_point_streams(a$seed,1L,1L,1L)[[1L]]
  glmmplanr:::derive_rep_substreams(root,a$n)
}

one_block <- function(a) {
  cfg <- settings(a)
  seeds <- streams(a)
  est <- se <- numeric(a$n)
  status <- rep("",a$n)
  for (i in seq_len(a$n)) {
    f <- glmmplanr:::with_rng_stream(seeds[[i]], {
      y <- glmmplanr:::simulate_fast_y_keep(cfg$cache)
      glmmplanr:::fit_via_cpp_cached(y,cfg$cache,cfg$sp,TRUE,"intercept_only",FALSE)
    })
    ok <- glmmplanr:::valid_target_fit(f$est,f$se,isTRUE(f$converged),f$status,
                                        f$prob_est,f$prob_se,"pp")
    est[i] <- 100*f$prob_est
    se[i] <- 100*f$prob_se
    if (!ok) status[i] <- paste(f$status,f$error_reason)
  }
  list(arm=a,est=est,se=se,status=status,schedule=cfg$schedule$schedule_id)
}

make_arms <- function(stage, choice=NULL) {
  ids <- switch(stage,pilot=c(1L,2L,3L,15L),screen=1:9,expand=10:15,confirm=choice$allocation)
  stopifnot(length(ids)>0L, all(ids %in% seq_len(nrow(allocations))))
  a <- expand.grid(allocation=ids,delta=if(stage=="confirm") truths else screen_grid,
    block=seq_len(switch(stage,pilot=1L,screen=2L,expand=2L,confirm=32L)))
  a <- cbind(a,allocations[a$allocation,])
  a$n <- if (stage=="pilot") 4L else 1024L
  a$seed <- switch(stage,pilot=7210000L,screen=7220000L,expand=7230000L,confirm=7240000L)+seq_len(nrow(a))
  a$order_seed <- a$seed + 10000000L
  rownames(a) <- NULL
  a
}

study <- function(stage,path) {
  choice <- if (stage=="confirm") read.csv(file.path(path,"equivalence_choice.csv"))
  if (stage=="confirm") stopifnot(nrow(choice)==1L,choice$alpha %in% levels_pp)
  arms <- make_arms(stage,choice)
  prefix <- paste0("equivalence_",stage)
  pieces <- file.path(path,paste0(prefix,"_blocks"))
  if (!dir.exists(pieces)) dir.create(pieces,recursive=TRUE)
  key <- list(code=unname(tools::md5sum("validation/equivalence_study.R")),
              ref=ref3,package=as.character(packageVersion("glmmplanr")),R=R.version.string,
              choice=choice,arms=arms)
  signature <- file.path(pieces,"settings.rds")
  if (file.exists(signature)) stopifnot(identical(key,readRDS(signature))) else saveRDS(key,signature)
  files <- file.path(pieces,sprintf("%03d.rds",seq_len(nrow(arms))))
  run <- function(i) {
    if (!file.exists(files[i])) {
      part <- one_block(arms[i,])
      tmp <- paste0(files[i],".part")
      saveRDS(part,tmp)
      stopifnot(file.rename(tmp,files[i]))
      cat(format(Sys.time(),"%T"),stage,"block",i,"of",nrow(arms),"invalid",sum(nzchar(part$status)),"\n")
    }
    TRUE
  }
  cores <- if (.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("EQUIV_CORES","8"))
  ok <- parallel::mclapply(seq_len(nrow(arms)),run,mc.cores=cores,mc.set.seed=FALSE)
  for (z in ok) if (!isTRUE(z)) stop(as.character(z))
  blocks <- lapply(files,readRDS)
  for (i in seq_along(blocks)) {
    x <- blocks[[i]]
    stopifnot(identical(x$arm,arms[i,]),length(x$est)==x$arm$n,length(x$se)==x$arm$n,length(x$status)==x$arm$n)
  }
  saveRDS(list(settings=key,blocks=blocks),file.path(path,paste0(prefix,".rds")))
  cat(stage,sum(arms$n),"studies saved\n")
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)==2L,args[1] %in% c("pilot","screen","expand","confirm"))
  print(system.time(study(args[1],args[2])))
}

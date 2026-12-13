# Independent allocation search, confirmation and equal-response comparisons.
# Run from the repository root with glmmplanr 0.1.3 installed.
source("validation/equivalence_sensitivity.R")

plans <- data.frame(
  people=c(96L,144L,216L,288L, 112L,168L,192L,224L, 128L,192L,256L,288L, 192L,216L,288L),
  words= c(72L, 48L, 32L, 24L,  72L, 48L, 42L, 36L,  72L, 48L, 36L, 32L,  54L, 48L, 36L))
plans$total <- with(plans,people*words)
stopifnot(!anyDuplicated(plans),all(plans$people%%4==0),all(plans$words%%2==0))
direct <- which(plans$people==192L | plans$words==36L)
stopifnot(length(direct)==6L,all(table(plans$total[direct])==2L))
stages <- c("search","confirm","compare")

designs <- function(stage,choice=NULL) {
  ids <- switch(stage,search=seq_len(nrow(plans)),confirm=choice,compare=direct)
  stopifnot(length(ids)>0,all(ids %in% seq_len(nrow(plans))))
  grid <- switch(stage,search=screen_grid,confirm=truths,compare=c(-2,2))
  nblocks <- switch(stage,search=4L,confirm=64L,compare=32L)
  a <- expand.grid(plan=ids,delta=grid,block=seq_len(nblocks))
  a <- cbind(a,plans[a$plan,])
  rownames(a) <- NULL
  a$variant <- "both"
  a$n <- 512L
  a$seed <- switch(stage,search=7310000L,confirm=7320000L,compare=7330000L)+seq_len(nrow(a))
  a$order_seed <- 10000000L+a$seed
  a
}

evaluate_block <- function(a) {
  cfg <- sensitivity_setup(a)
  sp <- cfg$sp
  order <- generate_design_schedule(sp$dgp$design,a$people,a$words)
  balance <- check_order(order)
  stopifnot(sp$analysis_re=="uncorrelated",sp$engine=="bayes_laplace",sp$scale=="pp",
    sp$prob_estimand=="marginal",sp$prob_se_method=="joint_delta",
    all(sp$contrast_weights==c(-1,1)),abs(sp$true_prob_diff_pp-a$delta)<.001,
    all(balance$position==a$people/2),all(balance$transitions==a$people*(a$words-1)/4),
    all(table(order$trials$subj_id,order$trials$cell_id)==a$words/2),
    all(table(order$trials$item_id,order$trials$cell_id)==a$people/2))
  z <- evaluate_design_point(sp,a$people,a$words,nsim=a$n,stream_seeds=a$seed,keep_estimates=TRUE)
  y <- attr(z,"estimates")
  stopifnot(nrow(y)==a$n,sum(y$valid)==z$n_valid,z$n_trials_scheduled==a$total)
  list(arm=a,truth=cfg$truth,schedule=order$schedule_id,draws=y,errors=attr(z,"error_summary"))
}

study_key <- function(a) {
  files <- paste0("validation/",c("equivalence_study","equivalence_results",
                                  "equivalence_sensitivity","reallocation_study"),".R")
  list(arms=a,reference=ref3,code=tools::md5sum(files),R=R.version.string,
       package=as.character(packageVersion("glmmplanr")),platform=R.version$platform)
}
run_stage <- function(stage,path) {
  choice <- if(stage=="confirm") read.csv(file.path(path,"reallocation_choice.csv"))$plan
  if(stage=="confirm") stopifnot(length(choice)==1L)
  a <- designs(stage,choice)
  prefix <- file.path(path,paste0("reallocation_",stage))
  pieces <- paste0(prefix,"_blocks")
  if(!dir.exists(pieces)) dir.create(pieces,recursive=TRUE)
  key <- study_key(a)
  stamp <- file.path(pieces,"settings.rds")
  if(file.exists(stamp)) stopifnot(identical(readRDS(stamp),key)) else saveRDS(key,stamp)
  files <- file.path(pieces,sprintf("%03d.rds",seq_len(nrow(a))))
  run <- function(i) {
    if(!file.exists(files[i])) {
      b <- evaluate_block(a[i,])
      tmp <- paste0(files[i],".part")
      saveRDS(b,tmp)
      stopifnot(file.rename(tmp,files[i]))
      cat(format(Sys.time(),"%T"),stage,i,"of",nrow(a),"invalid",sum(!b$draws$valid),"\n")
    }
    TRUE
  }
  workers <- if (.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("EQUIV_CORES","8"))
  ok <- parallel::mclapply(seq_along(files),run,mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
  stopifnot(all(vapply(ok,isTRUE,TRUE)),identical(study_key(a),key))
  blocks <- lapply(files,readRDS)
  for(i in seq_along(blocks)) stopifnot(identical(blocks[[i]]$arm,a[i,]),nrow(blocks[[i]]$draws)==a$n[i])
  saveRDS(list(settings=key,blocks=blocks),paste0(prefix,".rds"))
  cat(stage,sum(a$n),"studies saved\n")
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)==2L,args[1] %in% stages)
  print(system.time(run_stage(args[1],args[2])))
}

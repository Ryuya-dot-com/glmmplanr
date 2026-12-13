# New paired follow-up after the 12 diagnostics. No change to the primary decision.
# Freeze 4 truths x 2 models x (decision and validity) = 16 intervals.
# 20480 per truth keeps upper deviations at .05 and .80 below .005 and .01.
source("validation/equivalence_diagnostics.R")
followup <- function(choice) {
  a <- expand.grid(delta=c(-5,-2,2,5),block=1:40)
  a$variant <- "both"
  a$people <- choice$people
  a$words <- choice$words
  a$seed <- 7260000L+seq_len(nrow(a))
  a$order_seed <- 10000000L+a$seed
  a$n <- 512L
  stopifnot(choice$alpha==.04,all(a$people==192 & a$words==36))
  a
}
compare_slopes <- function(path,generate=FALSE,out=path) {
  a <- followup(read.csv(file.path(path,"equivalence_choice.csv")))
  archive <- file.path(path,"equivalence_heterogeneity.rds")
  if (generate) {
    pieces <- file.path(path,"equivalence_heterogeneity_blocks")
    if (!dir.exists(pieces)) dir.create(pieces)
    settings <- list(a=a,ref=ref3,code=tools::md5sum(paste0("validation/equivalence_",
      c("study","sensitivity","heterogeneity"),".R")),R=R.version.string,
      package=as.character(packageVersion("glmmplanr")))
    signature <- file.path(pieces,"settings.rds")
    if (file.exists(signature)) stopifnot(identical(settings,readRDS(signature))) else saveRDS(settings,signature)
    files <- file.path(pieces,sprintf("%03d.rds",seq_len(nrow(a))))
    tasks <- parallel::mclapply(seq_along(files),function(i) {
      if (!file.exists(files[i])) {
        part <- run_variant(a[i,])
        tmp <- paste0(files[i],".part")
        saveRDS(part,tmp)
        stopifnot(file.rename(tmp,files[i]))
        cat(format(Sys.time(),"%T"),"paired",i,"of",nrow(a),"invalid",sum(nzchar(part$draws$status)),"\n")
      }
      TRUE
    },mc.cores=if (.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("EQUIV_CORES","8")),
      mc.set.seed=FALSE)
    stopifnot(all(vapply(tasks,isTRUE,TRUE)))
    saveRDS(lapply(files,readRDS),archive)
  }
  blocks <- readRDS(archive)
  stopifnot(length(blocks)==nrow(a))
  d <- do.call(rbind,lapply(seq_along(blocks),function(i) {
    b <- blocks[[i]]
    z <- b$draws
    stopifnot(identical(b$arm,a[i,]),abs(b$calibration$truth-a$delta[i])<.001,
      nrow(z)==1024L,all(table(z$mode)==512),!anyDuplicated(z[c("mode","id")]))
    z$id <- z$id+(a$block[i]-1L)*512L
    data.frame(delta=a$delta[i],z)
  }))
  scores <- each(d,c("mode","delta"),function(z) {
    stopifnot(nrow(z)==20480L,!anyDuplicated(z$id))
    data.frame(mode=z$mode[1],score_draws(z$est,z$se,!nzchar(z$status),z$delta[1],.04,tail=.05/32))
  })
  paired <- each(d,"delta",function(z) data.frame(delta=z$delta[1],
    paired_diff(subset(z,mode=="intercept_only"),subset(z,mode=="uncorrelated"))))
  write.csv(scores,file.path(out,"equivalence_heterogeneity.csv"),row.names=FALSE)
  write.csv(paired,file.path(out,"equivalence_omission.csv"),row.names=FALSE)
  print(scores[c("mode","delta","n_valid","rate","rate_lo","worst_hi","rule","coverage95")],digits=5)
  print(paired,digits=4)
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(args[1] %in% c("run","score"))
  compare_slopes(args[2],args[1]=="run",if(length(args)>2L) args[3] else args[2])
}

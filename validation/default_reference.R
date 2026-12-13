# Only the missing interior points and additional null/boundary fits.
source("validation/range_reference.R")
previous <- meta
old_streams <- streams
truth <- c(-.5,.5,4.25,4.75,0,-5,5,-9,9)
specs <- lapply(scenario_dgps(base,"method",truth),function(g)
  specify_target(g,"method","pp",alpha=.025,prob_se_method="joint_delta"))
stopifnot(max(abs(vapply(specs,"[[",0,"true_prob_diff_pp")-truth)) < 1e-7)
cells <- expand.grid(id=seq_len(nrow(alloc)), j=seq_along(truth))
cells <- cbind(cells,alloc[cells$id,],truth_pp=truth[cells$j])
cells$n <- c(rep(4096L,4),28672L,8192L,4096L,8192L,8192L)[cells$j]
blocks <- rep(seq_len(nrow(cells)),cells$n/512L)
seed <- 10650000L
streams <- inside("allocate_stage_point_streams")(seed,1L,seq_along(blocks),length(blocks))
meta <- list(previous=previous,cells=cells,blocks=blocks,seed=seed,
             code=tools::md5sum("validation/default_reference.R"))
stopifnot(sum(cells$n)==368640, !anyDuplicated(vapply(c(old_streams,streams),paste,"",collapse=",")))
if (sys.nframe()==0L) {
  path <- commandArgs(TRUE)[1]
  stopifnot(dir.exists(path),identical(readRDS("validation/range_reference.rds")$meta,previous))
  stamp <- file.path(path,"meta.rds")
  if (file.exists(stamp)) stopifnot(identical(readRDS(stamp),meta)) else saveRDS(meta,stamp)
  files <- file.path(path,sprintf("block_%03d.rds",seq_along(blocks)))
  run <- function(i) {
    z <- fit_block(i)
    tmp <- paste0(files[i],".partial")
    saveRDS(z,tmp)
    stopifnot(file.rename(tmp,files[i]))
    i
  }
  todo <- which(!file.exists(files))
  if(length(todo)) {
    done <- parallel::mclapply(todo,run,mc.cores=as.integer(Sys.getenv("RANGE_WORKERS","1")),
                               mc.set.seed=FALSE)
    stopifnot(identical(unlist(done),todo))
  }
  results <- lapply(files,readRDS)
  stopifnot(identical(vapply(results,"[[",0L,"i"),seq_along(blocks)))
  saveRDS(list(meta=meta,results=results),"validation/default_reference.rds")
  message("Fits ",sum(cells$n),", valid ",sum(vapply(results,function(z)sum(z$draws$valid),0)))
}

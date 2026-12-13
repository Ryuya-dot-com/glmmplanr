# Fixed allocations, varied marginal truths. All previous draws remain separate.
source("validation/monaghan/final_block.R")
sides <- function(x) c(-rev(x),0,x)
test_points <- sides(c(1,2.5,3.5,4,5,6,7.5))
truth_grid <- rbind(
  expand.grid(term=terms5,size=1L,delta=sides(c(2.5,5,7.5,10)),stringsAsFactors=FALSE),
  data.frame(term="mapping",size=2L,delta=test_points),
  data.frame(term="local",size=4L,delta=test_points),
  data.frame(term="language",size=6L,delta=sides(c(1,2.5,4,5))))
truth_grid <- cbind(truth_grid,sizes5[truth_grid$size,])
rownames(truth_grid) <- NULL
truth_grid$first <- 10310000L+1024L*(seq_len(nrow(truth_grid))-1L)
target <- moments5(reported)
beta_grid <- t(vapply(seq_len(nrow(truth_grid)),function(i) {
  k <- match(truth_grid$term[i],terms5)
  x <- target
  x[k+1] <- truth_grid$delta[i]
  b <- calibrate5(x)
  stopifnot(max(abs(moments5(b)-x))<1e-7)
  b
},numeric(4)))
stopifnot(nrow(truth_grid)==66L,!anyDuplicated(truth_grid[c("term","size","delta")]),
  all(diff(truth_grid$first)==1024L),max(truth_grid$first)+1023L<10400000L)
batches <- expand.grid(i=seq_len(nrow(truth_grid)),offset=seq(0L,960L,by=64L))
version_grid <- list(truth=truth_grid,blocks=batches,beta=beta_grid,table=tab5,
  R=R.version.string,glmmplanr=as.character(packageVersion("glmmplanr")),
  md5=tools::md5sum(c("validation/monaghan/final_block.R","validation/monaghan/truth_grid.R")))
simulate_truth <- function(i,offset) {
  a <- truth_grid[i,]
  s <- schedule5(a$n,a$j)
  k <- match(a$term,terms5)
  b <- beta_grid[i,]
  z <- lapply(a$first+offset+0:63,function(seed) fit5(s,sample5(s,b,variances,seed)))
  list(first=a$first+offset,x=do.call(rbind,lapply(z,function(f) f$values[k,])),
       status=vapply(z,"[[","","status"),singular=vapply(z,"[[",TRUE,"singular"))
}
if(sys.nframe()==0L) {
  out <- commandArgs(TRUE)[1]
  path <- file.path(out,"truth_blocks")
  if(!dir.exists(path)) dir.create(path,recursive=TRUE)
  stamp <- file.path(path,"version.rds")
  if(file.exists(stamp)) stopifnot(identical(readRDS(stamp),version_grid)) else saveRDS(version_grid,stamp)
  files <- file.path(path,sprintf("%04d.rds",seq_len(nrow(batches))))
  run <- function(h) {
    if(file.exists(files[h])) return(TRUE)
    v <- simulate_truth(batches$i[h],batches$offset[h])
    tmp <- paste0(files[h],".part")
    saveRDS(v,tmp)
    stopifnot(file.rename(tmp,files[h]))
    cat(format(Sys.time(),"%T"),h,"invalid",sum(v$status!="ok"),"\n")
    TRUE
  }
  cores <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("STUDY_CORES","8"))
  order_run <- order(-(truth_grid$n*truth_grid$j)[batches$i])
  done <- parallel::mclapply(order_run,run,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
  stopifnot(all(vapply(done,isTRUE,TRUE)))
  saveRDS(list(settings=version_grid,blocks=lapply(files,readRDS)),file.path(out,"truth_grid.rds"))
  cat(length(files)*64,"GLMM studies completed.\n")
}
